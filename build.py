"""Build the static family from the last complete set of rounded outlines."""

from copy import deepcopy
from io import BytesIO
from math import asin, atan2, ceil, cos, pi, radians, sin, sqrt, tan
from pathlib import Path
from string import ascii_letters
from subprocess import check_output

from fontTools.otlLib.builder import (
    buildLigatureSubstSubtable,
    buildLookup,
    buildPairPosGlyphs,
    buildSingleSubstSubtable,
    buildValue,
)
from fontTools.ttLib import TTFont
from fontTools.ttLib.tables import otTables
from fontTools.ttLib.tables._g_l_y_f import Glyph, GlyphCoordinates
from fontTools.ttLib.tables.ttProgram import Program
from fontTools.varLib.featureVars import sortFeatureList

RADIUS_INCREASE = 0.12
ROOT = Path(__file__).resolve().parent
BASE = "7a3540b1feda62267b64f7a183937fa6279b1237"
DISCRETIONARY = ("ft", "fft", "tt", "tf", "ti", "tti", "fti", "tfi")
LIGATURES = ("ffi", "ff", "fi")


def arc(a, b, c, cap=False):
    """Split a circular conic at its midpoint, preserving both tangents."""
    u, v = a - b, c - b
    if min(abs(u), abs(v)) < 5 or (not cap and abs(abs(u) - abs(v)) > 2):
        return [b]
    cosine = (u * v.conjugate()).real / (abs(u) * abs(v))
    if not -0.83 < cosine < 0.94:
        return [b]
    weight = sqrt((1 - cosine) / 2)
    left = b + u / (1 + weight)
    right = b + v / (1 + weight)
    if weight >= 0.55:
        return [left, right]
    # Adjacent off-curve points imply their midpoint in TrueType.
    mid = (left + right) / 2
    return arc(a, left, mid) + arc(mid, right, c)


def round_tip(points, indices, radius, u, v):
    """Fit a semicircle to both sides of a curved stroke when space permits."""
    before, start, left, _, _, right, end, after = indices
    sides = ((before, start, left, u), (after, end, right, v))
    a, b = points[left], points[right]
    depths = [
        min(radius * 0.9, abs(points[h] - points[c]) * 0.68) for h, _, c, _ in sides
    ]

    def unit(vector):
        return vector / abs(vector)

    # Include the approach to the tip so that short handles don't set its angle.
    previous, following = points[before - 1], points[(after + 1) % len(points)]
    axis = unit(u + v + 0.7 * (unit(previous - a) + unit(following - b)))
    center = (a + b) / 2 + axis * (sum(depths) / 2 + radius * 0.22)
    normal = radius * axis * 1j
    anchors = (center - normal, center + normal)
    space = [((q - p) / axis).real for q, p in zip((previous, following), anchors)]
    if min(space) > radius * 0.45:
        for (handle, anchor, corner, _), p in zip(sides, anchors):
            length = ((points[handle] - p) / axis).real
            points[handle] = p + axis * max(length, radius * 0.22)
            points[anchor] = p
            points[corner] = p - axis * radius
    else:
        # Tight hooks cannot fit a full circle without folding back on themselves.
        for (_, anchor, corner, direction), depth in zip(sides, depths):
            points[anchor] = points[corner] + direction * depth
            points[corner] = points[anchor] - direction * radius * 0.81


def shape_terminals(points, on, stem):
    """Find the pair of rounded corners at the end of a stroke."""
    n = len(points)
    tips = []
    for i in range(n):
        indices = [(i + k) % n for k in range(-3, 5)]
        before, start, left, first, last, right, end, after = indices
        if [on[k] for k in indices[1:-1]] != [1, 0, 1, 1, 0, 1]:
            continue
        a, b = points[left], points[right]
        span = abs(b - a)
        u, v = points[start] - a, points[end] - b
        if not span or min(abs(u), abs(v)) < 3:
            continue
        u, v = u / abs(u), v / abs(v)
        if abs(u - v) > 0.38 or ((b - a) / u).imag < span * 0.65:
            continue
        radius = span / 2
        # Only close short flats on symbols and smaller auxiliary forms.
        full_size = stem and 0.55 * stem <= span <= 1.45 * stem
        if not full_size and (
            not on[before]
            or not on[after]
            or abs(u - v) > 0.05
            or not 0 < abs(points[first] - points[last]) < span * 0.24
            or abs(((b - a) / u).real) > span * 0.25
            or min(abs(points[before] - a), abs(points[after] - b)) < span
        ):
            continue
        if not on[before] and not on[after]:
            round_tip(points, indices, radius, u, v)
            tips.append(indices)
        elif on[before] and on[after]:
            # The inside of a spur must stop before it meets the bowl.
            run = abs(points[before] - a), abs(points[after] - b)
            if min(run) < radius * 0.45:
                continue
            # Tilt the end of a diagonal stroke to follow its centre line.
            axis = (u + v) / abs(u + v)
            tilt = ((b - a) / axis).real / 2
            if abs(tilt) > radius * 0.28:
                a += axis * tilt
                b -= axis * tilt
                points[left], points[right] = a, b
                radius = abs(b - a) / 2
            points[start] = a + u * min(radius, 0.8 * run[0])
            points[end] = b + v * min(radius, 0.8 * run[1])
        else:
            continue
        points[first] = points[last] = (points[left] + points[right]) / 2
    return tips


def expand_corners(points, on):
    """Increase corner radii along straight edges without moving the edges."""
    n = len(points)
    original = points.copy()
    for i, corner in enumerate(original):
        if on[i] or not all(on[(i + j) % n] for j in (-2, -1, 1, 2)):
            continue
        left, right = i - 1, (i + 1) % n
        # Reserve space for the corner at the other end of each edge.
        room = min(
            abs(original[left] - original[i - 2]),
            abs(original[right] - original[(i + 2) % n]),
        )
        reach = max(abs(points[left] - corner), abs(points[right] - corner))
        if room < 3 or reach < 5:
            continue
        growth = min(RADIUS_INCREASE, room / (3 * reach))
        for j in (left, right):
            points[j] += (points[j] - corner) * growth


def fit_bends(points, on, tips, slope):
    """Replace each bowl segment in contour order, including wraparound."""
    n = len(points)
    bends = {}
    for indices in tips:
        start, left, _, limit, _, _, right, end = indices
        while not on[start]:
            start = (start - 1) % n
        while not on[end]:
            end = (end + 1) % n
        # A bowl has horizontal tangents on both sides of its widest bend.
        joins = ((start - 1, start), ((end + 1) % n, end))
        if any(on[h] or abs(points[h].imag - points[a].imag) > 8 for h, a in joins):
            continue
        curve = bowl_end(
            points[start],
            points[end],
            points[left],
            points[right],
            points[limit],
            slope,
        )
        if not curve:
            continue
        for handle, anchor in joins:
            if abs(points[handle].imag - points[anchor].imag) > 1:
                points[handle] = complex(points[handle].real, points[anchor].imag)
        bends[start] = curve
        for offset in range(1, (end - start) % n + 1):
            bends[(start + offset) % n] = ()
    return bends


def round_contour(points, on, inset, stem, slope):
    n = len(points)
    tips = shape_terminals(points, on, stem)
    expand_corners(points, on)

    bends = fit_bends(points, on, tips, slope)

    for i, b in enumerate(points):
        if i in bends:
            yield from bends[i]
            continue
        a, c = points[i - 1], points[(i + 1) % n]
        if not on[i] and on[i - 1] and on[(i + 1) % n]:
            yield from (
                (p, 0)
                for p in arc(a, b, c, a == points[i - 2] or c == points[(i + 2) % n])
            )
        elif on[i] and a != b and b != c:
            # Short fillets keep the counters open in heavy weights.
            u, v = a - b, c - b
            d = min(inset, abs(u) / 4, abs(v) / 4)
            if d >= 3 and abs(u / abs(u) + v / abs(v)) > 0.5:
                yield b + u / abs(u) * d, 1
                yield b, 0
                yield b + v / abs(v) * d, 1
            else:
                yield b, 1
        elif not (on[i] and on[i - 1] and a == b):
            yield b, on[i]


def smooth(glyph, inset, stem, slope):
    coords = GlyphCoordinates()
    flags = bytearray()
    ends = []
    start = 0
    for end in glyph.endPtsOfContours:
        points = [complex(x, y) for x, y in glyph.coordinates[start : end + 1]]
        on = [flag & 1 for flag in glyph.flags[start : end + 1]]
        for point, flag in round_contour(points, on, inset, stem, slope):
            coords.append((round(point.real), round(point.imag)))
            flags.append(flag)
        ends.append(len(coords) - 1)
        start = end + 1
    glyph.coordinates, glyph.flags, glyph.endPtsOfContours = coords, flags, ends


def sweep(point, x, y, r, start, stop):
    # Each quadratic control lies at the intersection of its two tangents.
    count = ceil(abs(stop - start) / (pi / 8))
    step = (stop - start) / count
    scale = 1 / cos(step / 2)
    for i in range(count):
        angle = start + (i + 1) * step
        mid = angle - step / 2
        point(x + r * scale * cos(mid), y + r * scale * sin(mid), 0)
        point(x + r * cos(angle), y + r * sin(angle), 1)


def bowl_end(start, end, left, right, limit, slope):
    """Follow one circular spine through the bend and around the tip."""
    center = (start + end) / 2
    tip = (
        complex(round(left.real), round(left.imag))
        + complex(round(right.real), round(right.imag))
    ) / 2
    dx = (tip - center).real - slope * (tip - center).imag
    dy = (center - tip).imag
    reach, drop = abs(dx), abs(dy)
    cap = abs((start - end).imag) / 2
    if not drop or not cap or dx * (start - end).imag <= 0 or drop > reach:
        return []
    sx, sy = (1 if dx > 0 else -1), (1 if dy > 0 else -1)
    # Tight hooks must leave the same clearance for the neighbouring letter.
    if reach < 1.4 * cap:
        room = sx * (limit.real - center.real + slope * dy)
        reach = min(reach, room - cap * sqrt(1 + slope**2))
        if reach <= 0:
            return []
        drop = min(drop, reach**2 / (3 * cap))
    radius = (reach**2 + drop**2) / (2 * drop)
    if radius < cap * 1.25:
        return []
    angle = asin(1 - drop / radius)
    curve = []

    def point(x, y, on):
        curve.append((center + complex(sx * x + slope * sy * y, sy * y), on))

    point(0, cap, 1)
    sweep(point, 0, -radius, radius + cap, pi / 2, angle)
    sweep(point, reach, -drop, cap, angle, angle - pi)
    sweep(point, 0, -radius, radius - cap, angle, pi / 2)
    if sx != sy:
        curve.reverse()
    return curve


def shoulder_end(points):
    # Point 11 starts the shoulder above the left edge of the crossbar.
    return next(i for i in range(11, len(points)) if points[i][1] == 500)


def draw_f_shoulder(f):
    """Use concentric arcs and a semicircular cap the width of the stem."""
    points = f.coordinates
    right = shoulder_end(points)
    left = points[10][0]
    slope = (points[11][0] - left) / (points[11][1] - 500)
    shoulder = points[11:right]
    top = max(y for _, y in shoulder)
    stem = (points[right][0] - left) / 2
    reach = max(x - slope * (y - 500) for x, y in shoulder) - left - 2 * stem

    # Keep the original reach. Open the bend in heavy weights to leave room inside.
    radius = max(stem + 22, reach / (1 + sin(radians(30))))
    turn = asin(reach / radius - 1)
    cx, cy = left + stem + radius, top - stem - radius
    coords, flags = [], bytearray()

    def point(x, y, on):
        coords.append((round(x + slope * (y - 500)), round(y)))
        flags.append(on)

    point(left, cy, 1)
    angle = pi / 2 - turn
    sweep(point, cx, cy, radius + stem, pi, pi / 2)
    sweep(point, cx, cy, radius + stem, pi / 2, angle)
    sweep(
        point,
        cx + radius * cos(angle),
        cy + radius * sin(angle),
        stem,
        angle,
        angle - pi,
    )
    sweep(point, cx, cy, radius - stem, angle, pi / 2)
    sweep(point, cx, cy, radius - stem, pi / 2, pi)

    f.coordinates = GlyphCoordinates(points[:11] + coords + points[right:])
    f.flags = f.flags[:11] + flags + f.flags[right:]
    f.endPtsOfContours = [len(f.coordinates) - 1]


def hooked_f(glyf):
    """Rotate the shoulder halfway between the baseline and the x-height."""
    f = deepcopy(glyf["f"])
    points = f.coordinates
    # The two stem edges swap sides under rotation, including in italics.
    right = shoulder_end(points)
    dx = points[1][0] + points[right][0]
    tail = [(dx - x, 500 - y) for x, y in points[11:right]]
    f.coordinates = GlyphCoordinates(points[3:-3] + tail)
    f.flags = f.flags[3:-3] + f.flags[11:right]
    f.endPtsOfContours = [len(f.coordinates) - 1]
    return f


def flagged_j(glyf, name, extension):
    glyph = deepcopy(glyf[name])
    if glyph.isComposite():
        glyph.components[0].glyphName = "uni0237.ss04"
        return glyph
    points = glyph.coordinates
    top = next(i for i, (_, y) in enumerate(points) if y == 500)
    x, y = points[top + 3]
    slope = (x - points[top + 4][0]) / (y - points[top + 4][1])
    radius = round((x - points[top][0]) * 0.36)
    tip = x + extension
    flag = [
        (tip - radius, y),
        (tip, y),
        (tip - slope * radius, y - radius),
        (tip - 2 * slope * radius, y - 2 * radius),
        (tip - radius - 2 * slope * radius, y - 2 * radius),
        (x - 2 * slope * radius, y - 2 * radius),
    ]
    glyph.coordinates = GlyphCoordinates(points[: top + 2] + flag + points[top + 5 :])
    glyph.flags = (
        glyph.flags[: top + 2] + bytearray([1, 0, 1, 0, 1, 1]) + glyph.flags[top + 5 :]
    )
    glyph.endPtsOfContours[-1] += 3
    return glyph


def glyph_contours(glyf, name, offset=0):
    coords, ends, flags = glyf[name].getCoordinates(glyf)
    points = [(x + offset, y, flag & 1) for (x, y), flag in zip(coords, flags)]
    return [points[a + 1 : b + 1] for a, b in zip([-1, *ends], ends)]


def from_contours(contours):
    glyph = Glyph()
    glyph.program = Program()
    glyph.coordinates = GlyphCoordinates()
    glyph.flags = bytearray()
    glyph.endPtsOfContours = []
    for contour in contours:
        for x, y, flag in contour:
            glyph.coordinates.append((x, y))
            glyph.flags.append(flag)
        glyph.endPtsOfContours.append(len(glyph.coordinates) - 1)
    glyph.numberOfContours = len(contours)
    return glyph


def stem_at(stem, y):
    # Intersect the left edge of the upright or italic stem with the crossbar.
    x, base, _ = stem[2]
    slope = (stem[3][0] - x) / (stem[3][1] - base)
    return (x + slope * (y - base), y, 1)


def horizontal_cap(x, y, radius, direction):
    points = [(x, y, 1)]
    center = y - direction * radius
    sweep(
        lambda a, b, flag: points.append((a, b, flag)),
        x,
        center,
        radius,
        direction * pi / 2,
        direction * pi / 2 - pi,
    )
    return points


def join_th(first, second):
    (t,), (h,) = first, second
    return [t[:10] + h[6:] + h[:3] + [stem_at(h, t[16][1])] + t[16:]]


def join_rr(first, second):
    (r,), (other,) = first, second
    # Carry the first shoulder into the second stem at its original thickness.
    return [r[:13] + other[6:] + other[:3] + [stem_at(other, r[17][1])] + r[17:]]


def join_ij(first, second):
    j, dot = sorted(second, key=lambda c: min(y for _, y, _ in c))
    stem = min(first, key=lambda c: min(y for _, y, _ in c))
    # Turn the stem through a quarter circle before reaching under the i.
    left = next(i for i, (_, y, _) in enumerate(j) if y == 500) - 2
    right = max(i for i, (_, _, on) in enumerate(j) if on)
    x, y, _ = j[left]
    slope = (j[left + 1][0] - x) / (j[left + 1][1] - y)
    width = j[right][0] - x - slope * (j[right][1] - y)
    bottom = j[0][1]
    tip = (stem[0][0] + stem[-1][0]) / 2
    # Leave room for the cap even when the italic stem leans over the i.
    room = x + slope * (bottom - y) - tip
    outer = min(-bottom, room + width - 12)
    cy = bottom + outer
    inner = outer - width
    cx = x + slope * (cy - y) - inner
    hook = horizontal_cap(tip, bottom, width / 2, -1)

    def point(px, py, flag):
        hook.append((px + slope * (py - cy), py, flag))

    point(cx, cy - inner, 1)
    sweep(point, cx, cy, inner, -pi / 2, 0)
    hook.extend(j[left + 1 : right])
    point(cx + outer, cy, 1)
    sweep(point, cx, cy, outer, 0, -pi / 2)
    return [*first, hook, dot]


def curved_q_counter(counter):
    """Bend the inner end of the diagonal back to a horizontal tangent."""
    start = next(i for i in range(1, len(counter)) if counter[i][2])
    end = start + 7
    x, y, _ = counter[start]
    dx, dy = counter[end][0] - x, counter[end][1] - y
    angle = atan2(dy, dx)
    width = abs(complex(dx, dy))
    # Give the heavier strokes more clearance above the bottom of the bowl.
    radius = max(150, 1.45 * width)
    inner = radius - width / 2
    cx, cy = x - inner * cos(angle), y - inner * sin(angle)
    bend = []

    def point(a, b, flag):
        bend.append((a, b, flag))

    sweep(point, cx, cy, inner, angle, pi / 2)
    sweep(point, cx, cy + radius, width / 2, -pi / 2, -3 * pi / 2)
    sweep(point, cx, cy, inner + width, pi / 2, angle)
    return counter[: start + 1] + bend + counter[end + 1 :]


def join_qu(first, second):
    bowl, counter = first
    (u,) = second
    # Continue both edges of Q's diagonal along their tangents, then level out under u.
    low, high = bowl[3], bowl[-4]

    def tangent(p, q, y):
        return (p[0] + (y - p[1]) * (q[0] - p[0]) / (q[1] - p[1]), y, 0)

    top = -62
    thickness = (high[0] - low[0] + high[1] - low[1]) / sqrt(2)
    bottom = top - thickness
    x = u[0][0]
    cap = horizontal_cap(x, top, thickness / 2, 1)
    return [
        bowl[3:-3]
        + [tangent(high, bowl[-3], top)]
        + cap
        + [tangent(low, bowl[2], bottom)],
        counter,
        u,
    ]


STYLISTIC = {"Th": join_th, "Qu": join_qu, "ij": join_ij, "rr": join_rr}


def join_letters(font, letters, hooked=False, flagged=False):
    """Walk across the tops of the joined bars, then back along their bases."""
    glyf = font["glyf"]
    if letters in STYLISTIC:
        a, b = letters
        if flagged:
            b += ".ss04"
        width = font["hmtx"][a][0] - {"rr": 76, "ij": 52}.get(letters, 0)
        contours = STYLISTIC[letters](
            glyph_contours(glyf, a), glyph_contours(glyf, b, width)
        )
        return from_contours(contours), width + font["hmtx"][b][0]
    bottom = (
        glyf["t"].coordinates[4][1]
        if letters[0] == "t"
        else glyf["f"].coordinates[3][1]
    )
    upper, lower, dot = [], [], []
    width = 0
    for pos, letter in enumerate(letters):
        name = "f.ss03" if hooked and letter == "f" else letter
        points, *extra = glyph_contours(glyf, name, width)
        if letter in "ft":
            # Each end of the original bar has six points between the stem edges.
            left = next(
                i
                for i in range(1, len(points))
                if points[i][1] == 500
                and points[i - 1][1] == 500
                and points[i + 1][1] > 500
            )
            right = next(
                i
                for i in range(left + 1, len(points))
                if points[i][1] == 500 and points[i + 1][1] == 500
            )
            for i in (left - 7, left - 6, left - 5, right + 5, right + 6, right + 7):
                points[i] = points[i][0], bottom, points[i][2]
            start = left if pos else 0
            stop = right + 1 if pos + 1 < len(letters) else right + 7
            upper.extend(points[start:stop])
            lower.append(points[right + 7 :] + (points[: left - 6] if pos else []))
        else:
            # The final i keeps its right side. Split the left stem at the bar.
            dot = extra
            upper.extend(points[6:] + points[:3])
            upper.append(stem_at(points, bottom))
        width += font["hmtx"][letter][0]

    contour = upper + [point for portion in reversed(lower) for point in portion]
    return from_contours([contour, *dot]), width


def register(font, tag, subtable, title=None):
    table = font["GSUB"].table
    record = otTables.FeatureRecord()
    record.FeatureTag = tag
    record.Feature = otTables.Feature()
    record.Feature.FeatureParams = None
    if title:
        params = otTables.FeatureParamsStylisticSet()
        params.Version = 0
        params.UINameID = font["name"].addName(title)
        record.Feature.FeatureParams = params
    record.Feature.LookupListIndex = [len(table.LookupList.Lookup)]
    table.LookupList.Lookup.append(buildLookup([subtable]))
    for script in table.ScriptList.ScriptRecord:
        for lang in [
            script.Script.DefaultLangSys,
            *(r.LangSys for r in script.Script.LangSysRecord),
        ]:
            lang.FeatureIndex.append(len(table.FeatureList.FeatureRecord))
    table.FeatureList.FeatureRecord.append(record)


def add_features(font, stem):
    glyf = font["glyf"]

    def add(name, glyph, width, kind=1):
        glyf[name] = glyph
        font["hmtx"][name] = width, 0
        font["GDEF"].table.GlyphClassDef.classDefs[name] = kind

    hooks = {"f": "f.ss03"}
    add("f.ss03", hooked_f(glyf), font["hmtx"]["f"][0])
    flags = {}
    extension = round(stem * 0.53 + 23)
    for name in ("uni0237", "j", "jcircumflex"):
        flags[name] = name + ".ss04"
        add(
            flags[name],
            flagged_j(glyf, name, extension),
            font["hmtx"][name][0] + extension,
        )

    # Match fft before the standard ff lookup consumes its first two letters.
    for tag, sequences in (("dlig", (*DISCRETIONARY, *STYLISTIC)), ("liga", LIGATURES)):
        substitutions = {}
        for text in sequences:
            name = "_".join(text)
            add(name, *join_letters(font, text), kind=2)
            substitutions[tuple(text)] = name
            if text == "ij":
                flags[name] = name + ".ss04"
                add(flags[name], *join_letters(font, text, flagged=True), kind=2)
            if "f" in text:
                hooks[name] = name + ".ss03"
                add(hooks[name], *join_letters(font, text, hooked=True), kind=2)
        register(font, tag, buildLigatureSubstSubtable(substitutions))
    register(font, "ss03", buildSingleSubstSubtable(hooks), "Hooked f")
    register(font, "ss04", buildSingleSubstSubtable(flags), "Flagged j")
    font.setGlyphOrder(glyf.glyphOrder)
    sortFeatureList(font["GSUB"].table)


def space_terminals(font):
    weight = font["OS/2"].usWeightClass
    # The shoulder gets closer to the o as the strokes get heavier.
    tightening = round(40 - (weight - 300) * 0.06)
    pairs = {
        (left, "o"): (buildValue({"XAdvance": -tightening}), None)
        for left in ("r", "r_r")
    }
    if weight >= 800:
        space_heavy_terminals(font, pairs)
    table = font["GPOS"].table
    kern = next(
        r.Feature for r in table.FeatureList.FeatureRecord if r.FeatureTag == "kern"
    )
    kern.LookupListIndex.append(len(table.LookupList.Lookup))
    table.LookupList.Lookup.append(
        buildLookup(buildPairPosGlyphs(pairs, font.getReverseGlyphMap()))
    )


def space_heavy_terminals(font, pairs):
    """Give projecting tips clearance in heavy weights."""
    weight = font["OS/2"].usWeightClass

    def space(lefts, rights, amount):
        adjustment = buildValue({"XAdvance": round(amount * (weight - 700) / 200)})
        for left in lefts:
            for right in rights:
                pairs[left, right] = adjustment, None

    names = font.getGlyphOrder()
    j_forms = [
        name for name in names if name.split(".")[0] in ("j", "uni0237", "jcircumflex")
    ]
    f_forms = [name for name in names if name == "f" or name.startswith(("f_", "f."))]
    t_forms = [name for name in names if name == "t" or name.startswith("t_")]
    space(["q"], j_forms, 55)
    space(
        ["r", "racute", "rcaron", "uni0157"],
        f_forms + t_forms + ["z", "zacute", "zcaron", "zdotaccent"],
        32,
    )
    tails = ["q"]
    if font["post"].italicAngle:
        tails.append("j")
        space(["j"], j_forms, 45)
        space(["g"], j_forms, 22)
        space(["f", "f.ss03", "f_f", "f_f.ss03", "t_f", "t_f.ss03"], ["T"], 22)
    space(tails, [name for name in f_forms if name.endswith(".ss03")], 24)


def build(source, output):
    font = TTFont(BytesIO(source), recalcTimestamp=False)
    glyf = font["glyf"]
    inset = (font["OS/2"].usWeightClass / 100 + 6) * (1 + RADIUS_INCREASE)
    stem = glyf["dotlessi"].coordinates[7][0] - glyf["dotlessi"].coordinates[4][0]
    bowl, counter = glyph_contours(glyf, "Q")
    glyf["Q"] = from_contours([bowl, curved_q_counter(counter)])
    draw_f_shoulder(glyf["f"])
    add_features(font, stem)
    space_terminals(font)
    slope = tan(radians(-font["post"].italicAngle))
    for name, glyph in glyf.items():
        if glyph.numberOfContours > 0:
            base = name.split(".")[0]
            letter = base in {*ascii_letters, "uni0237"} or "_" in name
            smooth(glyph, inset, stem if letter else None, slope)
    for name, glyph in glyf.items():
        if glyph.numberOfContours:
            glyph.recalcBounds(glyf)
            font["hmtx"][name] = font["hmtx"][name][0], glyph.xMin
    font["head"].fontRevision = 2.309
    for record in font["name"].names:
        if record.nameID in (3, 5):
            value = (
                "Version 2.309" if record.nameID == 5 else "2.309;" + record.toUnicode()
            )
            record.string = value.encode(record.getEncoding())
    for flavor in ("ttf", "woff2"):
        font.flavor = None if flavor == "ttf" else flavor
        font.save(output / flavor / (font["name"].getDebugName(6) + "." + flavor))


if __name__ == "__main__":
    paths = check_output(
        ["git", "ls-tree", "-r", "--name-only", BASE, "fonts/ttf"], cwd=ROOT
    )
    for path in paths.decode().splitlines():
        if Path(path).stem.endswith(("-Black", "-BlackItalic")):
            continue
        build(check_output(["git", "show", f"{BASE}:{path}"], cwd=ROOT), ROOT / "fonts")
