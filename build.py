"""Build the static family from the last complete set of rounded outlines."""

from copy import deepcopy
from io import BytesIO
from math import asin, ceil, cos, pi, radians, sin, sqrt, tan
from pathlib import Path
from string import ascii_letters
from subprocess import check_output

import pathops
from fontTools.otlLib.builder import (
    buildLigatureSubstSubtable,
    buildLookup,
    buildPairPosGlyphs,
    buildSingleSubstSubtable,
    buildValue,
)
from fontTools.pens.ttGlyphPen import TTGlyphPen
from fontTools.ttLib import TTFont
from fontTools.ttLib.tables import otTables
from fontTools.ttLib.tables._g_l_y_f import GlyphCoordinates
from fontTools.varLib.featureVars import sortFeatureList

ROOT = Path(__file__).resolve().parent
BASE = "7a3540b1feda62267b64f7a183937fa6279b1237"
ARCHES = ("ct", "st", "sp")
CROSSBARS = ("ft", "fft", "tt", "tf", "ti", "tl", "tti", "ttl")
DISCRETIONARY = CROSSBARS + ARCHES
LIGATURES = ("ffi", "ffl", "ff", "fi", "fl")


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


def shape_terminals(points, on, stem):
    """Find the pair of rounded corners at the end of a stroke."""
    n = len(points)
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
            # Curved tails have little room between the tip and the bowl.
            # Keep a short transition into the cap on both sides.
            for side, corner, anchor, handle, direction in (
                (a, left, start, before, u),
                (b, right, end, after, v),
            ):
                depth = min(radius * 0.9, abs(points[handle] - side) * 0.68)
                points[anchor] = side + direction * depth
                points[corner] = points[anchor] - direction * radius * 0.79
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


def round_contour(points, on, inset, stem):
    n = len(points)
    shape_terminals(points, on, stem)

    for i, b in enumerate(points):
        a, c = points[i - 1], points[(i + 1) % n]
        if not on[i] and on[i - 1] and on[(i + 1) % n]:
            yield from (
                (p, 0)
                for p in arc(a, b, c, a == points[i - 2] or c == points[(i + 2) % n])
            )
        elif on[i] and a != b and b != c:
            # Short fillets keep the counters open, even in Black.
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


def smooth(glyph, inset, stem):
    coords = GlyphCoordinates()
    flags = bytearray()
    ends = []
    start = 0
    for end in glyph.endPtsOfContours:
        points = [complex(x, y) for x, y in glyph.coordinates[start : end + 1]]
        on = [flag & 1 for flag in glyph.flags[start : end + 1]]
        for point, flag in round_contour(points, on, inset, stem):
            coords.append((round(point.real), round(point.imag)))
            flags.append(flag)
        ends.append(len(coords) - 1)
        start = end + 1
    glyph.coordinates, glyph.flags, glyph.endPtsOfContours = coords, flags, ends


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

    # Keep the original reach. Open the bend in Black to leave room inside.
    radius = max(stem + 22, reach / (1 + sin(radians(30))))
    turn = asin(reach / radius - 1)
    cx, cy = left + stem + radius, top - stem - radius
    coords, flags = [], bytearray()

    def point(x, y, on):
        coords.append((round(x + slope * (y - 500)), round(y)))
        flags.append(on)

    def sweep(x, y, r, start, stop):
        # Each quadratic control lies at the intersection of its two tangents.
        count = ceil(abs(stop - start) / (pi / 8))
        step = (stop - start) / count
        scale = 1 / cos(step / 2)
        for i in range(count):
            angle = start + (i + 1) * step
            mid = angle - step / 2
            point(x + r * scale * cos(mid), y + r * scale * sin(mid), 0)
            point(x + r * cos(angle), y + r * sin(angle), 1)

    point(left, cy, 1)
    angle = pi / 2 - turn
    sweep(cx, cy, radius + stem, pi, pi / 2)
    sweep(cx, cy, radius + stem, pi / 2, angle)
    sweep(cx + radius * cos(angle), cy + radius * sin(angle), stem, angle, angle - pi)
    sweep(cx, cy, radius - stem, angle, pi / 2)
    sweep(cx, cy, radius - stem, pi / 2, pi)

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


def join_letters(font, letters, hooked=False):
    """Walk across the tops of the joined bars, then back along their bases."""
    glyf = font["glyf"]
    bottom = (
        glyf["t"].coordinates[4][1]
        if letters[0] == "t"
        else glyf["f"].coordinates[3][1]
    )
    upper, lower, dot = [], [], []
    width = 0
    for pos, letter in enumerate(letters):
        glyph = glyf["f.ss03" if hooked and letter == "f" else letter]
        coords, ends, flags = glyph.getCoordinates(glyf)
        points = [(x + width, y, flag & 1) for (x, y), flag in zip(coords, flags)]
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
            # The last i or l keeps its right side. Split the left stem at the bar.
            x, y, _ = points[2]
            slope = (points[3][0] - x) / (points[3][1] - y)
            if letter == "l":
                upper.append((x + slope * (500 - y), 500, 1))
                upper.extend(points[3:6])
            else:
                dot = points[ends[0] + 1 :]
            upper.extend(points[6 : ends[0] + 1] + points[:3])
            upper.append((x + slope * (bottom - y), bottom, 1))
        width += font["hmtx"][letter][0]

    contour = upper + [point for portion in reversed(lower) for point in portion]
    joined = deepcopy(glyf["f"])
    joined.coordinates = GlyphCoordinates([(x, y) for x, y, _ in contour + dot])
    joined.flags = bytearray(flag for _, _, flag in contour + dot)
    joined.endPtsOfContours = [len(contour) - 1]
    if dot:
        joined.endPtsOfContours.append(len(contour) + len(dot) - 1)
    joined.numberOfContours = len(joined.endPtsOfContours)
    return joined, width


def join_arch(font, letters, stem):
    """Bridge the first letter's shoulder and the second letter's stem."""
    first, second = letters
    glyf = font["glyf"]
    offset = font["hmtx"][first][0]
    left = pathops.Path()
    right = pathops.Path()
    glyf[first].draw(left.getPen(), glyf)
    glyf[second].draw(right.getPen(), glyf)
    left.addPath(right.transform(1, 0, 0, 1, offset, 0))

    slope = tan(radians(-font["post"].italicAngle))
    x = next(
        x
        for (x, y), flag in zip(glyf[first].coordinates, glyf[first].flags)
        if y == 512 and flag & 1
    )
    upper = 656 if second == "t" else 500
    y = upper - stem / 3
    # The p and t stems both begin on their left edge above the baseline.
    stem_x, stem_y = glyf[second].coordinates[3]
    end = offset + stem_x + stem / 2 + slope * (y - stem_y)
    bridge = pathops.Path()
    bridge.moveTo(x, 490)
    bridge.cubicTo(x + slope * 270, 760, end + slope * (760 - y), 760, end, y)
    bridge.stroke(
        18 + stem * 0.30, pathops.LineCap.BUTT_CAP, pathops.LineJoin.ROUND_JOIN, 4
    )
    bridge.convertConicsToQuads(0.2)
    joined = pathops.op(left, bridge, pathops.PathOp.UNION, clockwise=True)
    pen = TTGlyphPen(None)
    joined.draw(pen)
    return pen.glyph(), offset + font["hmtx"][second][0]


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


def prepare_glyphs(font, stem, inset):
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

    for text in CROSSBARS + LIGATURES:
        name = "_".join(text)
        add(name, *join_letters(font, text), kind=2)
        if "f" in text:
            hooks[name] = name + ".ss03"
            add(hooks[name], *join_letters(font, text, hooked=True), kind=2)

    for name, glyph in glyf.items():
        if glyph.numberOfContours > 0:
            base = name.split(".")[0]
            letter = base in {*ascii_letters, "uni0237"} or "_" in name
            smooth(glyph, inset, stem if letter else None)

    # Join finished outlines so the arch preserves the rounded terminals.
    for text in ARCHES:
        add("_".join(text), *join_arch(font, text, stem), kind=2)
    # Match fft before the standard ff lookup consumes its first two letters.
    for tag, sequences in (("dlig", DISCRETIONARY), ("liga", LIGATURES)):
        substitutions = {tuple(text): "_".join(text) for text in sequences}
        register(font, tag, buildLigatureSubstSubtable(substitutions))
    register(font, "ss03", buildSingleSubstSubtable(hooks), "Hooked f")
    register(font, "ss04", buildSingleSubstSubtable(flags), "Flagged j")
    font.setGlyphOrder(glyf.glyphOrder)
    sortFeatureList(font["GSUB"].table)


def space_terminals(font):
    """Give projecting tips clearance in ExtraBold and Black."""
    weight = font["OS/2"].usWeightClass
    if weight < 800:
        return
    pairs = {}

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
    table = font["GPOS"].table
    kern = next(
        r.Feature for r in table.FeatureList.FeatureRecord if r.FeatureTag == "kern"
    )
    kern.LookupListIndex.append(len(table.LookupList.Lookup))
    table.LookupList.Lookup.append(
        buildLookup(buildPairPosGlyphs(pairs, font.getReverseGlyphMap()))
    )


def build(source, output):
    font = TTFont(BytesIO(source), recalcTimestamp=False)
    glyf = font["glyf"]
    inset = font["OS/2"].usWeightClass / 100 + 6
    stem = glyf["dotlessi"].coordinates[7][0] - glyf["dotlessi"].coordinates[4][0]
    draw_f_shoulder(glyf["f"])
    prepare_glyphs(font, stem, inset)
    space_terminals(font)
    for name, glyph in glyf.items():
        if glyph.numberOfContours:
            glyph.recalcBounds(glyf)
            font["hmtx"][name] = font["hmtx"][name][0], glyph.xMin
    font["head"].fontRevision = 2.300
    for record in font["name"].names:
        if record.nameID in (3, 5):
            value = (
                "Version 2.300" if record.nameID == 5 else "2.300;" + record.toUnicode()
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
        build(check_output(["git", "show", f"{BASE}:{path}"], cwd=ROOT), ROOT / "fonts")
