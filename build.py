"""Build the static family from the last complete set of rounded outlines."""

from cmath import phase, rect
from copy import deepcopy
from dataclasses import dataclass
from io import BytesIO
from itertools import pairwise, product
from math import (
    acos,
    asin,
    atan2,
    copysign,
    cos,
    hypot,
    inf,
    pi,
    radians,
    sin,
    sqrt,
    tan,
)
from pathlib import Path
from subprocess import check_output

from fontTools.otlLib.builder import (
    buildCoverage,
    buildLigatureSubstSubtable,
    buildLookup,
    buildPairPosGlyphs,
    buildSingleSubstSubtable,
    buildValue,
)
from fontTools.ttLib import TTFont
from fontTools.ttLib.tables import otTables
from fontTools.ttLib.tables._g_l_y_f import (
    USE_MY_METRICS,
    Glyph,
    GlyphComponent,
    GlyphCoordinates,
)
from fontTools.ttLib.tables.ttProgram import Program
from fontTools.varLib.featureVars import sortFeatureList

from rounding import Pen, round_contour, sweep

VERSION = "2.470"
ROOT = Path(__file__).resolve().parent
BASE = "7a3540b1feda62267b64f7a183937fa6279b1237"
# Up to three f or t join each other, and an i or j that follows them.
RUNS = [
    "".join(letters) + end
    for count in (3, 2, 1)
    for letters in product("ft", repeat=count)
    for end in ("i", "j", "")
    if count > 1 or end
]
LIGATURES = [run for run in RUNS if "t" not in run]
DISCRETIONARY = [run for run in RUNS if "t" in run]
# How far the second letter of a join moves toward the first. The stems in fi and fj stay a bit
# farther apart than those in ij, because the f also closes the gap at the top. An fi is wider than
# an fj, which looks as wide because its tail closes the gap at the bottom.
TIGHTENING = {
    "ij": 52,
    "TT": 160,
    "tt": 66,
    "tf": 66,
    "ft": 48,
    "ff": 46,
    "fi": 46,
    "fj": 80,
    "ti": 32,
    "tj": 5,
}
# The tail of a hooked f takes the place where the tail of j would go.
HOOKED_TIGHTENING = TIGHTENING | {"fj": 46}
# The f of these pairs bends over the next letter and ends in its dot, which it tops by the crest
# or more.
MERGED = ("fi", "fj")
CREST = 14
# How much closer these pairs move in Light and in ExtraBold. Before they join, the gap in tj then
# matches ti, that in fj matches fi, and those in TX and XT match TT.
CLOSER = {"tj": (41, 22), "fj": (40, 20), "TX": (25, 64), "XT": (25, 64)}
# What the operators of ss05 become. Names with an underscore are drawn here.
OPERATORS = {
    "->": "arrowright",
    "<-": "arrowleft",
    "=>": "equal_greater",
    ">=": "greaterequal",
    "<=": "lessequal",
    "==": "equal_equal",
    "===": "equal_equal_equal",
    "!=": "exclam_equal",
    "!==": "exclam_equal_equal",
}
# The bars of = are 400 long. Those of == and === are shorter and stay apart, so that they can be
# counted at text sizes.
EQUAL_LENGTH = 400
BAR_LENGTH = 340
BAR_GAP = 64
# The tops of the crossbar of f and t, and of b, d, h, k and l.
BAR_TOP = 500
ASCENDER = 700
# How far a curved stroke reaches past its original end, as a share of its width. The openings
# of a and e have less room than those of s.
EXTENSION = 0.15
S_EXTENSION = 0.25


def smooth(glyph, pen):
    coords = GlyphCoordinates()
    flags = bytearray()
    ends = []
    start = 0
    for end in glyph.endPtsOfContours:
        points = [complex(x, y) for x, y in glyph.coordinates[start : end + 1]]
        on = [flag & 1 for flag in glyph.flags[start : end + 1]]
        for point, flag in round_contour(points, on, pen):
            coords.append((round(point.real), round(point.imag)))
            flags.append(flag)
        ends.append(len(coords) - 1)
        start = end + 1
    glyph.coordinates, glyph.flags, glyph.endPtsOfContours = coords, flags, ends


def shape_source(font, stem):
    """Correct the source outlines that leave no room for round ends."""
    glyf = font["glyf"]
    slope = tan(radians(-font["post"].italicAngle))
    raise_t(glyf["t"], slope)
    for name in ("dcroat", "hbar"):
        thin_bar(glyf[name], stem, slope)
    for name in ("lslash", "lslash.ss02", "Lslash"):
        fit_slash(glyf[name], slope)
    for name in ("uni0327", "uni0328"):
        raise_neck(glyf[name], 0.65 * stem, slope)
    # The leg of A leans, so its middle lies further left where the ogonek enters it.
    glyf["Aogonek"].components[1].x -= round(0.1 * stem)
    for name, base, mark in (
        ("Aacute", "A", "acutecomb"),
        ("tcaron", "t", "uni030C.alt"),
    ):
        reuse_letter(glyf, name, base, mark)


def raise_t(glyph, slope):
    """Bring the top of t up to the height of b, d, h, k and l."""
    top = max(y for _, y in glyph.coordinates)
    for i, (x, y) in enumerate(glyph.coordinates):
        if y > BAR_TOP + 20:
            glyph.coordinates[i] = x + slope * (ASCENDER - top), y + ASCENDER - top


def thin_bar(glyph, stem, slope):
    """Lower the top edge of the bar so that the stem above it can end in a half circle."""
    edges = {y for _, y in glyph.coordinates if BAR_TOP + 20 < y < ASCENDER}
    # Only a corner of the bar has its control point on an edge.
    controls = (y for (_, y), on in zip(glyph.coordinates, glyph.flags) if not on & 1)
    top = max(edges.intersection(controls))
    target = min(top, max(min(edges) + 0.48 * stem, ASCENDER - 0.5 * stem))
    for i, (x, y) in enumerate(glyph.coordinates):
        if y == top:
            glyph.coordinates[i] = x + slope * (target - top), target


def fit_slash(glyph, slope):
    """Narrow and lengthen a slash that sticks out too little to end in half circles."""
    points, flags = glyph.coordinates, glyph.flags
    n = len(points)
    runs = [[(start + k) % n for k in range(8)] for start in range(n)]
    halves = [
        run
        for run in runs
        if [flags[i] & 1 for i in run] == [1, 1, 0, 1, 1, 0, 1, 1]
        and 0.3 < abs(steepness(points[run[0]], points[run[1]])) < 1
    ]
    height = max(abs(points[half[-1]][1] - points[half[0]][1]) for half in halves)
    reach = min(abs(points[half[3]][0] - points[half[0]][0]) for half in halves)
    if height < 1.7 * reach:
        return
    longer = 12
    ratio = 1.35 * (reach + longer) / height
    for half in halves:
        (ax, ay), (bx, by) = points[half[0]], points[half[-1]]
        lean = steepness(points[half[0]], points[half[1]])
        outward = copysign(longer, points[half[3]][0] - ax)
        for i in half:
            x, y = points[i]
            offset = y - (ay + by) / 2 - lean * (x - (ax + bx) / 2)
            shift = offset * (ratio - 1)
            push = outward if i in half[1:-1] else 0
            points[i] = round(x + slope * shift + push), round(y + shift + lean * push)


def steepness(start, end):
    return (end[1] - start[1]) / (end[0] - start[0]) if end[0] != start[0] else inf


def raise_neck(glyph, top, slope):
    """Redraw the top of a cedilla or ogonek as an upright neck that ends inside the letter."""
    points = glyph.coordinates
    n = len(points)
    ends = [
        [(i + k) % n for k in range(6)]
        for i in range(n)
        if [glyph.flags[(i + k) % n] & 1 for k in range(6)] == [1, 0, 1, 1, 0, 1]
    ]
    end = max(ends, key=lambda end: sum(points[i][1] for i in end))
    left, right = points[end[0]][0], points[end[-1]][0]
    arm = (right - left) / 4
    neck = dict(
        zip(
            end,
            [
                (left, top - arm),
                (left, top),
                (left + arm, top),
                (right - arm, top),
                (right, top),
                (right, top - arm),
            ],
        )
    )
    # A curve that leads into the neck has to arrive upright.
    for i, x in ((end[0] - 1, left), ((end[-1] + 1) % n, right)):
        if not glyph.flags[i] & 1:
            neck[i] = x, points[i][1]
    for i, (x, y) in neck.items():
        points[i] = x + slope * y, y


def reuse_letter(glyf, name, base, mark):
    """Replace a separately drawn accented letter with its parts, keeping the accent in place."""
    glyph = glyf[name]
    if glyph.isComposite():
        return
    accent = max(glyph_contours(glyf, name), key=lambda c: min(y for _, y, _ in c))
    (source,) = glyph_contours(glyf, mark)
    offset = [min(p[k] for p in accent) - min(p[k] for p in source) for k in (0, 1)]
    composite = Glyph()
    composite.numberOfContours = -1
    composite.components = [
        component(base, 0, 0, USE_MY_METRICS),
        component(mark, *offset, 0),
    ]
    glyf[name] = composite


def component(name, x, y, flags):
    part = GlyphComponent()
    part.glyphName, part.x, part.y, part.flags = name, x, y, flags
    return part


def shoulder_end(points):
    # Point 11 starts the shoulder above the left edge of the crossbar.
    return next(i for i in range(11, len(points)) if points[i][1] == 500)


@dataclass(frozen=True)
class Arch:
    """The quarter circle at the top of f, before the italic slant."""

    left: float
    x: float
    y: float
    radius: float
    stem: float
    reach: float
    slope: float

    def slant(self, x, y):
        return x + self.slope * (y - BAR_TOP), y

    def upright(self, x, y):
        return complex(x - self.slope * (y - BAR_TOP), y)


def measure_arch(shoulder, left, right):
    """Measure the shoulder of f between the points where its stem leaves the crossbar."""
    x = left[0]
    slope = (shoulder[0][0] - x) / (shoulder[0][1] - BAR_TOP)
    top = max(point[1] for point in shoulder)
    stem = (right[0] - x) / 2
    reach = max(p[0] - slope * (p[1] - BAR_TOP) for p in shoulder) - x - 2 * stem
    # Keep the original reach. Open the bend in heavy weights to leave room inside.
    radius = max(stem + 22, reach / (1 + sin(radians(30))))
    return Arch(x, x + stem + radius, top - stem - radius, radius, stem, reach, slope)


def draw_f_shoulder(f):
    """Use concentric arcs and a semicircular cap the width of the stem."""
    points = f.coordinates
    right = shoulder_end(points)
    arch = measure_arch(points[11:right], points[10], points[right])
    radius, stem = arch.radius, arch.stem
    coords, flags = [], bytearray()

    def point(x, y, on):
        x, y = arch.slant(x, y)
        coords.append((round(x), round(y)))
        flags.append(on)

    point(arch.left, arch.y, 1)
    angle = pi / 2 - asin(arch.reach / radius - 1)
    sweep(point, arch.x, arch.y, radius + stem, pi, pi / 2)
    sweep(point, arch.x, arch.y, radius + stem, pi / 2, angle)
    sweep(
        point,
        arch.x + radius * cos(angle),
        arch.y + radius * sin(angle),
        stem,
        angle,
        angle - pi,
    )
    sweep(point, arch.x, arch.y, radius - stem, angle, pi / 2)
    sweep(point, arch.x, arch.y, radius - stem, pi / 2, pi)

    f.coordinates = GlyphCoordinates(points[:11] + coords + points[right:])
    f.flags = f.flags[:11] + flags + f.flags[right:]
    f.endPtsOfContours = [len(f.coordinates) - 1]


def hang_dot(arch, dot):
    """Bend f over the next letter in a stroke as wide as its stem, and end it in the dot."""
    xs, ys = [arch.upright(x, y).real for x, y, _ in dot], [y for _, y, _ in dot]
    size = (max(ys) - min(ys)) / 2
    ball = complex(min(xs) + max(xs), min(ys) + max(ys)) / 2
    outline = []

    def point(x, y, on):
        outline.append((*arch.slant(x, y), on))

    def bow(center, radius, start, stop):
        sweep(point, center.real, center.imag, radius, start, stop)

    width = 2 * arch.stem
    reach = ball.real - arch.left
    # One circle runs from the upright stem into the ball. It rises higher where the ball is so far
    # away that it would start below the crossbar.
    drop = reach - (ball.imag + size - BAR_TOP - 14)
    crest = max(CREST, drop**2 / (2 * (reach - size)))
    radius = reach + crest - sqrt(2 * crest * (reach - size))
    bend = complex(arch.left + radius, ball.imag + size + crest - radius)
    # The hollow beside the ball is a circle that touches the ball and the inner edge.
    hollow = (radius - width) / 2
    turn = phase(ball - bend)
    far = radius - size
    back = turn + acos((hollow**2 + far**2 - (hollow + size) ** 2) / (2 * hollow * far))
    pit = bend + rect(hollow, back)
    leave = phase(ball - pit)

    point(arch.left, bend.imag, 1)
    bow(bend, radius, pi, turn)
    bow(ball, size, turn, leave - pi)
    bow(pit, hollow, leave, back)
    bow(bend, radius - width, back, pi)
    return outline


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


def body_first(contours):
    """Put the body of i or j before its dot."""
    return sorted(contours, key=lambda contour: min(y for _, y, _ in contour))


def stem_at(low, high, y):
    # Intersect the left edge of the upright or italic stem with the crossbar.
    slope = (high[0] - low[0]) / (high[1] - low[1])
    return (low[0] + slope * (y - low[1]), y, 1)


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


def join_capitals(first, second):
    (t,), (other,) = first, second
    return [t[:10] + other[10:] + other[:4] + t[16:]]


def reach_under(stem, j):
    """Carry the tail of j under the stem before it, so that both end flush on the left."""
    # Turn through a quarter circle before running level.
    left = next(i for i, (_, y, _) in enumerate(j) if y == 500) - 2
    right = max(i for i, (_, _, on) in enumerate(j) if on)
    x, y, _ = j[left]
    slope = (j[left + 1][0] - x) / (j[left + 1][1] - y)
    width = j[right][0] - x - slope * (j[right][1] - y)
    bottom = j[0][1]
    tip = (stem[0][0] + stem[-1][0]) / 2
    # Leave room for the cap even when the italic j leans over the stem.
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
    return hook


def tucked_j(font, name):
    """Draw a j that moves closer to an i before it and carries its tail under the stem of i."""
    glyf, widths = font["glyf"], font["hmtx"]
    stem, _ = body_first(glyph_contours(glyf, "i", -widths["i"][0]))
    j, dot = body_first(glyph_contours(glyf, name, -TIGHTENING["ij"]))
    width = widths[name][0] - TIGHTENING["ij"]
    return from_contours([reach_under(stem, j), dot]), width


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
        curved_q_counter(counter),
        u,
    ]


def slant(contour, slope):
    return [(x + slope * y, y, on) for x, y, on in contour]


STYLISTIC = {"TT": join_capitals, "Qu": join_qu}


def blend(font, light, heavy):
    """Find the amount for this weight between those for Light and ExtraBold."""
    return light + (heavy - light) * (font["OS/2"].usWeightClass - 300) / 500


def closer(font, pair):
    return round(blend(font, *CLOSER.get(pair, (0, 0))))


def right_side(font, name):
    """Measure the room to the right of an upright stem."""
    middle = BAR_TOP / 2
    edges = [
        stem_at(a, b, middle)[0]
        for contour in glyph_contours(font["glyf"], name)
        for a, b in pairwise([*contour, contour[0]])
        if min(a[1], b[1]) < middle < max(a[1], b[1])
    ]
    return font["hmtx"][name][0] - max(edges)


def join_closer(font, letters):
    """Tell how much closer the next letter follows a join than a lone i or j."""
    # The crossbar ties the last stem to the one before it, so the join ends like n.
    if len(letters) == 1 or letters[-1] not in "ij":
        return 0
    return round(right_side(font, letters[-1]) - right_side(font, "n"))


def join_letters(font, letters, hooked=False):
    """Walk across the tops of the joined bars, then back along their bases."""
    glyf = font["glyf"]
    tightening = HOOKED_TIGHTENING if hooked else TIGHTENING
    if letters in STYLISTIC:
        a, b = letters
        width = font["hmtx"][a][0] - tightening.get(letters, 0)
        contours = STYLISTIC[letters](
            glyph_contours(glyf, a), glyph_contours(glyf, b, width)
        )
        return from_contours(contours), width + font["hmtx"][b][0]
    bottom = (
        glyf["t"].coordinates[4][1]
        if letters[0] == "t"
        else glyf["f"].coordinates[3][1]
    )
    points, upper, lower, dot = [], [], [], []
    width = 0
    for pos, letter in enumerate(letters):
        name = "f.ss03" if hooked and letter == "f" else letter
        before = points
        points, *extra = body_first(glyph_contours(glyf, name, width))
        pair = letters[pos : pos + 2]
        width += font["hmtx"][letter][0] - closer(font, pair) - tightening.get(pair, 0)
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
            if pair in MERGED:
                _, dot = body_first(glyph_contours(glyf, pair[1], width))
                arch = measure_arch(
                    points[left + 1 : right], points[left], points[right]
                )
                shoulder = hang_dot(arch, dot)
                points[left + 1 : right] = shoulder
                right = left + 1 + len(shoulder)
            start = left if pos else 0
            stop = right + 1 if pos + 1 < len(letters) else right + 7
            upper.extend(points[start:stop])
            lower.append(points[right + 7 :] + (points[: left - 6] if pos else []))
        else:
            # The final i or j keeps its right side. Split the left stem at the bar.
            dot = [] if letters[pos - 1 :] in MERGED else extra
            if letters[pos - 1 :] == "fj" and not hooked:
                points = reach_under(before, points)
            corner = next(i for i, (_, y, _) in enumerate(points) if y == BAR_TOP)
            upper.extend(points[corner + 2 :] + points[: corner - 1])
            upper.append(stem_at(points[corner - 2], points[corner - 1], bottom))

    width -= join_closer(font, letters)
    contour = upper + [point for portion in reversed(lower) for point in portion]
    return from_contours([contour, *dot]), width


def polygon(*corners):
    return [(x, y, 1) for x, y in corners]


def draw_bar(left, right, y, thickness):
    low, high = y - thickness / 2, y + thickness / 2
    return polygon((left, low), (left, high), (right, high), (right, low))


def draw_slash(x, y, lean, height, thickness):
    """Draw a slash around a point. It moves to the right by lean for each unit it rises."""
    long = height / 2 / hypot(1, lean)
    short = thickness / 2 / hypot(1, lean)
    return polygon(
        *(
            (x + lean * long * end + short * side, y + long * end - lean * short * side)
            for end, side in ((-1, -1), (1, -1), (1, 1), (-1, 1))
        )
    )


def draw_double_arrow(font, left, tip, y):
    """Give two bars the head of an arrow. They end where they meet its arms."""
    head, bar = blend(font, 57, 112), blend(font, 54, 102)
    rise, run, spread = 234, blend(font, 259, 235), 88
    size = hypot(rise, run)
    # The middle of the arms meets here. Their edges run beside it.
    point = tip - head / 2
    edge = head / 2 * size / rise

    def back(height):
        return point - edge - height * run / rise

    ends = [
        (
            point - run * (1 + head / 2 / size) + side * rise * head / 2 / size,
            rise * (1 + head / 2 / size) + side * run * head / 2 / size,
        )
        for side in (-1, 1)
    ]
    outer, inner = spread + bar / 2, spread - bar / 2
    upper = [(left, inner), (left, outer), (back(outer), outer), *ends]
    lower = [(x, -height) for x, height in reversed(upper)]
    corners = [*upper, (point + edge, 0), *lower]
    corners += [(back(inner), -inner), (back(0), 0), (back(inner), inner)]
    return polygon(*((x, y + height) for x, height in corners))


def draw_operators(font):
    """Draw the operators that the source lacks, with sharp corners for the rounding."""
    glyf = font["glyf"]
    slope = tan(radians(-font["post"].italicAngle))
    rows = [[y for _, y, _ in bar] for bar in glyph_contours(glyf, "equal")]
    heights = [(min(row) + max(row)) / 2 for row in rows]
    middle = sum(heights) / 2
    thickness = max(rows[0]) - min(rows[0])
    side = (font["hmtx"]["equal"][0] - EQUAL_LENGTH) / 2

    def bars(count):
        step = BAR_LENGTH + BAR_GAP
        return [
            draw_bar(side + i * step, side + i * step + BAR_LENGTH, y, thickness)
            for i in range(count)
            for y in heights
        ], 2 * side + count * step - BAR_GAP

    def split_by_slash():
        lean, slash, gap = 0.48, blend(font, 56, 106), blend(font, 45, 38)
        room = slash * hypot(1, lean) / 2 + gap
        width = 2 * (side + BAR_LENGTH + room)
        cut = [(y, width / 2 + lean * (y - middle)) for y in heights]
        return [
            *(draw_bar(side, x - room, y, thickness) for y, x in cut),
            *(draw_bar(x + room, width - side, y, thickness) for y, x in cut),
            draw_slash(width / 2, middle, lean, 580, slash),
        ], width

    drawings = {
        "equal_equal": bars(2),
        "equal_equal_equal": bars(3),
        "exclam_equal_equal": split_by_slash(),
        "equal_greater": ([draw_double_arrow(font, 68, 700, middle)], 768),
    }
    # The italics lean around half the height of x.
    glyphs = {
        name: (
            from_contours(
                [
                    [
                        (x - slope * BAR_TOP / 2, y, on)
                        for x, y, on in slant(contour, slope)
                    ]
                    for contour in contours
                ]
            ),
            round(width),
        )
        for name, (contours, width) in drawings.items()
    }
    # The bars of the lone sign sit higher than those of =.
    drop = round(middle - (glyf["notequal"].yMin + glyf["notequal"].yMax) / 2)
    lowered = [
        [(x + slope * drop, y + drop, on) for x, y, on in contour]
        for contour in glyph_contours(glyf, "notequal")
    ]
    glyphs["exclam_equal"] = from_contours(lowered), font["hmtx"]["notequal"][0]
    return glyphs


def add_lookup(font, *subtables):
    lookups = font["GSUB"].table.LookupList.Lookup
    lookups.append(buildLookup(list(subtables)))
    return len(lookups) - 1


def in_context(font, before, glyphs, after, lookup=None):
    """Apply a lookup to a sequence between others. Without one, keep the sequence as it is."""
    ids = font.getReverseGlyphMap()
    rule = otTables.ChainContextSubst()
    rule.Format = 3
    rule.BacktrackCoverage = [buildCoverage(names, ids) for names in before]
    rule.InputCoverage = [buildCoverage(names, ids) for names in glyphs]
    rule.LookAheadCoverage = [buildCoverage(names, ids) for names in after]
    rule.SubstLookupRecord = []
    if lookup is not None:
        record = otTables.SubstLookupRecord()
        record.SequenceIndex = 0
        record.LookupListIndex = lookup
        rule.SubstLookupRecord.append(record)
    return rule


def add_operators(font):
    """Replace a run of operator characters only if all of it is one operator."""
    names = font.getBestCmap()
    sequences = {
        tuple(names[ord(character)] for character in text): name
        for text, name in OPERATORS.items()
    }
    replace = add_lookup(font, buildLigatureSubstSubtable(sequences))
    signs = sorted({name for sequence in sequences for name in sequence})
    triples = [sequence for sequence in sequences if len(sequence) == 3]
    # The first rule that fits a run decides, so a longer run that is no operator stays as typed.
    return add_lookup(
        font,
        in_context(font, [signs], [signs], []),
        in_context(font, [], [signs] * 3, [signs]),
        in_context(font, [], [set(column) for column in zip(*triples)], [], replace),
        in_context(font, [], [signs] * 2, [signs]),
        in_context(font, [], [signs] * 2, [], replace),
    )


def register(font, tag, lookups, title=None):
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
    record.Feature.LookupListIndex = lookups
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

    for name in ("j", "j.ss04"):
        add(name.replace("j", "j.tucked"), *tucked_j(font, name))
    flags["j.tucked"] = "j.tucked.ss04"

    # Match runs with a t before the standard lookup consumes the f in them.
    lookups = {}
    for tag, sequences in (("dlig", (*DISCRETIONARY, *STYLISTIC)), ("liga", LIGATURES)):
        substitutions = {}
        for text in sequences:
            name = "_".join(text)
            add(name, *join_letters(font, text), kind=2)
            substitutions[tuple(text)] = name
            if "f" in text:
                hooks[name] = name + ".ss03"
                add(hooks[name], *join_letters(font, text, hooked=True), kind=2)
        lookups[tag] = [add_lookup(font, buildLigatureSubstSubtable(substitutions))]
    for name, drawing in draw_operators(font).items():
        add(name, *drawing, kind=2)
    font.setGlyphOrder(glyf.glyphOrder)
    # Tuck in the j last, so that the i before it can join an f or t first.
    tuck = add_lookup(font, buildSingleSubstSubtable({"j": "j.tucked"}))
    before = ["i", *("_".join(run) for run in RUNS if run.endswith("i"))]
    lookups["dlig"].append(
        add_lookup(font, in_context(font, [before], [["j"]], [], tuck))
    )
    for tag, indices in lookups.items():
        register(font, tag, indices)
    for tag, mapping, title in (
        ("ss03", hooks, "Hooked f"),
        ("ss04", flags, "Flagged j"),
    ):
        register(
            font, tag, [add_lookup(font, buildSingleSubstSubtable(mapping))], title
        )
    register(font, "ss05", [add_operators(font)], "Code operators")
    sortFeatureList(font["GSUB"].table)


def kern_feature(font):
    records = font["GPOS"].table.FeatureList.FeatureRecord
    return next(r.Feature for r in records if r.FeatureTag == "kern")


def kerning(font, left, right):
    total = 0
    for index in kern_feature(font).LookupListIndex:
        for subtable in font["GPOS"].table.LookupList.Lookup[index].SubTable:
            if left not in subtable.Coverage.glyphs:
                continue
            if subtable.Format == 1:
                pairs = subtable.PairSet[subtable.Coverage.glyphs.index(left)]
                records = [r for r in pairs.PairValueRecord if r.SecondGlyph == right]
                if not records:
                    continue
                (record,) = records
            else:
                row = subtable.Class1Record[subtable.ClassDef1.classDefs.get(left, 0)]
                record = row.Class2Record[subtable.ClassDef2.classDefs.get(right, 0)]
            total += getattr(record.Value1, "XAdvance", 0)
            break
    return total


def outer_letters(name):
    letters = name.split(".")[0].split("_")
    return letters[0], letters[-1]


def pair_kerning(font):
    """Kern joins and the tucked j like the letters at their ends, and move the CLOSER pairs."""
    names = font.getGlyphOrder()
    pairs = {}
    for join in (name for name in names if "_" in name or name.startswith("j.tucked")):
        first, last = outer_letters(join)
        for name in names:
            pairs[name, join] = kerning(font, name, first)
            pairs[join, name] = kerning(font, last, name)
            if name.startswith("j.tucked"):
                # The tail has to end flush with the stem of i.
                letters = join.split(".")[0].replace("_", "")
                pairs[join, name] += join_closer(font, letters)
    for pair in CLOSER:
        for left in (name for name in names if outer_letters(name)[1] == pair[0]):
            for right in (name for name in names if outer_letters(name)[0] == pair[1]):
                pairs[left, right] = kerning(font, *pair) - closer(font, pair)
    return {
        pair: (buildValue({"XAdvance": amount}), None)
        for pair, amount in pairs.items()
        if amount
    }


def space_terminals(font):
    weight = font["OS/2"].usWeightClass
    # The shoulder gets closer to the o as the strokes get heavier.
    amount = round(40 - (weight - 300) * 0.06)
    pairs = pair_kerning(font) | {("r", "o"): (buildValue({"XAdvance": -amount}), None)}
    if weight >= 700:
        # The tail of j reaches under the stem of q.
        pairs |= {
            ("q", name): (buildValue({"XAdvance": 28}), None) for name in j_forms(font)
        }
    if weight >= 800:
        space_heavy_terminals(font, pairs)
    lookups = font["GPOS"].table.LookupList.Lookup
    kern_feature(font).LookupListIndex.append(len(lookups))
    lookups.append(buildLookup(buildPairPosGlyphs(pairs, font.getReverseGlyphMap())))


def j_forms(font):
    bases = ("j", "uni0237", "jcircumflex")
    return [name for name in font.getGlyphOrder() if name.split(".")[0] in bases]


def space_heavy_terminals(font, pairs):
    """Give projecting tips clearance in heavy weights."""
    weight = font["OS/2"].usWeightClass

    def space(lefts, rights, amount):
        adjustment = buildValue({"XAdvance": round(amount * (weight - 700) / 200)})
        for left in lefts:
            for right in rights:
                pairs[left, right] = adjustment, None

    names = font.getGlyphOrder()
    f_ends = [name for name in names if outer_letters(name)[1] == "f"]
    f_forms = [name for name in names if name == "f" or name.startswith(("f_", "f."))]
    t_forms = [name for name in names if name == "t" or name.startswith("t_")]
    space(
        ["r", "racute", "rcaron", "uni0157"],
        f_forms + t_forms + ["z", "zacute", "zcaron", "zdotaccent"],
        32,
    )
    tails = ["q"]
    if font["post"].italicAngle:
        tails += ["j", "j.tucked"]
        space(["j", "j.tucked"], j_forms(font), 45)
        space(["g"], j_forms(font), 22)
        space(f_ends, ["T"], 22)
    space(tails, [name for name in f_forms if name.endswith(".ss03")], 24)


def build(source, output):
    font = TTFont(BytesIO(source), recalcTimestamp=False)
    glyf = font["glyf"]
    inset = 1.12 * (font["OS/2"].usWeightClass / 100 + 6)
    stem = glyf["dotlessi"].coordinates[7][0] - glyf["dotlessi"].coordinates[4][0]
    shape_source(font, stem)
    draw_f_shoulder(glyf["f"])
    add_features(font, stem)
    space_terminals(font)
    for name, glyph in glyf.items():
        if glyph.numberOfContours > 0:
            extension = S_EXTENSION if name in ("s", "S") else EXTENSION
            smooth(glyph, Pen(stem, inset, extension))
    for name, glyph in glyf.items():
        if glyph.numberOfContours:
            glyph.recalcBounds(glyf)
            font["hmtx"][name] = font["hmtx"][name][0], glyph.xMin
    font["head"].fontRevision = float(VERSION)
    for record in font["name"].names:
        if record.nameID in (3, 5):
            value = (
                f"Version {VERSION}"
                if record.nameID == 5
                else f"{VERSION};{record.toUnicode()}"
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
