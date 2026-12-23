"""Round the corners and stroke ends of a TrueType contour.

A contour is cut at its corners into sides. Two neighbouring corners at the end of a stroke
become one round tip. Every other corner gets an arc of its own.

Points are complex numbers. A segment is (start, end) for a line and (start, control, end) for a
curve, and a side is a list of segments. Ink lies to the right of the direction of travel, so an
outer corner turns right.
"""

from cmath import phase, rect
from dataclasses import dataclass
from itertools import pairwise
from math import ceil, cos, pi, sin, sqrt, tan

# The source fonts rounded each corner by this share of the stem and left the original corner
# behind as the control point.
SOURCE_RADIUS = 0.45

# Shorter steps and sides only add kinks. The source has some, and rounding to whole units
# makes more.
SHORTEST_STEP = 3
SHORTEST_SIDE = 6

# An arc in an acute outer corner has to start further out to look as round as one in a square
# corner. This limit keeps it from cutting off too much.
LONGEST_OUTER_REACH = 1.6

# The bowls reach past these lines by the overshoot. A round stroke end touches a line in one point
# as well, so it has to go as far to look equally long. So does the point where two strokes meet,
# which is at most this many stems wide.
LINES = {-200: -1, 0: -1, 500: 1, 700: 1}
OVERSHOOT = 12
LONGEST_POINT = 1.4

# Where to look for the part of a curved stroke that has an even width, in widths from its end. Its
# edges may run this far from parallel there. A stroke that bends less from there on counts as
# straight.
EVEN_FROM, EVEN_TO = 0.6, 2.2
LARGEST_SKEW = 0.04
SMALLEST_BEND = 0.1


@dataclass(frozen=True)
class Pen:
    """The measures of one style: its stem, the reach of an inner corner and the curve extension."""

    stem: float
    inset: float
    extension: float


@dataclass
class Tip:
    """The round end of a stroke. Depths are the lengths to trim from the two edges."""

    depths: tuple
    outline: list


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


def unit(vector):
    return vector / abs(vector)


def cross(a, b):
    return (a.conjugate() * b).imag


def dot(a, b):
    return (a.conjugate() * b).real


# Segments and sides


def at(segment, t):
    a, *_, b = segment
    if len(segment) == 2:
        return a + (b - a) * t
    return (1 - t) ** 2 * a + 2 * t * (1 - t) * segment[1] + t * t * b


def split(segment, t):
    middle = at(segment, t)
    a, *_, b = segment
    if len(segment) == 2:
        return (a, middle), (middle, b)
    c = segment[1]
    return (a, a + (c - a) * t, middle), (middle, c + (b - c) * t, b)


def reverse(side):
    return [segment[::-1] for segment in reversed(side)]


def leaving(side):
    return unit(side[0][1] - side[0][0])


def arriving(side):
    return unit(side[-1][-1] - side[-1][-2])


def length(side):
    def measure(segment):
        steps = 1 if len(segment) == 2 else 16
        stops = [at(segment, i / steps) for i in range(steps + 1)]
        return sum(abs(q - p) for p, q in pairwise(stops))

    return sum(map(measure, side))


def is_straight(side):
    a, b = side[0][0], side[-1][-1]
    return abs(b - a) < 1 or all(
        abs(cross(unit(b - a), p - a)) < 2 for segment in side for p in segment
    )


def trim(side, depth):
    """Remove a length from the start of a side."""
    for i, segment in enumerate(side):
        size = length([segment])
        if depth < size:
            low, high = 0.0, 1.0
            while high - low > 1e-4:
                middle = (low + high) / 2
                if length([split(segment, middle)[0]]) < depth:
                    low = middle
                else:
                    high = middle
            return [split(segment, low)[1], *side[i + 1 :]]
        depth -= size
    end = side[-1][-1]
    return [(end, end)]


def point_at(side, depth):
    return trim(side, depth)[0][0]


def nearest(side, point):
    """Return the distance from a point to a side, and how far along the side that is."""
    best = None
    travelled = 0
    for segment in side:
        if len(segment) == 2:
            a, b = segment
            t = min(1, max(0, dot(b - a, point - a) / abs(b - a) ** 2))
        else:
            step = 1 / 12
            t = min(
                (i * step for i in range(13)), key=lambda t: abs(at(segment, t) - point)
            )
            while step > 1e-3:
                step /= 2
                t = min(
                    (max(0, t - step), t, min(1, t + step)),
                    key=lambda t: abs(at(segment, t) - point),
                )
        distance = abs(at(segment, t) - point)
        if best is None or distance < best[0]:
            best = distance, travelled + length([split(segment, t)[0]])
        travelled += length([segment])
    return best


# Reading a contour


def is_source_corner(a, c, b, stem, between_lines):
    u, v = a - c, b - c
    if min(abs(u), abs(v)) <= 1:
        return False
    towards = dot(unit(u), unit(v))
    # A gentle bend with nearly equal arms can also be part of a bowl.
    slack = 2 if towards > -0.5 else 1.5
    return (
        max(abs(u), abs(v)) < SOURCE_RADIUS * stem + 2
        and (between_lines or abs(abs(u) - abs(v)) <= slack)
        and -0.83 < towards < 0.94
    )


def read_segments(points, on, stem):
    """Restore the sharp source corners and add the on-curve points that TrueType implies."""
    n = len(points)
    first = next(i for i in range(n) if on[i])
    segments, start, control, implied = [], points[first], None, False
    for i in range(first + 1, first + n + 1):
        point = points[i % n]
        if not on[i % n]:
            if control is not None:
                segments.append((start, control, (control + point) / 2))
                start, implied = segments[-1][-1], True
            control = point
            continue
        if abs(point - start) < SHORTEST_STEP:
            if segments:
                segments[-1] = (*segments[-1][:-1], point)
        elif control is None or min(abs(control - start), abs(control - point)) < 1:
            segments.append((start, point))
        elif not implied and is_source_corner(
            start, control, point, stem, on[(i - 3) % n] and on[(i + 1) % n]
        ):
            segments += [(start, control), (control, point)]
        else:
            segments.append((start, control, point))
        start, control, implied = point, None, False
    # A dropped step can leave a gap where the contour closes.
    segments[0] = (segments[-1][-1], *segments[0][1:])
    return segments


def merge_lines(side):
    merged = side[:1]
    for segment in side[1:]:
        a, b = merged[-1], segment
        if len(a) == len(b) == 2 and abs(unit(a[1] - a[0]) - unit(b[1] - b[0])) < 0.03:
            merged[-1] = (a[0], b[1])
        else:
            merged.append(segment)
    return merged


def read_sides(points, on, stem):
    """Cut a contour at its corners. Side i runs from corner i to corner i + 1."""
    segments = read_segments(points, on, stem)
    corners = [
        i
        for i, segment in enumerate(segments)
        if abs(arriving([segments[i - 1]]) - leaving([segment])) > 0.35
    ]
    if not corners:
        return []
    start = corners[0]
    segments = segments[start:] + segments[:start]
    stops = [i - start for i in corners] + [len(segments)]
    sides = []
    for a, b in pairwise(stops):
        side = merge_lines(segments[a:b])
        if length(side) >= SHORTEST_SIDE:
            sides.append(side)
    # Close the gaps that the dropped sides leave.
    for before, after in zip(sides[-1:] + sides, sides):
        after[0] = (before[-1][-1], *after[0][1:])
    return sides


# Rounding


def turns_right(before, after):
    return cross(arriving(before), leaving(after)) < 0


def end_axis(before, after):
    """The direction from the end of a stroke back along its middle."""
    return unit(leaving(after) - arriving(before))


def stroke_width(before, flat, after):
    """The width of the stroke that ends at this side, or None if no stroke does."""
    a, b = flat[0][0], flat[-1][-1]
    if (
        not is_straight(flat)
        or not turns_right(before, flat)
        or not turns_right(flat, after)
        or abs(arriving(before) + leaving(after)) > 0.42
    ):
        return None
    axis = end_axis(before, after)
    width = cross(axis, b - a)
    # A slanted end has one longer edge, so measure both from the middle of the end.
    slant = dot(b - a, axis) / 2
    if (
        width < 0.6 * abs(b - a)
        or min(length(before) - slant, length(after) + slant) < width / 5
    ):
        return None
    return width


def find_stroke_ends(sides, stem):
    """Find the sides that close a stroke. A squat shape ends across its narrow direction."""
    n = len(sides)
    widths = {
        i: stroke_width(sides[i - 1], sides[i], sides[(i + 1) % n]) for i in range(n)
    }
    ends = set()
    for i in sorted((i for i in widths if widths[i]), key=widths.get):
        if widths[i] < 1.5 * stem and not ends & {(i - 1) % n, (i + 1) % n}:
            ends.add(i)
    return ends


def meet_overshoot(sides, ends, stem):
    """Move the stroke ends and points on a line of the alphabet until they reach the overshoot."""
    n = len(sides)
    for i, flat in enumerate(sides):
        before, after = sides[i - 1], sides[(i + 1) % n]
        a, b = flat[0][0], flat[-1][-1]
        side = LINES.get(round(a.imag))
        if side is None or abs(a.imag - b.imag) > 1 or arriving(before).imag * side < 0:
            continue
        if i in ends:
            # The round end of a slanted stroke rises past the middle of its flat end.
            axis = end_axis(before, after)
            rise = OVERSHOOT - cross(axis, b - a) / 2 * (1 - abs(axis.imag))
        elif is_point(before, flat, after, stem):
            rise = OVERSHOOT
        else:
            continue
        p, q = (
            corner + edge * side * rise / edge.imag
            for corner, edge in ((a, arriving(before)), (b, leaving(after)))
        )
        sides[i] = [(p, q)]
        sides[i - 1] = move_end(before, p)
        sides[(i + 1) % n] = reverse(move_end(reverse(after), q))


def is_point(before, flat, after, stem):
    """Tell whether two strokes meet in this short side, as at the top of A."""
    return (
        abs(flat[-1][-1] - flat[0][0]) < LONGEST_POINT * stem
        and turns_right(before, flat)
        and turns_right(flat, after)
        and leaving(after).imag * arriving(before).imag < 0
    )


def move_end(side, point):
    """Move the end of a side along its last direction."""
    if len(side[-1]) == 2:
        return [*side[:-1], (side[-1][0], point)]
    return [*side, (side[-1][-1], point)]


def level_point(segment):
    """Return where a curve runs level, or None if it does not."""
    if len(segment) == 2:
        return None
    a, control, b = segment
    start, stop = (control - a).imag, (b - control).imag
    return start / (start - stop) if start * stop <= 0 and start != stop else None


def lower_joint(bowl, edge, room):
    """Move the point where a bowl meets a stem until the stem's edge is long enough.

    The bowl arrives at the joint and the edge leaves it. The bowl stretches between its top or
    bottom and the joint. The tangent there is level, so the bowl stays smooth and keeps its
    height.
    """
    missing = room - length(edge)
    levels = [
        (i, t) for i, piece in enumerate(bowl) if (t := level_point(piece)) is not None
    ]
    is_joint = is_straight(edge) and len(bowl[-1]) == 3
    if missing <= 0 or not is_joint or not levels:
        return bowl, edge
    i, t = levels[-1]
    before, after = split(bowl[i], t)
    joint, shift = edge[0][0], -leaving(edge) * missing
    slope = shift / (joint - after[0]).imag

    def stretch(piece):
        return tuple(point + slope * (point - after[0]).imag for point in piece)

    pieces = [*bowl[:i], before, *map(stretch, [after, *bowl[i + 1 :]])]
    return (
        [piece for piece in pieces if length([piece]) >= 1],
        [(joint + shift, edge[-1][-1])],
    )


def make_room(sides, ends, pen):
    """Lengthen the short edges between a bowl and a stroke end or an outer corner."""
    n = len(sides)
    for i in range(n):
        if i in ends:
            after, radius = (i + 1) % n, abs(sides[i][-1][-1] - sides[i][0][0]) / 2
        elif (i - 1) % n not in ends and turns_right(sides[i - 1], sides[i]):
            after, radius = i, pen.stem / 2
        else:
            continue
        bowl, edge = i - 2, i - 1
        if not turns_right(sides[bowl], sides[edge]):
            room = radius + corner_reach(sides[bowl], sides[edge], pen) + 2
            sides[bowl], sides[edge] = lower_joint(sides[bowl], sides[edge], room)
        bowl, edge = (after + 1) % n, after
        if not turns_right(sides[edge], sides[bowl]):
            room = radius + corner_reach(sides[edge], sides[bowl], pen) + 2
            flipped = lower_joint(reverse(sides[bowl]), reverse(sides[edge]), room)
            sides[bowl], sides[edge] = map(reverse, flipped)


def is_curved_end(before, after):
    """Tell whether either edge still curves where the stroke ends."""

    def is_curved(side, segment):
        # A curve also ends in a short line, where the source corner was restored.
        return not is_straight(side) and (
            len(segment) == 3 or length([segment]) < width / 2
        )

    width = abs(after[0][0] - before[-1][-1])
    return is_curved(before, before[-1]) or is_curved(after, after[0])


def lengthen_curve(before, flat, after, extension):
    """Extend a curved stroke along its tangents by a share of its width.

    A curved stroke turns the most just before it ends. A half circle would replace that part and
    leave a flat shoulder.
    """
    a, b = before[-1][-1], after[0][0]
    if not is_curved_end(before, after):
        return before, flat, after
    p = a + arriving(before) * extension * abs(b - a)
    q = b - leaving(after) * extension * abs(b - a)
    return [*before, (a, p)], [(p, q)], [(q, b), *after]


def level_depth(edge):
    """How far along an edge its first highest or lowest point lies, or its end if it has none."""
    travelled = 0
    for segment in edge:
        t = level_point(segment)
        if t is not None:
            return travelled + length([split(segment, t)[0]])
        travelled += length([segment])
    return travelled


def find_even_run(left, right, width):
    """Return the depths where the edges of a stroke run parallel, as far back as possible.

    The run lies past the top or bottom of an arch, so that a new end cannot change its height.
    """
    limits = [
        min(level_depth(edge), length(edge) - width / 4) for edge in (left, right)
    ]
    for i in range(16, -1, -1):
        depth = width * (EVEN_FROM + (EVEN_TO - EVEN_FROM) * i / 16)
        if depth > limits[0]:
            continue
        rest = trim(left, depth)
        _, opposite = nearest(right, rest[0][0])
        if (
            width / 4 <= opposite <= limits[1]
            and abs(cross(leaving(rest), leaving(trim(right, opposite)))) < LARGEST_SKEW
        ):
            return depth, opposite
    return None


def even_tip(before, flat, after, extension):
    """Redraw the end of a curved stroke at an even width, or return None if that cannot work.

    The source strokes grow or shrink toward their flat ends, which makes a round end look like a
    knob or a point. The middle of the new end follows a circle to where the old end was.
    """
    left, right = reverse(before), after
    a, b = flat[0][0], flat[-1][-1]
    axis = end_axis(before, after)
    run = find_even_run(left, right, abs(b - a))
    if not run:
        return None
    p, q = map(point_at, (left, right), run)
    middle, half = (p + q) / 2, (p - q) / 2
    end = (a + b) / 2 + axis * (abs(half) - extension * abs(b - a))
    turn = 2 * phase((end - middle) / (unit(half) * -1j))
    # In a bend tighter than half the stroke, the inner edge would run backwards.
    is_tight = abs(end - middle) / 2 < abs(half) * sin(abs(turn) / 2)
    if is_tight or abs(turn) < SMALLEST_BEND:
        return None
    return Tip(run, bent_end(middle, half, end, turn))


def bent_end(middle, half, end, turn):
    """Draw a stroke along a circle from its middle to the center of its round end."""
    outline = [(middle + half, 1)]

    def add(x, y, on):
        outline.append((complex(x, y), on))

    def bow(center, spoke, turn):
        start = phase(spoke)
        sweep(add, center.real, center.imag, abs(spoke), start, start + turn)

    tip = half * rect(1, turn)
    path = (end - middle) / 2
    center = middle + path + path * 1j / tan(turn / 2)
    bow(center, middle + half - center, turn)
    bow(end, tip, -pi)
    bow(center, end - tip - center, -turn)
    return [*outline, (middle - half, 1)]


def round_tip(before, flat, after):
    """Fit a circle that touches both edges of a stroke and the middle of its end."""
    left, right = reverse(before), after
    a, b = flat[0][0], flat[-1][-1]
    end = (a + b) / 2
    axis = end_axis(before, after)
    across = axis * 1j
    radius = cross(axis, b - a) / 2
    centre = end + axis * radius
    for _ in range(24):
        (to_left, depth_left), (to_right, depth_right) = (
            nearest(edge, centre) for edge in (left, right)
        )
        radius = (to_left + to_right) / 2
        side_step = (to_right - to_left) / 2
        lateral = dot(centre - end, across) + side_step
        centre = end + axis * radius + across * lateral
    room = min(length(left) - depth_left, length(right) - depth_right)
    if room > 0.5:
        p, q = point_at(left, depth_left), point_at(right, depth_right)
        start = phase(p - centre)
        stop = start - (start - phase(q - centre)) % (2 * pi)
        outline = [(p, 1)]

        def add(x, y, on):
            outline.append((complex(x, y), on))

        sweep(add, centre.real, centre.imag, radius, start, stop)
        return Tip((depth_left, depth_right), outline)
    return flat_tip(left, right, end, axis)


def flat_tip(left, right, end, axis):
    """Close a stub that is too short for a half circle with half an ellipse."""
    height = 0.88 * min(
        length(edge) + dot(edge[0][0] - end, axis) for edge in (left, right)
    )
    depths = tuple(height - dot(edge[0][0] - end, axis) for edge in (left, right))
    p, q = map(point_at, (left, right), depths)
    centre, half = (p + q) / 2, (p - q) / 2
    outline = [(p, 1)]

    def add(x, y, on):
        outline.append((centre + half * x - axis * height * y, on))

    sweep(add, 0, 0, 1, 0, pi)
    return Tip(depths, outline)


def arc(a, b, c):
    """Draw a circular arc with quadratics. The control point b lies where the tangents meet."""
    u, v = a - b, c - b
    if min(abs(u), abs(v)) < 5:
        return [(a, 1), (b, 0), (c, 1)]
    weight = sqrt((1 - dot(unit(u), unit(v))) / 2)
    left, right = b + u / (1 + weight), b + v / (1 + weight)
    middle = (left + right) / 2
    if weight >= 0.55:
        return [(a, 1), (left, 0), (middle, 1), (right, 0), (c, 1)]
    return arc(a, left, middle) + arc(middle, right, c)[1:]


def tangent_crossing(before, after):
    p, q = before[-1][-1], after[0][0]
    u, v = arriving(before), leaving(after)
    middle = (p + q) / 2
    if abs(cross(u, v)) < 0.05:
        return middle
    crossing = p + u * cross(q - p, v) / cross(u, v)
    # Beside a curve, a shallow corner can put the crossing behind one of its sides.
    is_between = dot(crossing - p, u) > 0 and dot(q - crossing, v) > 0
    return crossing if is_between else middle


def corner_reach(before, after, pen):
    """How far along each side a corner's arc should start."""
    if not turns_right(before, after):
        # A longer arc would leave a ledge where a bowl meets a stem.
        return pen.inset
    # The cosine and sine of half the angle between the sides.
    towards = dot(-arriving(before), leaving(after))
    cosine, sine = sqrt((1 + towards) / 2), sqrt((1 - towards) / 2)
    return pen.stem / 2 * min(LONGEST_OUTER_REACH, max(1, cosine / max(sine, 1e-3)))


def close_strokes(sides, ends, pen):
    """Draw the tip of every stroke. Curved strokes get longer first."""
    n = len(sides)
    tips = {}
    for i in ends:
        before, after = sides[i - 1], sides[(i + 1) % n]
        if n == 2:
            # One side runs around the whole stroke. Each half is an edge of its own.
            middle = len(after) // 2
            before, after = before[middle:], after[:middle]
        tips[i] = is_curved_end(before, after) and even_tip(
            before, sides[i], after, pen.extension
        )
        if not tips[i]:
            before, sides[i], after = lengthen_curve(
                before, sides[i], after, pen.extension
            )
            tips[i] = round_tip(before, sides[i], after)
        if n == 2:
            sides[i - 1] = after + before
        else:
            sides[i - 1], sides[(i + 1) % n] = before, after
    return tips


def measure_cuts(sides, tips, pen):
    """Return the length that each side loses at its start and at its end."""
    n = len(sides)
    cuts = [[0, 0] for _ in range(n)]
    for i, tip in tips.items():
        cuts[i - 1][1], cuts[(i + 1) % n][0] = tip.depths
    lengths = [length(side) for side in sides]
    reach = {
        i: corner_reach(sides[i - 1], sides[i], pen)
        for i in range(n)
        if i not in tips and (i - 1) % n not in tips
    }

    def room(corner, side, neighbour):
        if neighbour in reach:
            share = reach[corner] / (reach[corner] + reach[neighbour])
            return lengths[side] * share
        # A tip has already taken what it needs.
        return lengths[side] - sum(cuts[side])

    # Leave a piece of every side, because its direction sets the arc.
    arms = {
        i: min(
            reach[i],
            0.96 * room(i, (i - 1) % n, (i - 1) % n),
            0.96 * room(i, i, (i + 1) % n),
        )
        for i in reach
    }
    for i, arm in arms.items():
        cuts[i - 1][1] = cuts[i][0] = arm
    return cuts


def draw_outline(sides, tips, cuts):
    trimmed = [
        None if i in tips else reverse(trim(reverse(trim(side, start)), stop))
        for i, (side, (start, stop)) in enumerate(zip(sides, cuts))
    ]
    outline = []
    for i, side in enumerate(trimmed):
        if i in tips:
            outline += tips[i].outline
            continue
        before = trimmed[i - 1]
        if before and cuts[i][0] >= 2:
            outline += arc(before[-1][-1], tangent_crossing(before, side), side[0][0])
        for a, *control, b in side:
            outline += [(a, 1), *((c, 0) for c in control), (b, 1)]
    return outline


def round_contour(points, on, pen):
    """Return the (point, on-curve) pairs of the rounded contour."""
    # A ring has short curves that look like source corners, but it has no lines.
    has_lines = any(on[i - 1] and on[i] for i in range(len(points)))
    sides = read_sides(points, on, pen.stem if has_lines else 0)
    if not sides:
        return simplify(zip(points, on))
    ends = find_stroke_ends(sides, pen.stem)
    meet_overshoot(sides, ends, pen.stem)
    make_room(sides, ends, pen)
    tips = close_strokes(sides, ends, pen)
    return simplify(draw_outline(sides, tips, measure_cuts(sides, tips, pen)))


def is_repeat(first, second):
    (p, before), (q, after) = first, second
    return before == after and abs(q - p) < (SHORTEST_STEP if before else 1)


def simplify(outline):
    """Round to whole units, then drop repeated points and points that TrueType implies."""
    points = []
    for point, on in outline:
        point = complex(round(point.real), round(point.imag))
        # Drop the control point of a curve that is too short to see.
        if (
            on
            and len(points) > 1
            and points[-2][1]
            and is_repeat(points[-2], (point, on))
        ):
            points.pop()
        if not points or not is_repeat(points[-1], (point, on)):
            points.append((point, on))
    if is_repeat(points[0], points[-1]):
        points.pop()
    n = len(points)

    def is_implied(i):
        (a, before), (p, on), (b, after) = points[i - 1], points[i], points[(i + 1) % n]
        return on and not before and not after and abs(p - (a + b) / 2) <= 0.75

    # Keep the first point so that every contour starts on the curve.
    return [pair for i, pair in enumerate(points) if i == 0 or not is_implied(i)]
