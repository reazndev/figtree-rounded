"""Build the static family from the last complete set of rounded outlines."""

from io import BytesIO
from math import sqrt
from pathlib import Path
from subprocess import check_output

import pathops
from fontTools.otlLib.builder import buildLigatureSubstSubtable, buildLookup
from fontTools.pens.ttGlyphPen import TTGlyphPen
from fontTools.ttLib import TTFont
from fontTools.ttLib.tables import otTables
from fontTools.ttLib.tables._g_l_y_f import GlyphCoordinates
from fontTools.varLib.featureVars import sortFeatureList

ROOT = Path(__file__).resolve().parent
BASE = "7a3540b1feda62267b64f7a183937fa6279b1237"
LIGATURES = ("ffi", "ffl", "ff", "fi", "fl")


def arc(a, b, c):
    """Split a circular conic at its midpoint, preserving both tangents."""
    u, v = a - b, c - b
    if min(abs(u), abs(v)) < 5 or abs(abs(u) - abs(v)) > 2:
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


def round_contour(points, on, inset):
    n = len(points)
    # Let opposing quarter circles meet at the middle of a short flat cap.
    for i in range(n):
        j = (i + 1) % n
        if not (on[i] and on[j] and not on[i - 1] and not on[(j + 1) % n]):
            continue
        a, b = points[i - 1], points[(j + 1) % n]
        span = abs(b - a)
        if not 0 < abs(points[i] - points[j]) < span * 0.24:
            continue
        ends = (i - 2, (j + 2) % n)
        if not all(on[k] for k in (*ends, i - 3, (j + 3) % n)):
            continue
        u, v = points[ends[0]] - a, points[ends[1]] - b
        if min(abs(u), abs(v)) < 5 or abs(u / abs(u) - v / abs(v)) > 0.05:
            continue
        if abs(((b - a) / u).real) > 0.5:
            continue
        if min(abs(points[i - 3] - a), abs(points[(j + 3) % n] - b)) < span:
            continue
        points[i] = points[j] = (a + b) / 2
        points[ends[0]] = a + u / abs(u) * span / 2
        points[ends[1]] = b + v / abs(v) * span / 2

    for i, b in enumerate(points):
        a, c = points[i - 1], points[(i + 1) % n]
        if not on[i] and on[i - 1] and on[(i + 1) % n]:
            yield from ((p, 0) for p in arc(a, b, c))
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


def smooth(glyph, inset):
    coords = GlyphCoordinates()
    flags = bytearray()
    ends = []
    start = 0
    for end in glyph.endPtsOfContours:
        points = [complex(x, y) for x, y in glyph.coordinates[start : end + 1]]
        on = [flag & 1 for flag in glyph.flags[start : end + 1]]
        for point, flag in round_contour(points, on, inset):
            coords.append((round(point.real), round(point.imag)))
            flags.append(flag)
        ends.append(len(coords) - 1)
        start = end + 1
    glyph.coordinates, glyph.flags, glyph.endPtsOfContours = coords, flags, ends


def join_letters(font, letters):
    glyf = font["glyf"]
    # The f crossbar has the same height as the i stem in every style.
    f = glyf["f"].coordinates
    bottom, top = f[3][1], f[10][1]
    path = pathops.Path()
    width = 0
    left = None
    for letter in letters:
        coords, _, _ = glyf[letter].getCoordinates(glyf)
        part = pathops.Path()
        glyf[letter].draw(part.getPen(font.getGlyphSet()), glyf)
        path.addPath(part.transform(1, 0, 0, 1, width, 0))
        slope = (coords[3][0] - coords[2][0]) / (coords[3][1] - coords[2][1])
        if left is not None:
            # Join the previous f to the next stem, following the italic slant.
            if letter == "i":
                x = width + (coords[4][0] + coords[7][0]) / 2
            else:
                x = width + coords[3][0] + slope * (top - coords[3][1]) + 12
            path.moveTo(left, top)
            path.lineTo(x, top)
            path.lineTo(x - slope * (top - bottom), bottom)
            path.lineTo(left - slope * (top - bottom), bottom)
            path.close()
        left = width + f[10][0] + 12
        width += font["hmtx"][letter][0]
    pen = TTGlyphPen(None)
    pathops.simplify(path, clockwise=True).draw(pen)
    return pen.glyph(), width


def add_ligatures(font):
    substitutions = {}
    for letters in LIGATURES:
        name = "_".join(letters)
        glyph, width = join_letters(font, letters)
        font["glyf"][name] = glyph
        font["hmtx"][name] = width, 0
        font["GDEF"].table.GlyphClassDef.classDefs[name] = 2
        substitutions[tuple(letters)] = name

    font.setGlyphOrder(font["glyf"].glyphOrder)
    table = font["GSUB"].table
    record = otTables.FeatureRecord()
    record.FeatureTag = "liga"
    record.Feature = otTables.Feature()
    record.Feature.FeatureParams = None
    record.Feature.LookupListIndex = [len(table.LookupList.Lookup)]
    table.LookupList.Lookup.append(
        buildLookup([buildLigatureSubstSubtable(substitutions)])
    )
    for script in table.ScriptList.ScriptRecord:
        for lang in [
            script.Script.DefaultLangSys,
            *(r.LangSys for r in script.Script.LangSysRecord),
        ]:
            lang.FeatureIndex.append(len(table.FeatureList.FeatureRecord))
    table.FeatureList.FeatureRecord.append(record)
    sortFeatureList(table)


def build(source, output):
    font = TTFont(BytesIO(source), recalcTimestamp=False)
    add_ligatures(font)
    glyf = font["glyf"]
    inset = font["OS/2"].usWeightClass / 100 + 6
    for glyph in glyf.values():
        if glyph.numberOfContours > 0:
            smooth(glyph, inset)
    for name, glyph in glyf.items():
        if glyph.numberOfContours:
            glyph.recalcBounds(glyf)
            font["hmtx"][name] = font["hmtx"][name][0], glyph.xMin
    font["head"].fontRevision = 2.1
    for record in font["name"].names:
        if record.nameID in (3, 5):
            value = (
                "Version 2.100" if record.nameID == 5 else "2.100;" + record.toUnicode()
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
