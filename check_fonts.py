"""Check both exports against the original static fonts."""

from cmath import phase
from io import BytesIO
from itertools import pairwise
from math import radians
from subprocess import check_output

import ots
import pathops
import uharfbuzz as hb
from fontTools.ttLib import TTFont

from build import (
    BASE,
    CLOSER,
    DISCRETIONARY,
    HOOKED_TIGHTENING,
    LIGATURES,
    MERGED,
    OPERATORS,
    ROOT,
    RUNS,
    TIGHTENING,
    glyph_contours,
    join_closer,
)
from rounding import OVERSHOOT


def layout(font, text, features, language="en"):
    buf = hb.Buffer()
    buf.add_str(text)
    buf.guess_segment_properties()
    buf.language = language
    hb.shape(font, buf, features)
    return buf


def shape(font, text, features, language="en"):
    return [
        font.glyph_to_string(info.codepoint)
        for info in layout(font, text, features, language).glyph_infos
    ]


def outline(font, name):
    path = pathops.Path()
    font["glyf"][name].draw(path.getPen(font.getGlyphSet()), font["glyf"])
    return path


def advance(shaper, text, features):
    return sum(p.x_advance for p in layout(shaper, text, features).glyph_positions)


def tightened(text, tightening=TIGHTENING):
    return sum(tightening.get(a + b, 0) for a, b in pairwise(text))


def contours(font, name):
    return len(list(pathops.simplify(outline(font, name)).contours))


def check_areas(font, original):
    """Find shapes that the rounding cut away. A join has to keep what its letters had."""
    known = set(original.getGlyphOrder())
    for name in font.getGlyphOrder():
        if font["glyf"][name].numberOfContours < 1 or name in OPERATORS.values():
            continue
        parts = [name] if name in known else name.split(".")[0].split("_")
        before = sum(abs(outline(original, part).area) for part in parts)
        assert abs(outline(font, name).area) > 0.85 * before, name


def check_corners(font):
    """Find outer corners that the rounding missed. Outer corners turn right."""
    glyf = font["glyf"]
    for name in font.getGlyphOrder():
        if glyf[name].numberOfContours < 1:
            continue
        for contour in glyph_contours(glyf, name):
            points = [complex(x, y) for x, y, _ in contour]
            for i, (before, point, after) in enumerate(
                zip(points[-1:] + points, points, points[1:] + points[:1])
            ):
                # A control point turns without being a corner.
                if contour[i][2] and before != point != after:
                    turn = phase((after - point) / (point - before))
                    assert turn > -radians(45), (name, point)


def check_heights(font, original):
    glyf = font["glyf"]
    tops = [glyf[name].yMax for name in (*"bdhklt", "dcroat", "hbar")]
    assert max(tops) - min(tops) <= 2, tops
    # Making room for round stroke ends must not flatten the bowls.
    for letters, side in (("agmnpq", "yMax"), ("abdgu", "yMin")):
        for name in letters:
            drift = getattr(glyf[name], side) - getattr(original["glyf"][name], side)
            assert abs(drift) <= 1, (name, side)


def check_overshoot(font):
    """Find round shapes that end short of the others or reach past them."""
    names = font.getBestCmap()
    for letters, side, line in (
        ("acemnopqrsuvwxy", "yMax", 500),
        ("bdhklACGHIJKMNOQSUVWXY0123468?", "yMax", 700),
        ("abcdefhiklmnorstuvwxACGHIJKMNORSUVWXY0134678", "yMin", 0),
        ("gpqy", "yMin", -200),
    ):
        for letter in letters:
            reach = abs(getattr(font["glyf"][names[ord(letter)]], side) - line)
            assert abs(reach - OVERSHOOT) <= 4, (letter, side, reach)


def check_spacing(font, shaper):
    for pair in (
        "ro",
        "qj",
        "jj",
        "gj",
        "ta",
        "tz",
        "rt",
        "rf",
        "rz",
        "fT",
        "qf",
        "jf",
        *CLOSER,
    ):
        for features in ({}, {"ss03": True, "ss04": True}):
            features = {**features, "liga": False}
            assert not overlap(font, shaper, pair, features), (pair, features)


def check_hooks(font):
    glyf = font["glyf"]

    def points(name):
        glyph = glyf[name]
        return [
            (x, y, flag & 1) for (x, y), flag in zip(glyph.coordinates, glyph.flags)
        ]

    # Exclude the two points of each fillet where the shoulder joins the crossbar.
    shoulder = [point for point in points("f") if point[1] > 500][2:-2]
    tail = [point for point in points("f.ss03") if point[1] < 0]
    assert len(shoulder) == len(tail) > 0
    dx = shoulder[0][0] + tail[0][0]
    assert tail == [(dx - x, 500 - y, flag) for x, y, flag in shoulder]
    for name in font.getGlyphOrder():
        if not name.endswith(".ss03"):
            continue
        outline_points = points(name)
        offset = 0
        letters = name.split(".")[0].split("_")
        for letter, following in zip(letters, [*letters[1:], ""]):
            if letter == "f":
                # The shoulder that runs into a dot has a shape of its own.
                merged = letter + following in MERGED
                for curve in (tail,) if merged else (shoulder, tail):
                    translated = [(x + offset, y, flag) for x, y, flag in curve]
                    start = outline_points.index(translated[0])
                    assert outline_points[start : start + len(curve)] == translated, (
                        name
                    )
            offset += font["hmtx"][letter][0]
            offset -= tightened(letter + following, HOOKED_TIGHTENING)


def check_tucked_j(font, shaper):
    """Follow every glyph that ends in i with a j, which has to reach under it untouched."""
    for run in ("", *RUNS):
        text = run.removesuffix("j").removesuffix("i") + "ij"
        for hooked in (False, True):
            for flagged in (False, True):
                features = {"dlig": True, "ss03": hooked, "ss04": flagged}
                names = shape(shaper, text, features)
                assert names[-1] == "j.tucked" + ".ss04" * flagged, (text, names)
                assert names[:-1] == shape(shaper, text[:-1], features), text
                separate = advance(shaper, "ij", {}) - font["hmtx"]["i"][0]
                extra = font["hmtx"]["j.ss04"][0] - font["hmtx"]["j"][0]
                expected = separate - TIGHTENING["ij"] + extra * flagged
                assert font["hmtx"][names[-1]][0] == expected, text
                # The j keeps its distance from i, even where other letters follow closer.
                kern = advance(shaper, text, features) - expected
                kern -= advance(shaper, text[:-1], features)
                assert abs(kern - join_closer(font, text[:-1])) <= 1, text
                assert not overlap(font, shaper, text, features), text
        assert shape(shaper, text, {})[-1] == "j", text
    for name in ("j.tucked", "j.tucked.ss04"):
        assert contours(font, name) == 2, name


def check_operators(font, shaper):
    names = font.getBestCmap()
    for text, name in OPERATORS.items():
        typed = [names[ord(character)] for character in text]
        assert shape(shaper, text, {"dlig": True}) == typed, text
        assert shape(shaper, f"a{text}b", {"ss05": True}) == ["a", name, "b"], text
    # Part of a longer run must not turn into an operator.
    for text in ("<->", "<=>", "-->", "==>", ">>=", "====", "!===", "<!--", "====="):
        typed = [names[ord(character)] for character in text]
        assert shape(shaper, text, {"ss05": True}) == typed, text
    glyf = font["glyf"]
    for name, count in (
        ("equal_equal", 4),
        ("equal_equal_equal", 6),
        ("exclam_equal", contours(font, "notequal")),
        ("exclam_equal_equal", 5),
        ("equal_greater", 1),
    ):
        assert contours(font, name) == count, name
        middle = (glyf[name].yMin + glyf[name].yMax) / 2
        expected = (glyf["equal"].yMin + glyf["equal"].yMax) / 2
        assert abs(middle - expected) <= 2, name


def overlap(font, shaper, text, features):
    """Tell whether the last two glyphs of a text touch."""
    buf = layout(shaper, text, features)
    left, right = [
        outline(font, shaper.glyph_to_string(g.codepoint)) for g in buf.glyph_infos[-2:]
    ]
    offset = buf.glyph_positions[-2].x_advance
    moved = right.transform(1, 0, 0, 1, offset, 0)
    return pathops.op(left, moved, pathops.PathOp.INTERSECTION).area >= 1


def check(path, original):
    ots.sanitize(str(path), check=True, capture_output=True)
    font = TTFont(path)
    assert font.getBestCmap() == original.getBestCmap()
    # The build appends a kerning lookup after the original positioning rules.
    baseline = original["GPOS"].table.LookupList.Lookup
    current = font["GPOS"].table.LookupList.Lookup
    assert current[: len(baseline)] == baseline
    for name in original.getGlyphOrder():
        assert font["hmtx"][name][0] == original["hmtx"][name][0], name
        if original["glyf"][name].numberOfContours > 0:
            assert contours(font, name) == contours(original, name), name

    data = BytesIO()
    font.flavor = None
    font.save(data)
    shaper = hb.Font(hb.Face(data.getvalue()))
    check_hooks(font)
    check_areas(font, original)
    check_corners(font)
    check_heights(font, original)
    check_overshoot(font)
    check_spacing(font, shaper)
    check_tucked_j(font, shaper)
    check_operators(font, shaper)
    q, qu = font["glyf"]["Q"], font["glyf"]["Q_u"]
    assert (
        q.coordinates[q.endPtsOfContours[0] + 1 :]
        != qu.coordinates[qu.endPtsOfContours[0] + 1 : qu.endPtsOfContours[1] + 1]
    )
    assert advance(shaper, "ro", {}) < font["hmtx"]["r"][0] + font["hmtx"]["o"][0]
    for letter, tag in (("f", "ss03"), ("j", "ss04"), ("ȷ", "ss04"), ("ĵ", "ss04")):
        base = font.getBestCmap()[ord(letter)]
        assert shape(shaper, letter, {}) == [base]
        assert shape(shaper, letter, {tag: True}) == [base + "." + tag]
    for pair in ("ct", "st", "sp", "tl", "fl", "Th", "rr", "CA", "Cv", "Sw"):
        assert shape(shaper, pair, {"dlig": True}) == list(pair)
    assert shape(shaper, "little", {"dlig": True}) == ["l", "i", "t_t", "l", "e"]
    for word, join in (("lifting", "f_t_i"), ("outfit", "t_f_i")):
        assert join in shape(shaper, word, {"dlig": True})
        assert join + ".ss03" in shape(shaper, word, {"dlig": True, "ss03": True})
    # Turkish tells i from ı by the dot, so the f must not take it.
    assert shape(shaper, "fi", {}, "tr") == ["f", "i.loclTRK"]
    for optional in (False, True):
        for hooked in (False, True):
            features = {"dlig": optional, "ss03": hooked}
            for prefix in ("f", "ff", "tf"):
                assert shape(shaper, prefix + "l", features) == [
                    *shape(shaper, prefix, features),
                    "l",
                ]
    for text, count in (
        ("TT", 1),
        ("Qu", 3),
    ):
        name = "_".join(text)
        assert shape(shaper, text, {}) == list(text)
        assert shape(shaper, text, {"dlig": True}) == [name]
        assert contours(font, name) == count, name
        assert font["hmtx"][name][0] == advance(shaper, text, {}) - tightened(text)
    # A join keeps the kerning of the letters at its ends.
    for text, join in (
        ("ATTA", "TT"),
        ("LTTe", "TT"),
        ("XTTX", "TT"),
        ("tte", "tt"),
        ("ffo", "ff"),
    ):
        joined = advance(shaper, text, {"dlig": True})
        separate = advance(shaper, text, {"liga": False})
        assert separate - joined == tightened(join), text
    for pair in CLOSER:
        separate = sum(font["hmtx"][letter][0] for letter in pair)
        assert advance(shaper, pair, {"liga": False}) < separate, pair
    assert shape(shaper, "article", {"dlig": True}) == [*"ar", "t_i", *"cle"]
    assert shape(shaper, "fj", {"ss04": True}) == ["f_j"]
    for text in LIGATURES + DISCRETIONARY:
        name = "_".join(text)
        count = 1 + (text.endswith(("i", "j")) and not text.endswith(MERGED))
        options = {"dlig": True} if text in DISCRETIONARY else {}
        assert shape(shaper, text, options) == [name], text
        if text.endswith(MERGED):
            assert shape(shaper, text, {})[-1].endswith("_".join(text[-2:])), text
        if text in DISCRETIONARY:
            assert name not in shape(shaper, text, {})
            assert name in shape(shaper, "a" + text + "a", options)
        separate = advance(shaper, text, {"liga": False})
        expected = separate - tightened(text) - join_closer(font, text)
        # The build measures the stems before it rounds the outlines.
        assert abs(font["hmtx"][name][0] - expected) <= text.endswith(("i", "j")), text
        if "f" in text:
            assert shape(shaper, text, {**options, "ss03": True}) == [name + ".ss03"]
            assert contours(font, name + ".ss03") == count, name
        assert shape(shaper, text, {"liga": False}) == list(text), text
        assert contours(font, name) == count, name
    return font


if __name__ == "__main__":
    paths = sorted((ROOT / "fonts/ttf").glob("*.ttf"))
    assert len(paths) == 12
    assert not any("Black" in path.stem for path in paths)
    assert {path.stem for path in paths} == {
        path.stem for path in (ROOT / "fonts/woff2").glob("*.woff2")
    }
    for path in paths:
        print(path.stem)
        source = check_output(
            ["git", "show", f"{BASE}:{path.relative_to(ROOT)}"], cwd=ROOT
        )
        original = TTFont(BytesIO(source))
        desktop = check(path, original)
        web = check(ROOT / "fonts/woff2" / (path.stem + ".woff2"), original)
        assert desktop.getGlyphOrder() == web.getGlyphOrder()
        for name in desktop.getGlyphOrder():
            a, b = desktop["glyf"], web["glyf"]
            assert a[name].getCoordinates(a) == b[name].getCoordinates(b), name
