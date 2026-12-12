"""Check both exports against the original static fonts."""

from io import BytesIO
from subprocess import check_output

import ots
import pathops
import uharfbuzz as hb
from fontTools.ttLib import TTFont

from build import BASE, DISCRETIONARY, LIGATURES, ROOT


def layout(font, text, features):
    buf = hb.Buffer()
    buf.add_str(text)
    buf.guess_segment_properties()
    hb.shape(font, buf, features)
    return buf


def shape(font, text, features):
    return [
        font.glyph_to_string(info.codepoint)
        for info in layout(font, text, features).glyph_infos
    ]


def outline(font, name):
    path = pathops.Path()
    font["glyf"][name].draw(path.getPen(font.getGlyphSet()), font["glyf"])
    return path


def contours(font, name):
    return len(list(pathops.simplify(outline(font, name)).contours))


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
    ):
        for features in ({}, {"ss03": True, "ss04": True}):
            buf = layout(shaper, pair, features)
            left, right = [
                outline(font, shaper.glyph_to_string(g.codepoint))
                for g in buf.glyph_infos
            ]
            offset = buf.glyph_positions[0].x_advance
            overlap = pathops.op(
                left,
                right.transform(1, 0, 0, 1, offset, 0),
                pathops.PathOp.INTERSECTION,
            )
            assert overlap.area < 1, (pair, features)


def check_hooks(font):
    glyf = font["glyf"]

    def points(name):
        glyph = glyf[name]
        return [
            (x, y, flag & 1) for (x, y), flag in zip(glyph.coordinates, glyph.flags)
        ]

    # Exclude the small fillets where the shoulder joins the crossbar.
    top = [point for point in points("f") if point[1] > 500]
    tail = [point for point in points("f.ss03") if point[1] < 0]
    shoulder = top[1 : 1 + len(tail)]
    assert len(shoulder) == len(tail) > 0
    dx = shoulder[0][0] + tail[0][0]
    assert tail == [(dx - x, 500 - y, flag) for x, y, flag in shoulder]
    for name in font.getGlyphOrder():
        if not name.endswith(".ss03"):
            continue
        outline_points = points(name)
        offset = 0
        for letter in name.split(".")[0].split("_"):
            if letter == "f":
                for curve in (shoulder, tail):
                    translated = [(x + offset, y, flag) for x, y, flag in curve]
                    start = outline_points.index(translated[0])
                    assert outline_points[start : start + len(curve)] == translated, (
                        name
                    )
            offset += font["hmtx"][letter][0]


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
    check_spacing(font, shaper)
    # Both forms of Q share the inner curve, including its control points.
    q, qu = font["glyf"]["Q"], font["glyf"]["Q_u"]
    assert (
        q.coordinates[q.endPtsOfContours[0] + 1 :]
        == qu.coordinates[qu.endPtsOfContours[0] + 1 : qu.endPtsOfContours[1] + 1]
    )
    adjustments = []
    for text, left in (("ro", "r"), ("rro", "r_r")):
        buf = layout(shaper, text, {"dlig": True})
        adjustments.append(buf.glyph_positions[0].x_advance - font["hmtx"][left][0])
    assert adjustments[0] == adjustments[1] < 0
    for letter, tag in (("f", "ss03"), ("j", "ss04"), ("ȷ", "ss04"), ("ĵ", "ss04")):
        base = font.getBestCmap()[ord(letter)]
        assert shape(shaper, letter, {}) == [base]
        assert shape(shaper, letter, {tag: True}) == [base + "." + tag]
    for pair in ("ct", "st", "sp", "tl", "fl"):
        assert shape(shaper, pair, {"dlig": True}) == list(pair)
    assert shape(shaper, "little", {"dlig": True}) == ["l", "i", "t_t", "l", "e"]
    for word, join in (("lifting", "f_t_i"), ("outfit", "t_f_i")):
        assert join in shape(shaper, word, {"dlig": True})
        assert join + ".ss03" in shape(shaper, word, {"dlig": True, "ss03": True})
    assert "f_i" in shape(shaper, "outfit", {})
    for optional in (False, True):
        for hooked in (False, True):
            features = {"dlig": optional, "ss03": hooked}
            for prefix in ("f", "ff", "tf"):
                assert shape(shaper, prefix + "l", features) == [
                    *shape(shaper, prefix, features),
                    "l",
                ]
    for text, count in (("Th", 1), ("Qu", 3), ("ij", 4), ("rr", 1)):
        name = "_".join(text)
        assert shape(shaper, text, {}) == list(text)
        assert shape(shaper, text, {"dlig": True}) == [name]
        assert contours(font, name) == count, name
        original_width = sum(font["hmtx"][ch][0] for ch in text)
        if text in ("rr", "ij"):
            assert font["hmtx"][name][0] < original_width
        else:
            assert font["hmtx"][name][0] == original_width
    assert shape(shaper, "ij", {"dlig": True, "ss04": True}) == ["i_j.ss04"]
    assert contours(font, "i_j.ss04") == 4
    for text in LIGATURES + DISCRETIONARY:
        name = "_".join(text)
        options = {"dlig": True} if text in DISCRETIONARY else {}
        assert shape(shaper, text, options) == [name], text
        if text in DISCRETIONARY:
            assert name not in shape(shaper, text, {})
            assert name in shape(shaper, "a" + text + "a", options)
        assert font["hmtx"][name][0] == sum(font["hmtx"][letter][0] for letter in text)
        if "f" in text:
            assert shape(shaper, text, {**options, "ss03": True}) == [name + ".ss03"]
            assert contours(font, name + ".ss03") == 1 + text.endswith("i"), name
        assert shape(shaper, text, {"liga": False}) == list(text), text
        assert contours(font, name) == 1 + text.endswith("i"), name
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
