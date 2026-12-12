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
    for pair in ("qj", "jj", "gj", "rt", "rf", "rz", "fT", "qf", "jf"):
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


def check(path, original):
    ots.sanitize(str(path), check=True, capture_output=True)
    font = TTFont(path)
    assert font.getBestCmap() == original.getBestCmap()
    # The heavy styles append a kerning lookup after the original positioning rules.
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
    check_spacing(font, shaper)
    for letter, tag in (("f", "ss03"), ("j", "ss04"), ("ȷ", "ss04"), ("ĵ", "ss04")):
        base = font.getBestCmap()[ord(letter)]
        assert shape(shaper, letter, {}) == [base]
        assert shape(shaper, letter, {tag: True}) == [base + "." + tag]
    for text in LIGATURES + DISCRETIONARY:
        name = "_".join(text)
        options = {"dlig": True} if text in DISCRETIONARY else {}
        assert shape(shaper, text, options) == [name], text
        if text in DISCRETIONARY:
            assert name not in shape(shaper, text, {})
        if "f" in text:
            assert shape(shaper, text, {**options, "ss03": True}) == [name + ".ss03"]
            assert contours(font, name + ".ss03") == 1 + text.endswith("i"), name
        assert shape(shaper, text, {"liga": False}) == list(text), text
        assert contours(font, name) == 1 + text.endswith("i"), name
    return font


if __name__ == "__main__":
    paths = sorted((ROOT / "fonts/ttf").glob("*.ttf"))
    assert len(paths) == 14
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
