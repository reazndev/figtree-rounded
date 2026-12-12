"""Check both exports against the original static fonts."""

from io import BytesIO
from subprocess import check_output

import ots
import pathops
import uharfbuzz as hb
from fontTools.ttLib import TTFont

from build import BASE, LIGATURES, ROOT


def shape(font, text, features):
    buf = hb.Buffer()
    buf.add_str(text)
    buf.guess_segment_properties()
    hb.shape(font, buf, features)
    return [font.glyph_to_string(info.codepoint) for info in buf.glyph_infos]


def contours(font, name):
    path = pathops.Path()
    font["glyf"][name].draw(path.getPen(), font["glyf"])
    return len(list(pathops.simplify(path).contours))


def check(path, original):
    ots.sanitize(str(path), check=True, capture_output=True)
    font = TTFont(path)
    assert font.getBestCmap() == original.getBestCmap()
    assert font.getTableData("GPOS") == original.getTableData("GPOS")
    for name in original.getGlyphOrder():
        assert font["hmtx"][name][0] == original["hmtx"][name][0], name
        if original["glyf"][name].numberOfContours > 0:
            assert contours(font, name) == contours(original, name), name

    data = BytesIO()
    font.flavor = None
    font.save(data)
    shaper = hb.Font(hb.Face(data.getvalue()))
    for text in LIGATURES:
        name = "_".join(text)
        assert shape(shaper, text, {}) == [name], text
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
