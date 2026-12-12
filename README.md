# Figtree Rounded

A rounded version of [Figtree](https://github.com/erikdkennedy/figtree) by Erik Kennedy, all credit goes to him. I love Figtree, but round corners are also very nice :)

See it in use at [ruu.by](https://ruu.by).

Seven weights from Light to Black, each with an italic. Use `fonts/ttf` for desktop apps and Figma, and `fonts/woff2` for the web. Licensed under the [SIL Open Font License 1.1](LICENSE), like the original.

## Letter styles and ligatures

Version 2.300 adds arched joins for ct, st and sp, plus shared crossbars for ti, tl, tti
and ttl. Try "act", "stay", "spin", "time", "atlas", "setting" and "little" with
discretionary ligatures on and off.

| OpenType setting | Effect | Default |
| --- | --- | --- |
| `liga` | Joins fi, fl, ff, ffi and ffl | On |
| `dlig` | Joins ct, st, sp, ft, fft, tt, tf, ti, tl, tti and ttl | Off |
| `ss03` | Gives f a leftward hook below the baseline, including in ligatures | Off |
| `ss04` | Adds a short rightward stroke at the top of j, ȷ and ĵ | Off |

To enable all three optional settings on the web, use this CSS.

```css
font-feature-settings: "ss03" 1, "ss04" 1, "dlig" 1;
```

## Rebuild the fonts

The build reads the original TTFs from Git commit `7a3540b` so repeated builds never round a
corner twice. Use a clone with that commit in its history. The build replaces both export folders'
font files and leaves the separate upright UFO project alone.

Run these commands in a Python virtual environment.

```sh
python -m pip install -r requirements.txt
python build.py
python check_fonts.py
```
