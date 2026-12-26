# Figtree Rounded

A rounded version of [Figtree](https://github.com/erikdkennedy/figtree) by Erik Kennedy, all credit goes to him. I love Figtree, but round corners are also very nice :)

See it in use at [ruu.by](https://ruu.by).

Six weights from Light to ExtraBold, each with an italic. Available in `fonts/ttf` and `fonts/woff2`.

Licensed under the [SIL Open Font License 1.1](LICENSE), like the original.

## Letter styles and ligatures

Try "Quiet", "butter", "vrij", "tijd", "bootje" and "ATTIC" with discretionary ligatures on and off.

| OpenType setting | Effect | Default |
| --- | --- | --- |
| `liga` | Joins up to three f, and an i or j after them. The last f arches over the i or j and ends in its dot | On |
| `dlig` | Does the same for runs of f and t, such as tt, ti, tj, tfi and ftfi. Also joins TT and Qu, and moves a j under the i before it | Off |
| `ss03` | Gives f a leftward hook below the baseline, including in ligatures | Off |
| `ss04` | Adds a short rightward stroke at the top of j, ȷ and ĵ | Off |
| `ss05` | Turns `->`, `<-`, `=>`, `>=`, `<=`, `!=` and `!==` into symbols and moves the bars of `==` and `===` closer. Longer runs such as `<=>` stay as typed | Off |

To enable all four optional settings on the web, use this CSS.

```css
font-feature-settings: "ss03" 1, "ss04" 1, "ss05" 1, "dlig" 1;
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
