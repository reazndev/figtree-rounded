# Figtree Rounded

A rounded version of [Figtree](https://github.com/erikdkennedy/figtree) by Erik Kennedy, all credit goes to him. I love Figtree, but round corners are also very nice :)

See it in use at [ruu.by](https://ruu.by).

Seven weights from Light to Black, each with an italic. Use `fonts/ttf` for desktop apps and Figma, and `fonts/woff2` for the web. Licensed under the [SIL Open Font License 1.1](LICENSE), like the original.

## Rebuild the fonts

Version 2.100 rounds the existing outlines and adds standard ligatures for fi, fl, ff, ffi and ffl.
The build reads the original TTFs from Git commit `7a3540b` so repeated builds never round a
corner twice. Use a clone with that commit in its history. The build replaces both export folders'
font files and leaves the separate upright UFO project alone.

Run these commands in a Python virtual environment.

```sh
python -m pip install -r requirements.txt
python build.py
python check_fonts.py
```
