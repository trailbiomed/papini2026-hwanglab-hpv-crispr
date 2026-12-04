# Vendored fonts

`LiberationSans-Regular.ttf` and `LiberationSans-Bold.ttf`, Liberation Fonts 2.x, SIL Open Font
License 1.1. Upstream: https://github.com/liberationfonts

## Why these files are in the repo

matplotlib bundles exactly one font family, DejaVu Sans, and finds everything else through the
operating system. Liberation Sans is installed on most Linux distributions and on no stock macOS,
so a theme that merely names it renders in Liberation here and silently falls back to DejaVu on a
colleague's laptop. The figures would then differ between machines while the code and the data
were identical, which is the one failure this repo is built to prevent.

Vendoring the two faces the theme actually uses removes the operating system from the question.
`hpvfxg.figures.theme` registers them by path and raises if they are missing, so a missing font
fails loudly rather than changing the figures.

Italics are not vendored because no figure uses them. Add the italic faces here if that changes.
