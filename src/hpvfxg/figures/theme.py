"""One figure style for the whole manuscript.

The authors' earlier analysis notebooks had none. They render interactive Bokeh, Altair and
Plotly inline, save nothing, and hardcode a different palette in every cell. A preprint needs the
opposite: static files, one palette, one set of sizes, reproducible bytes.

The print figures are drawn with plotnine, which renders through matplotlib and so keeps the
vector output and the deterministic bytes, while giving faceting and a grammar that suits tidy
per-sample data. The matplotlib rc below still applies: it is what plotnine draws onto, so
anything not set by the plotnine theme is inherited from it.

Colours are chosen to stay distinguishable in grayscale print and for the common forms of colour
vision deficiency, so no pair that must be told apart differs in hue alone.
"""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.figure import Figure

from hpvfxg.screens import REPO_ROOT

#: Journal double-column width, inches.
DOUBLE_WIDTH = 7.09

#: Fonts shipped in the repo. matplotlib bundles only DejaVu Sans and finds everything else
#: through the operating system, so naming a font the OS happens to have renders one way here and
#: silently falls back elsewhere. Registering by path takes the OS out of it.
FONT_DIR = REPO_ROOT / "assets" / "fonts"
FONT_FAMILY = "Liberation Sans"
FONT_FILES = ("LiberationSans-Regular.ttf", "LiberationSans-Bold.ttf")


def register_fonts() -> str:
    """Register the vendored faces and confirm they are the ones that will be drawn.

    Registering is not enough. matplotlib resolves a family by name across everything it knows
    about, so on a machine that also has Liberation Sans installed system-wide the OS copy can win
    over the vendored one. That is harmless when the two files are identical and not harmless when
    they are different releases of the font, which would change glyph metrics and so the figure.
    So every other Liberation Sans entry is dropped from matplotlib's list (ubuntu-26.04 runners
    ship a different release), and the check after it confirms the vendored file won.

    Both failure modes raise instead of falling back. A font that changes under the figures while
    the code and the data stay identical is the silent difference the committed figures exist to
    rule out.
    """
    missing = [name for name in FONT_FILES if not (FONT_DIR / name).exists()]
    if missing:
        raise FileNotFoundError(
            f"vendored font(s) missing from {FONT_DIR}: {', '.join(missing)}. "
            "They are tracked in the repo; restore them rather than letting matplotlib fall back, "
            "which would silently change every figure."
        )
    for name in FONT_FILES:
        font_manager.fontManager.addfont(str(FONT_DIR / name))
    manager = font_manager.fontManager
    manager.ttflist = [
        entry
        for entry in manager.ttflist
        if entry.name != FONT_FAMILY or Path(entry.fname).parent == FONT_DIR
    ]
    manager._findfont_cached.cache_clear()  # pyright: ignore[reportAttributeAccessIssue]

    # Check every face, not just Regular: Bold sets every title and facet label, and a system copy
    # can win the lookup for one weight while the vendored file wins for the other.
    for name in FONT_FILES:
        weight = "bold" if "Bold" in name else "normal"
        properties = font_manager.FontProperties(family=[FONT_FAMILY], weight=weight)
        try:
            resolved = Path(font_manager.findfont(properties, fallback_to_default=False))
        except ValueError as error:
            raise RuntimeError(
                f"{FONT_FAMILY} {weight} did not register from {FONT_DIR}; matplotlib would "
                "otherwise fall back silently."
            ) from error
        vendored = FONT_DIR / name
        if resolved != vendored and resolved.read_bytes() != vendored.read_bytes():
            raise RuntimeError(
                f"{FONT_FAMILY} {weight} resolved to {resolved}, which differs from the vendored "
                f"{vendored}. Two releases of the font would render the figures differently; "
                "remove or update the system copy so the two agree."
            )
    return FONT_FAMILY

#: Donor is the comparison this paper makes most often, so it gets the most separable pair: the
#: Okabe-Ito blue and orange, which differ in lightness as well as hue. Donor is encoded as colour
#: and only colour; shape carries sample role (see ROLE_SHAPES).
DONOR_COLORS = {"1": "#0072B2", "2": "#E69F00", None: "#8d99ae"}

#: Selection by beta sign in the hit figures. The same Okabe-Ito pair as the donors, defined
#: separately so that recolouring one cannot recolour the other. No figure encodes both.
SELECTION_COLORS = {"pos": "#0072B2", "neg": "#E69F00"}

#: Genes that are not hits, drawn behind the hits.
NOT_A_HIT_COLOR = "#c3cad2"

GRID_COLOR = "#d8dee4"
TEXT_COLOR = "#1a1a1a"

RC: dict[str, object] = {
    "figure.dpi": 150,
    "savefig.dpi": 400,
    "savefig.bbox": "tight",
    "savefig.pad_inches": 0.02,
    # Reproducible bytes: matplotlib stamps a creation date into SVG and PDF metadata otherwise,
    # so the same figure would differ on every rebuild and the round-trip check could not pass.
    "svg.hashsalt": "hpvfxg",
    "pdf.compression": 9,
    # Embed text as TrueType, not matplotlib's default Type 3. A Type 3 PDF opens in Illustrator
    # with every character as a separate path, so a caption cannot be selected, retyped or
    # restyled, and the font cannot be substituted. 42 keeps text as text.
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
    "font.family": "sans-serif",
    # Set in use(), after the vendored faces are registered. Never a bare name with fallbacks:
    # a fallback list is how a figure changes font without anyone noticing.
    "font.sans-serif": [FONT_FAMILY],
    "font.size": 7,
    "axes.titlesize": 8,
    "axes.labelsize": 7,
    "axes.titleweight": "bold",
    "axes.labelcolor": TEXT_COLOR,
    "axes.edgecolor": "#495057",
    "axes.linewidth": 0.6,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "axes.axisbelow": True,
    "grid.color": GRID_COLOR,
    "grid.linewidth": 0.4,
    "xtick.labelsize": 7.5,
    "ytick.labelsize": 7.5,
    "xtick.color": TEXT_COLOR,
    "ytick.color": TEXT_COLOR,
    "xtick.major.width": 0.6,
    "ytick.major.width": 0.6,
    "legend.fontsize": 6,
    "legend.frameon": False,
    "lines.linewidth": 1.2,
    "lines.markersize": 4,
    "text.color": TEXT_COLOR,
    "figure.facecolor": "white",
    "axes.facecolor": "white",
}


def use() -> None:
    """Register the vendored font and apply the manuscript style to the current session."""
    register_fonts()
    # RcParams keys are typed as a closed Literal union, so no str-keyed mapping or str subscript
    # can satisfy the stubs. The call is correct; only the stub cannot express it.
    mpl.rcParams.update(RC)  # pyright: ignore[reportArgumentType, reportCallIssue]


#: Role is marker shape; donor is colour. One channel per variable, in both libraries.
ROLE_SHAPES = {"timepoint": "o", "pDNA library": "D", "unassigned": "X"}

PANEL_GRID = "#dfe4ea"
STRIP_FILL = "#eef1f4"
SUBTITLE_COLOR = "#5a6570"


def paper_theme(*, base_size: int = 8, figure_size: tuple[float, float] = (4.2, 3.0)):
    """The plotnine theme every print panel is built on."""
    from plotnine import (
        element_blank,
        element_line,
        element_rect,
        element_text,
        theme,
        theme_minimal,
    )

    return theme_minimal(base_size=base_size) + theme(
        figure_size=figure_size,
        text=element_text(color=TEXT_COLOR),
        plot_title=element_text(weight="bold", size=base_size + 1, ha="left"),
        plot_subtitle=element_text(size=base_size - 0.5, color=SUBTITLE_COLOR, ha="left"),
        axis_title=element_text(size=base_size - 0.5),
        axis_text=element_text(size=base_size - 0.5, color="#495057"),
        panel_grid_major=element_line(color=PANEL_GRID, size=0.4),
        panel_grid_minor=element_blank(),
        strip_background=element_rect(fill=STRIP_FILL, color="none"),
        strip_text=element_text(weight="bold", size=base_size - 1),
        legend_title=element_text(size=base_size - 1.5),
        legend_text=element_text(size=base_size - 2),
        legend_key_size=8,
        panel_spacing=0.035,
    )


def donor_palette() -> dict[str, str]:
    """Donor display name to colour, for a plotnine or Altair manual scale."""
    from hpvfxg.screens import DONORS, donor_label

    return {donor_label(d): DONOR_COLORS[d] for d in sorted(DONORS)}


def save(plot, path: Path, *, formats: tuple[str, ...] = ("png", "pdf")) -> list[Path]:
    """Write ``plot`` to ``path`` in each format, deterministically. Returns the files written.

    Takes a plotnine plot or composition, or a bare matplotlib Figure. ``path`` is given without a
    suffix. PDF metadata carries a creation timestamp by default, which would make every rebuild a
    diff, so it is blanked.
    """
    path.parent.mkdir(parents=True, exist_ok=True)
    figure = plot if isinstance(plot, Figure) else plot.draw()
    written: list[Path] = []
    for fmt in formats:
        out = path.with_suffix(f".{fmt}")
        metadata = {"CreationDate": None} if fmt == "pdf" else None
        figure.savefig(out, format=fmt, metadata=metadata)
        written.append(out)
    plt.close(figure)
    return written
