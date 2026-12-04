"""The five screens behind the paper, declared once.

Every screen id, local path, modality and comparison label lives here. The authors' earlier
analysis notebooks hardcoded these dicts inside notebook cells, which is why their two Aim 2
notebooks are 916 and 919 lines of near-duplicate; a registry is what stops a third one appearing.

Two conventions this module fixes for the whole repo:

Direction is biology, not sign. ``Direction.SUPPORTS`` means CRISPRi depletion or CRISPRa
enrichment; ``Direction.RESTRICTS`` is the other pair. The earlier notebooks mix ``pos``/``neg`` with
``positive``/``negative`` across modules and leave the reader to map sign to meaning per screen.
:meth:`Screen.direction_of` does that mapping once, from the screen's own modality.

Donor is a field, not a suffix. Upstream encodes it only as a ``-1``/``-2`` tail on a sample label
and, for MLE, as the ``patient`` design-matrix column. Donor comparison for this paper rests on the
QC views, so :func:`donor_of_sample` is the single place that parsing happens.
"""

from __future__ import annotations

import os
import re
from dataclasses import dataclass
from enum import StrEnum
from pathlib import Path

#: Names the private store the screens were mirrored from. Read at fetch time and never committed:
#: a reader rebuilds from ``data/``, and the store's name tells them nothing they can use.
PRODUCER_BUCKET_ENV = "PRODUCER_BUCKET"

UNCONFIGURED_PRODUCER = (
    "The screens' producer store is private; the committed bytes are pinned by SHA-256 in "
    "data/PROVENANCE.json, which `make test` checks offline."
)


def producer_bucket() -> str:
    """The producer bucket, from the environment. Exits with one plain line when it is unset."""
    bucket = os.environ.get(PRODUCER_BUCKET_ENV)
    if not bucket:
        raise SystemExit(UNCONFIGURED_PRODUCER)
    return bucket


# Repo root, resolved from this file: src/hpvfxg/screens.py -> repo root.
REPO_ROOT = Path(__file__).resolve().parents[2]
DATA_ROOT = REPO_ROOT / "data"
SCREENS_ROOT = DATA_ROOT / "screens"


class Aim(StrEnum):
    GROWTH = "aim1"
    ANOIKIS = "aim2"


#: The phenotype each aim selects for, worded as a figure or a table names it.
PHENOTYPE: dict[Aim, str] = {Aim.GROWTH: "proliferation", Aim.ANOIKIS: "anoikis-resistance"}

#: The cell model every screen ran in. One string, so no two views can word it differently.
CELL_MODEL = "HPV16 E6/E7 HFK"


class Modality(StrEnum):
    CRISPRI = "CRISPRi"
    CRISPRA = "CRISPRa"


class Engine(StrEnum):
    MLE = "mle"
    RRA = "rra"


class Direction(StrEnum):
    """What a hit means for the phenotype, independent of the sign that produced it."""

    SUPPORTS = "supports"
    RESTRICTS = "restricts"


class Norm(StrEnum):
    """MAGeCK RRA normalization. The paper scores TOTAL; the others are committed as evidence."""

    MEDIAN = "mageck"
    CONTROL = "mageck_ctl"
    TOTAL = "mageck_total"


#: The normalization the manuscript reports for every Aim 2 screen.
SCORED_NORM = Norm.TOTAL

#: MLE design-matrix coefficient that absorbs donor structure. Never a result.
MLE_COVARIATE = "patient"

DONORS: dict[str, str] = {"1": "HFK5139", "2": "HFK5137"}

#: Guides each library designs, as published for Dolcetto and Calabrese Set A. Coverage is measured
#: against this rather than against the rows present, so a counts matrix missing guides understates
#: coverage instead of hiding the gap.
LIBRARY_GUIDES: dict[str, int] = {"CP0055": 57050, "CP0052": 56762}


@dataclass(frozen=True)
class Screen:
    screen_id: str
    aim: Aim
    modality: Modality
    engine: Engine
    library_id: str
    library_name: str
    #: What tells this screen apart from another of the same modality and aim, as the title's
    #: second clause. Empty where modality and aim already name the screen on their own.
    title_clause: str = ""
    #: Aim 2 only: whether selection started from freshly transduced cells or from Aim 1 D60 cells
    #: thawed for it. The one word a column header has room for, where ``title_clause`` is a phrase.
    cell_source: str = ""
    #: MLE only: coefficients to read, in time order. Excludes the covariate and the baseline.
    betas: tuple[str, ...] = ()
    #: MLE only: the timepoint the betas are measured against.
    baseline: str | None = None
    #: RRA only: comparison number in the output filenames.
    comparison_id: int | None = None
    #: RRA only: human-readable contrast, test arm over control arm.
    comparison_label: str | None = None
    #: Declared samples held out of the QC views only. Hit calling is unaffected: it reads gene
    #: summaries, not counts. Empty for every screen that needs no exception.
    qc_excluded: tuple[str, ...] = ()
    #: Why, in one sentence. Required whenever qc_excluded is non-empty, and rendered on the
    #: figure so a reader is never left to infer a missing sample.
    qc_exclusion_reason: str = ""
    notes: str = ""

    @property
    def title(self) -> str:
        """How every figure, table and caption names this screen.

        Derived from modality, aim and the distinguishing clause rather than typed per screen, so
        two views of one screen cannot name it differently. The screen id is not in it: it is a
        sample-sheet identifier, and it is carried by the file name.
        """
        title = f"{self.modality.value} {PHENOTYPE[self.aim]} {CELL_MODEL}"
        return f"{title}, {self.title_clause}" if self.title_clause else title

    @property
    def short_title(self) -> str:
        """The title as a column header: modality, phenotype and cell source, no cell model."""
        short = f"{self.modality.value} {PHENOTYPE[self.aim]}"
        return f"{short} {self.cell_source}" if self.cell_source else short

    def __post_init__(self) -> None:
        if self.qc_excluded and not self.qc_exclusion_reason:
            raise ValueError(
                f"{self.screen_id}: qc_excluded is set without a reason. A sample dropped from a "
                "figure without a stated reason is indistinguishable from one lost by accident."
            )

    @property
    def library_guides(self) -> int:
        return LIBRARY_GUIDES[self.library_id]

    @property
    def local_prefix(self) -> Path:
        return SCREENS_ROOT / self.screen_id

    def counts_path(self) -> Path:
        """The full guide-by-sample count matrix, every sequenced column. Committed gzipped.

        This is the QC view. It carries the plasmid (pDNA) columns and the unassigned-barcode
        columns, which is what library-coverage and representation questions need.
        """
        return self.local_prefix / "outputs" / "mageck_counts.txt.gz"

    def model_counts_path(self) -> Path:
        """The counts actually fed to the engine.

        MLE screens have a second, narrower file holding exactly the design-matrix samples: no
        pDNA, no unassigned barcodes. The model fits timepoints against the D24 baseline, so the
        plasmid pool is deliberately not an input. RRA screens have one file for both roles.
        """
        if self.engine is Engine.MLE:
            return self.local_prefix / "outputs" / "mageck-mle_counts.txt.gz"
        return self.counts_path()

    def metadata_path(self) -> Path:
        return self.local_prefix / "outputs" / "metadata.json"

    def gene_summary_path(self, norm: Norm = SCORED_NORM) -> Path:
        """Gene-level results. ``norm`` is ignored for MLE screens, which have only one output."""
        if self.engine is Engine.MLE:
            return self.local_prefix / "outputs" / "mageck_mle" / f"{self.screen_id}.gene_summary.txt.gz"
        return (
            self.local_prefix
            / "outputs"
            / norm.value
            / f"{self.screen_id}_cmp_{self.comparison_id}.gene_summary.txt.gz"
        )

    def direction_of(self, enriched: bool) -> Direction:
        """Map an enrichment or depletion call onto its biological meaning.

        A gene whose silencing depletes the population was needed for the phenotype; a gene whose
        activation enriches it drives the phenotype. Both support it. The other two cases restrict.
        """
        if self.modality is Modality.CRISPRI:
            return Direction.RESTRICTS if enriched else Direction.SUPPORTS
        return Direction.SUPPORTS if enriched else Direction.RESTRICTS

    def phenotype(self) -> str:
        return "HPV immortalization" if self.aim is Aim.GROWTH else "HPV anoikis resistance"


SCREENS: tuple[Screen, ...] = (
    Screen(
        screen_id="CP-5_2",
        aim=Aim.GROWTH,
        modality=Modality.CRISPRI,
        engine=Engine.MLE,
        library_id="CP0055",
        library_name="Dolcetto Set A",
        betas=("D27", "D30", "D36", "D39", "D42", "D48", "D54", "D60"),
        baseline="D24",
        notes=(
            "No D33 timepoint, unlike CP-7_2. pDNA-1 and pDNA-2 are sequenced and present in the "
            "full counts file, but excluded from the model input: the design matrix has no "
            "plasmid row."
        ),
    ),
    Screen(
        screen_id="CP-7_2",
        aim=Aim.GROWTH,
        modality=Modality.CRISPRA,
        engine=Engine.MLE,
        library_id="CP0052",
        library_name="Calabrese Set A",
        betas=("D27", "D30", "D33", "D36", "D39", "D42", "D48", "D54", "D60"),
        baseline="D24",
        notes=(
            "pDNA-1 and pDNA-2 are sequenced and present in the full counts file, but excluded "
            "from the model input: the design matrix has no plasmid row."
        ),
    ),
    Screen(
        screen_id="CP-12_1",
        aim=Aim.ANOIKIS,
        modality=Modality.CRISPRI,
        engine=Engine.RRA,
        library_id="CP0055",
        library_name="Dolcetto Set A",
        title_clause="freshly transduced cells",
        cell_source="fresh",
        comparison_id=1,
        comparison_label="fresh D43 vs D26",
        notes="Shares one counts file with CP-13_1.",
    ),
    Screen(
        screen_id="CP-13_1",
        aim=Aim.ANOIKIS,
        modality=Modality.CRISPRI,
        engine=Engine.RRA,
        library_id="CP0055",
        library_name="Dolcetto Set A",
        title_clause="from Aim 1 D60 frozen cells",
        cell_source="frozen",
        comparison_id=1,
        comparison_label="frozen D84/88 vs D70/74",
        notes=(
            "Donors harvested on different days (Donor 1 D70/D84, Donor 2 D74/D88), paired by "
            "position. Shares one counts file with CP-12_1."
        ),
    ),
    Screen(
        screen_id="CP-14_1",
        aim=Aim.ANOIKIS,
        modality=Modality.CRISPRA,
        engine=Engine.RRA,
        library_id="CP0052",
        library_name="Calabrese Set A",
        title_clause="from Aim 1 D60 frozen cells",
        cell_source="frozen",
        comparison_id=1,
        comparison_label="frozen D84 vs D70",
        qc_excluded=("pDNA",),
        qc_exclusion_reason=(
            "pDNA is held out of the QC views so the three Aim 2 screens are read on the same "
            "footing: CP-12_1 and CP-13_1 declare no plasmid pool, and a library reference "
            "present on one arm and absent from the other two would make their guide "
            "distributions look different for a reason that is not biological."
        ),
    ),
)

BY_ID: dict[str, Screen] = {s.screen_id: s for s in SCREENS}


def get(screen_id: str) -> Screen:
    try:
        return BY_ID[screen_id]
    except KeyError:
        known = ", ".join(BY_ID)
        raise KeyError(f"unknown screen {screen_id!r}; known screens are {known}") from None


def by_engine(engine: Engine) -> tuple[Screen, ...]:
    return tuple(s for s in SCREENS if s.engine is engine)


def by_aim(aim: Aim) -> tuple[Screen, ...]:
    return tuple(s for s in SCREENS if s.aim is aim)


def donor_of_sample(sample_label: str) -> str | None:
    """Donor number for a counts column, or None when the column is not donor-specific.

    Upstream carries donor three different ways and this is the only place that knows all three:

    - a ``-1``/``-2`` suffix, as on CP-5_2's ``D24-1`` and CP-12_1's ``fresh_D26-2``;
    - a leading cell-line id, as on CP-14_1's ``5139_D84``, written bare rather than as
      ``HFK5139``, which is why the bare digits are matched and not just the full identifier;
    - nothing at all, as on CP-14_1's single pooled ``pDNA`` column.

    Returns None rather than guessing. A wrong donor silently splits or merges the groups every
    QC view is read by, and this paper compares donors through those views.
    """
    label = sample_label.strip()
    for number, cell_line in DONORS.items():
        if label.endswith(f"-{number}"):
            return number
        bare = cell_line.removeprefix("HFK")
        if label.startswith((f"{cell_line}_", f"{cell_line}-", f"{bare}_", f"{bare}-")):
            return number
    return None


#: A ``D<day>`` token, allowed to follow a separator or start the label but not another letter or
#: digit. The lookbehind is what stops ``pDNA`` being read as day "NA" and keeps ``Aim1_D70``
#: matching, where a plain word boundary would not: underscore is a word character, so there is no
#: boundary between ``_`` and ``D``.
_DAY = re.compile(r"(?<![A-Za-z0-9])D(\d+)")


def day_of_sample(sample_label: str) -> str | None:
    """The harvest day a counts column was taken at, as digits, or None if it carries none."""
    match = _DAY.search(sample_label)
    return match.group(1) if match else None


def sample_role(sample_label: str) -> str:
    """What a counts column is: a selection timepoint, the pDNA library, or unassigned reads."""
    lowered = sample_label.lower()
    if "pdna" in lowered:
        return "pDNA library"
    if "unlabeled" in lowered or "unassigned" in lowered:
        return "unassigned"
    return "timepoint"


def chronological_key(sample_label: str) -> tuple[int, int, str]:
    """Sort key putting samples in time order: day-less samples first, then by day, then donor.

    Day-less samples are the plasmid pools, the reference a timecourse starts from. Declaration
    order cannot stand in for this: CP-14_1's metadata lists D84 before D70.
    """
    day = day_of_sample(sample_label)
    return (1 if day else 0, int(day) if day else 0, donor_of_sample(sample_label) or "")


def standard_label(sample_label: str) -> str:
    """One naming scheme for a sample across all five screens.

    The screens do not agree on how to write a sample. The same Donor 1 day-70 harvest is
    ``Aim1_D70-1`` on CP-13_1, a day-26 harvest is ``fresh_D26-1`` on CP-12_1, and CP-14_1 drops
    the suffix entirely and leads with the cell line as ``5139_D84``. Tick labels, legends and
    cross-screen tables are unreadable while that holds, so everything renders as
    ``D<day>_<donor>``, with the plasmid pool as ``pDNA`` plus its donor where it has one.

    The harvest day is the real one for that sample, never a paired set: on CP-13_1 the donors
    were taken on different days, so its early timepoint is ``D70_1`` and ``D74_2``. Which days
    pair is a property of the contrast, not of a sample, and belongs in the contrast.

    Donor numbering follows the metadata throughout: Donor 1 is HFK5139, Donor 2 is HFK5137.

    The source label is never discarded; it stays beside this one wherever a sample is tabulated.
    """
    label = sample_label.strip()
    donor = donor_of_sample(label)
    suffix = f"_{donor}" if donor else ""
    role = sample_role(label)

    if role == "pDNA library":
        return f"pDNA{suffix}"
    if role == "unassigned":
        return f"unassigned{suffix}"
    day = day_of_sample(label)
    if day:
        return f"D{day}{suffix}"
    return label


def normalize_donor(donor: object) -> str | None:
    """Coerce a donor value to its canonical string key, or None.

    The donor column survives a round trip through CSV as a float, so a frame read back from
    ``tables/`` carries ``1.0`` where the in-memory frame carried ``"1"``. Both have to resolve,
    or a figure built from the committed table silently loses its donor grouping.
    """
    if donor is None:
        return None
    text = str(donor).strip()
    if text in {"", "nan", "None", "<NA>"}:
        return None
    text = text.removesuffix(".0")
    return text if text in DONORS else None


def donor_label(donor: object) -> str:
    """Render a donor for a figure legend or a table cell."""
    key = normalize_donor(donor)
    if key is None:
        return "pooled"
    return f"Donor {key} ({DONORS[key]})"
