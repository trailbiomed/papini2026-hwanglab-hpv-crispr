# paper-hpv-fxg-crispr

Analysis code and data for the preprint **Paired genome-wide CRISPRi and CRISPRa screens in primary
human keratinocytes expressing HPV16 E6/E7 identify host dependencies and restraints on growth and
anoikis resistance**.

Five genome-wide CRISPR screens in primary human foreskin keratinocytes from two donors (HFK5139,
HFK5137), immortalized with HPV16 E6/E7 and carrying dCas9-KRAB for interference or dCas9-VP64 for
activation.

| Screen | Aim | Modality | Library | Engine | Contrast |
|---|---|---|---|---|---|
| CP-5_2 | 1, growth | CRISPRi | Dolcetto Set A | MAGeCK MLE | D24 baseline, betas to D60 |
| CP-7_2 | 1, growth | CRISPRa | Calabrese Set A | MAGeCK MLE | D24 baseline, betas to D60 |
| CP-12_1 | 2, anoikis | CRISPRi | Dolcetto Set A | MAGeCK RRA | fresh D43 vs D26 |
| CP-13_1 | 2, anoikis | CRISPRi | Dolcetto Set A | MAGeCK RRA | frozen D84/88 vs D70/74 |
| CP-14_1 | 2, anoikis | CRISPRa | Calabrese Set A | MAGeCK RRA | frozen D84 vs D70 |

Aim 1 selects on continuous passage for growth. Aim 2 selects on suspension culture for
anchorage-independent growth. CRISPRi depletion and CRISPRa enrichment both mean the gene supports
the phenotype.

## Run

```
make bootstrap     # uv sync
make ci            # ruff, pyright, pytest
make figures       # rebuild every figure and table from committed data
make notebooks     # export the review notebooks to HTML
```

To read a section interactively instead:

```
uv run marimo edit notebooks/01_screen_qc_review.py
```

Nothing above needs network access or credentials. The screen results and reference annotations
are committed under `data/`, gzipped, about 100 MB in total.

## Data: what a reader can re-fetch

Every committed file has a record in `data/PROVENANCE.json` with the SHA-256 of its bytes.

```
make test          # offline: re-hash every committed file against its record
make data-check    # re-download the pinned public references; fail if their bytes moved
```

`make test` is the check on the screen data. The screens were mirrored from the authors' private
producer store, which a reader cannot reach, so their records name a `producer:` location rather
than a public URL. Re-mirroring them is for the authors only and needs that store's name in
`PRODUCER_BUCKET` and AWS credentials:

```
PRODUCER_BUCKET=<bucket> make data-screens
```

The references (HGNC, DepMap, OpenTargets) re-download from their publishers with no credentials,
and each download is checked against its pinned SHA-256 before anything is written.

## Layout

```
src/hpvfxg/     importable analysis: screens, io, qc, annotate, figures (plotnine + Altair)
scripts/        fetch_*.py (network) and analysis/NN_*.py (one per manuscript section)
data/           committed screens, pinned references, PROVENANCE.json
figures/output/ generated, never hand-edited; one directory per results section
tables/         generated, never hand-edited; the same sections
captions/       generated draft figure captions and table legends
methods/        generated draft computational methods
assets/fonts/   the figure font, vendored so a rebuild looks the same on any machine
tests/          the gates, including checks over the committed data itself
notebooks/      thin marimo review notebooks; they read committed outputs, they do not compute
```

`src/hpvfxg/screens.py` is the single source of truth for which screens exist and where their files
are. `data/PROVENANCE.json` records where every committed byte came from and whether it verifies
against a digest the publisher offered.

## Figures

Every figure is written twice, as PNG at 400 dpi for reading and as PDF for editing. The PDFs are
vector throughout with no rasterized panels, and text is embedded as TrueType rather than
matplotlib's default Type 3, so captions and labels open in Illustrator as editable text rather
than as outlines. To retype a label with characters the figure does not already use, install
Liberation Sans from `assets/fonts/`.

## Reproducibility

Every input is pinned. Each reference is pinned by SHA-256 and checked on fetch; a reference that
changed under its pin stops the fetch rather than silently re-resolving genes. Fetches are
deterministic, so `make data-check` distinguishes a changed source from a changed clock.

## Analysis decisions

Four choices shape the results and cannot be read off the code:

- **Aim 2 scores the total-count normalization only.** Each Aim 2 screen was run under three MAGeCK
  RRA normalizations. All three are committed, as the evidence for the choice, but only the
  total-count (`mageck_total`) results are scored.
- **The MLE donor term is not a result.** The Aim 1 MLE design carries a `patient` coefficient that
  absorbs donor structure. It is a batch term, not a comparison, and is not reported.
- **Donors are compared through screen QC**, the counts PCA and the per-sample QC metrics, not
  through a formal concordance analysis.
- **Direction is biology, not sign.** CRISPRi depletion and CRISPRa enrichment both mean the gene
  supports the phenotype; CRISPRi enrichment and CRISPRa depletion mean it restricts it.

## How this repository was built

The code was written by Claude Code (Claude Opus 5.5), an AI coding assistant, working from
specifications the authors wrote and reviewed, between 2026-10-29 and this release. Some analysis
logic was ported from the authors' earlier analysis notebooks; each ported module says so. The
captions in `captions/` and the methods in `methods/` are generated drafts, kept to check the text
against the outputs; they are not the wording of the preprint. Every committed figure, table and
document is rebuilt and compared by CI on each change, except the UMAP layout and its figures, which
are rebuilt but not compared: UMAP's optimisation is compiled for the host CPU, so another CPU
draws a different layout. The layout is for display only.

## Licence and data terms

- Code: MIT, in `LICENSE`.
- Data, tables, figures and generated text: CC BY 4.0, with the share-alike exceptions listed in
  `DATA_LICENSE.md`.
- Third-party reference data under `data/reference/`: its publishers' terms and the citations they
  ask for, in `THIRD_PARTY_NOTICES.md`.
