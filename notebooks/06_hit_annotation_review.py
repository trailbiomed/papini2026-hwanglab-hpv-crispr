"""Review of the prioritization table: what each annotation says across the hits.

Thin on purpose. Every column comes from the committed `tables/annotation/hit_annotations.csv`,
which `scripts/analysis/06_hit_annotation.py` wrote through `hpvfxg.annotate.hits`; nothing here
re-derives a value.

    uv run marimo edit notebooks/06_hit_annotation_review.py
"""

import marimo

__generated_with = "0.25.2"
app = marimo.App(width="full", app_title="Hit annotation review")


@app.cell(hide_code=True)
def _():
    import sys
    from pathlib import Path

    REPO = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(REPO / "src"))

    import marimo as mo
    import pandas as pd

    from hpvfxg.annotate.biogrid import HIGH_RISK
    from hpvfxg.paths import Section, table_dir

    table = pd.read_csv(table_dir(Section.ANNOTATION) / "hit_annotations.csv", keep_default_na=False)
    return HIGH_RISK, mo, pd, table


@app.cell(hide_code=True)
def _(mo, table):
    mo.md(f"""
    # Hit annotation review

    {len(table)} hits, one row each, from the five screens. Every annotation is joined on an
    identifier: BioGRID HPV 5.0.262 through the HGNC Entrez ID, OpenTargets 25.09 and Human Protein
    Atlas 25.1 through the HGNC Ensembl ID. **An empty cell means the gene has no record in that
    source, never "no".**
    """)
    return


@app.cell(hide_code=True)
def _(HIGH_RISK, mo, table):
    _hr = (table["biogrid_hr_e6_types"] != "") | (table["biogrid_hr_e7_types"] != "")
    _counts = {
        "HPV16 E6": int((table["biogrid_hpv16_e6"].astype(str) == "True").sum()),
        "HPV16 E7": int((table["biogrid_hpv16_e7"].astype(str) == "True").sum()),
        "any high-risk E6/E7": int(_hr.sum()),
        "any type E6/E7": int((table["biogrid_e6e7_types"] != "").sum()),
        "no Entrez ID (empty)": int((table["biogrid_hpv16_e6"].astype(str) == "").sum()),
    }
    _planned = {"HPV16 E6": 42, "HPV16 E7": 27, "any high-risk E6/E7": 84, "any type E6/E7": 104}
    _rows = "\n    ".join(f"| {k} | {v} | {_planned.get(k, '')} |" for k, v in _counts.items())
    mo.md(f"""
    ## Known HPV E6/E7 interactors (BioGRID HPV 5.0.262, physical)

    High risk is IARC Group 1 plus 68: {", ".join(sorted(HIGH_RISK, key=int))}.

    | Hits interacting with | This table | Planning |
    |---|---|---|
    {_rows}

    Two caveats travel with these columns:

    - **High-throughput screens dominate the E6/E7 rows.** A flag alone overstates the evidence;
      read it with `biogrid_hr_low_throughput` and `biogrid_hr_n_pubs`.
    - **Study effort is uneven across types.** HPV16 and 18 are curated far more than 35 or 59, so
      an empty high-risk type list means not studied, not shown absent.
    """)
    return


@app.cell(hide_code=True)
def _(table):
    _hr = (table["biogrid_hr_e6_types"] != "") | (table["biogrid_hr_e7_types"] != "")
    table.loc[
        _hr,
        [
            "gene",
            "phenotype",
            "common_essential",
            "biogrid_hr_e6_types",
            "biogrid_hr_e7_types",
            "biogrid_hr_low_throughput",
            "biogrid_hr_n_pubs",
        ],
    ].sort_values("biogrid_hr_n_pubs", ascending=False)
    return


@app.cell(hide_code=True)
def _(mo, pd, table):
    _columns = [
        "phenotype",
        "target_development_level",
        "sm_category",
        "ab_category",
        "protac_category",
        "hpa_tissue_specificity",
        "hpa_cell_type_specificity",
        "hpa_cancer_specificity",
        "hpa_cell_line_specificity",
    ]
    _tables = [
        table[_c].replace("", "(not in source)").value_counts().rename_axis(_c).reset_index(name="hits")
        for _c in _columns
    ]
    _prognostic = pd.concat(
        [
            table[_c].str.replace(r" \(.*\)$", "", regex=True).replace("", "(not in source)").value_counts().rename(_c)
            for _c in ("hpa_prognostic_cesc", "hpa_prognostic_hnsc")
        ],
        axis=1,
    ).fillna(0).astype(int)
    mo.vstack(
        [
            mo.md("## Each annotation across the hits"),
            mo.hstack([mo.ui.table(_t, selection=None, page_size=12) for _t in _tables[:5]], wrap=True),
            mo.hstack([mo.ui.table(_t, selection=None, page_size=12) for _t in _tables[5:]], wrap=True),
            mo.md("TCGA prognostic call (p-value dropped for counting), cervical and head and neck"),
            _prognostic,
        ]
    )
    return


@app.cell(hide_code=True)
def _(mo, table):
    _outside = table["ce_cluster_bp_string"].astype(str) != "True"
    _drugged = table["target_development_level"].isin(["Tclin", "Tchem"])
    mo.vstack(
        [
            mo.md(
                "## Tclin and Tchem hits outside common-essential clusters\n\n"
                "Hits with a drug or a quality chemical tool, outside a cluster dominated by "
                "DepMap 24Q4 common essentials."
            ),
            table.loc[
                _outside & _drugged,
                [
                    "gene",
                    "phenotype",
                    "cluster_top_bp",
                    "target_development_level",
                    "sm_category",
                    "sm_drugs",
                    "biogrid_hr_e6_types",
                    "biogrid_hr_e7_types",
                    "hpa_tissue_specificity",
                ],
            ],
        ]
    )
    return


@app.cell(hide_code=True)
def _(mo):
    gene_input = mo.ui.text(value="CHUK", label="Gene")
    gene_input
    return (gene_input,)


@app.cell(hide_code=True)
def _(gene_input, table):
    table.loc[table["gene"] == gene_input.value.strip().upper()].set_index("gene").T
    return


if __name__ == "__main__":
    app.run()
