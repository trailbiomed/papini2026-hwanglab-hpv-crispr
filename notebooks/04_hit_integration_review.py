"""Narrative review of the integration section: the five-screen node table and its annotation.

Thin on purpose. Every number here is read from the committed table that
`scripts/analysis/04_hit_integration.py` produced. Nothing is derived in this file beyond
counting rows of that table.

    uv run marimo edit notebooks/04_hit_integration_review.py
    uv run marimo run notebooks/04_hit_integration_review.py
"""

import marimo

__generated_with = "0.25.2"
app = marimo.App(width="medium", app_title="Integration review")


@app.cell(hide_code=True)
def _():
    import sys
    from pathlib import Path

    REPO = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(REPO / "src"))

    import marimo as mo
    import pandas as pd

    from hpvfxg.paths import Section, table_dir
    from hpvfxg.screens import Aim, by_aim

    nodes = pd.read_csv(table_dir(Section.INTEGRATION) / "hit_nodes.csv", keep_default_na=False)
    aim1_screens = [s.short_title for s in by_aim(Aim.GROWTH)]
    aim2_screens = [s.short_title for s in by_aim(Aim.ANOIKIS)]
    in_release = nodes["in_opentargets"].astype(str) == "True"
    return aim1_screens, aim2_screens, in_release, mo, nodes, pd


@app.cell(hide_code=True)
def _(aim1_screens, aim2_screens, mo, nodes):
    _aim1 = nodes[aim1_screens].isin(["supports", "restricts"]).any(axis=1)
    _aim2 = nodes[aim2_screens].isin(["supports", "restricts"]).any(axis=1)
    _unresolved = sorted(nodes.loc[nodes["hgnc_id"] == "", "gene"])
    mo.md(
        f"""
        # Integration: union of hits

        **{len(nodes)} genes** are a hit in at least one of the five screens: {int(_aim1.sum())} in
        Aim 1 (any time point), {int(_aim2.sum())} in Aim 2, {int((_aim1 & _aim2).sum())} in both.
        {int((nodes["common_essential"].astype(str) == "True").sum())} are DepMap 24Q4 common essentials,
        matched by HGNC ID. Each screen column reads `supports`, `restricts`, `not hit` or
        `not tested`; not tested is never not hit.

        **{len(_unresolved)} genes have no HGNC ID:** {", ".join(_unresolved)}.
        """
    )
    return


@app.cell(hide_code=True)
def _(in_release, mo, nodes, pd):
    _has = {
        "Ensembl gene ID (HGNC)": nodes["ensembl_gene_id"] != "",
        "in OpenTargets 25.09": in_release,
        "protein names": nodes["protein_names"] != "",
        "GO biological process": nodes["go_bp"] != "",
        "GO molecular function": nodes["go_mf"] != "",
        "GO cellular component": nodes["go_cc"] != "",
        "any GO term": (nodes["go_bp"] + nodes["go_mf"] + nodes["go_cc"]) != "",
        "process or function term": (nodes["go_bp"] + nodes["go_mf"]) != "",
    }
    _coverage = pd.DataFrame(
        {"field": list(_has), "genes": [int(v.sum()) for v in _has.values()], "of": len(nodes)}
    )
    mo.vstack(
        [
            mo.md(
                """
                ## Annotation coverage

                Protein names and GO terms come from OpenTargets 25.09, joined on the Ensembl gene
                ID of each gene's HGNC 2026-08-07 record. Cellular component combines the release's
                high- and medium-confidence GO location terms. A gene outside the release has empty
                counts, never zero.
                """
            ),
            mo.ui.table(_coverage, selection=None, label="Genes with each field"),
        ]
    )
    return


@app.cell(hide_code=True)
def _(in_release, mo, nodes):
    _no_hgnc = sorted(nodes.loc[nodes["hgnc_id"] == "", "gene"])
    _absent = nodes.loc[(nodes["hgnc_id"] != "") & ~in_release]
    _coding = sorted(_absent.loc[_absent["locus_group"] == "protein-coding gene", "gene"])
    _other = sorted(_absent.loc[_absent["locus_group"] != "protein-coding gene", "gene"])
    _no_go = sorted(nodes.loc[in_release & ((nodes["go_bp"] + nodes["go_mf"] + nodes["go_cc"]) == ""), "gene"])
    _cc_only = sorted(
        nodes.loc[in_release & (nodes["go_bp"] == "") & (nodes["go_mf"] == "") & (nodes["go_cc"] != ""), "gene"]
    )
    mo.md(
        f"""
        ## Genes in each gap

        - **No HGNC ID ({len(_no_hgnc)}):** {", ".join(_no_hgnc)}.
        - **An HGNC ID but not in the release, protein-coding ({len(_coding)}):** {", ".join(_coding)}.
          These are proteins the release does not carry, not genes without a function.
        - **An HGNC ID but not in the release, other loci ({len(_other)}):** {", ".join(_other)}.
        - **In the release but no GO term in any aspect ({len(_no_go)}):** {", ".join(_no_go)}.
        - **Cellular component only, no process or function ({len(_cc_only)}):** {", ".join(_cc_only)}.
        """
    )
    return


@app.cell(hide_code=True)
def _(mo, nodes, pd):
    _terms = nodes.loc[nodes["go_cc"] != "", "go_cc"].str.split("; ").explode()
    _top = _terms.value_counts().head(30).rename_axis("cellular component term").reset_index(name="genes")
    mo.vstack(
        [
            mo.md(
                f"""
                ## How generic is cellular component?

                The 30 most frequent of {_terms.nunique()} cellular component terms across the
                {int((nodes["go_cc"] != "").sum())} genes that have one. Broad compartments sit at
                the top; complexes such as IkappaB kinase complex are rare and specific. Whether to
                embed all of them, only specific ones, or none is the embedding change's decision.
                """
            ),
            mo.ui.table(pd.DataFrame(_top), selection=None, label="Most frequent cellular component terms"),
        ]
    )
    return


@app.cell(hide_code=True)
def _(mo, nodes):
    mo.ui.table(nodes, selection=None, label="Node table: tables/integration/hit_nodes.csv")
    return


if __name__ == "__main__":
    app.run()
