"""Interactive review of the embedding network: choose a resolution, read the clusters.

Thin on purpose. Similarity, graph, Leiden and cluster profiles all come from `hpvfxg.network`;
the UMAP coordinates and the sweep are the committed tables that
`scripts/analysis/05_hit_embedding_network.py` wrote. Moving a control re-runs the clustering
through the same `src` functions the script uses, so what you see here is what the script would
commit at that setting.

    uv run marimo edit notebooks/05_hit_embedding_network_review.py
"""

import marimo

__generated_with = "0.25.2"
app = marimo.App(width="full", app_title="Embedding network review")


@app.cell(hide_code=True)
def _():
    import sys
    from pathlib import Path

    REPO = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(REPO / "src"))

    import altair as alt
    import marimo as mo
    import pandas as pd

    from hpvfxg.network import clusters
    from hpvfxg.network.graph import KS, knn_graph
    from hpvfxg.network.similarity import (
        COMPLEX_FIELD,
        VERSIONS,
        embedded_nodes,
        families,
        gene_similarity,
        gene_terms,
        label_terms,
    )
    from hpvfxg.paths import Section, table_dir
    from hpvfxg.screens import SCREENS

    tables = table_dir(Section.INTEGRATION)
    nodes = pd.read_csv(tables / "hit_nodes.csv", keep_default_na=False)
    layout = pd.read_csv(tables / "embedding_umap.csv")
    sweep = pd.read_csv(tables / "embedding_resolution_sweep.csv")
    essential = dict(zip(nodes["gene"], nodes["common_essential"].astype(str) == "True", strict=True))
    screen_columns = [s.short_title for s in SCREENS]
    similarities = {v: gene_similarity(nodes, v) for v in VERSIONS}
    labels = label_terms(nodes)
    family = families(nodes)
    complex_carriers = {}
    for _gene, _terms in zip(embedded_nodes(nodes)["gene"], gene_terms(nodes, COMPLEX_FIELD), strict=True):
        for _term in _terms:
            complex_carriers.setdefault(_term, []).append(_gene)
    complex_carriers = {t: g for t, g in complex_carriers.items() if len(g) >= 2}
    term_carriers = {}
    for _column in ("top_bp", "top_mf", "top_cc", "top_complex"):
        for _gene, _terms in labels[_column].items():
            for _term in _terms:
                term_carriers.setdefault(_term, set()).add(_gene)
    term_carriers = {t: sorted(g) for t, g in term_carriers.items() if len(g) >= 2}
    network = pd.read_csv(tables / "hit_nodes_network.csv", keep_default_na=False)
    return (
        KS,
        VERSIONS,
        alt,
        clusters,
        complex_carriers,
        essential,
        family,
        knn_graph,
        labels,
        layout,
        mo,
        network,
        nodes,
        pd,
        screen_columns,
        similarities,
        sweep,
        term_carriers,
    )


@app.cell(hide_code=True)
def _(mo):
    mo.md("""
    # Embedding network review

    Each annotated hit is described by its protein names, its GO biological process terms and its
    neighbourhood in STRING's physical network. Every GO term is embedded once and weighted so terms
    on few hits count more; the physical field is a random walk from the gene over STRING 12.5
    physical links at score 400 or above. Each field vector is scaled to unit length and the fields
    are laid end to end, and two genes' similarity is the cosine of those vectors.
    Each gene links to its **k** most similar genes, and Leiden (CPM) splits that graph into
    clusters. A smaller k lets small complexes stand apart; a higher **resolution** demands
    tighter clusters and gives more, smaller ones. A cluster is **common essential** when at least half its genes are
    DepMap 24Q4 common essentials.

    Choose a version, k and resolution, then read the clusters. The settled `(k, resolution)` per
    version goes into `clusters.SETTING`, and the script commits that partition.
    """)
    return


@app.cell(hide_code=True)
def _(mo):
    from hpvfxg.network.umap_figure import CAPTION as _CAPTION
    from hpvfxg.paths import Section as _Section
    from hpvfxg.paths import figure_dir as _figure_dir

    _figures = _figure_dir(_Section.INTEGRATION)
    mo.vstack(
        [
            mo.md("## Committed figures"),
            mo.image(src=str(_figures / "embedding_umap_bp_string.png"), width=900),
            mo.image(src=str(_figures / "embedding_umap_bp_string_without_ce.png"), width=900),
            mo.md("**Caption.** " + _CAPTION.replace("\n", "  \n")),
        ]
    )
    return


@app.cell(hide_code=True)
def _(KS, VERSIONS, mo):
    version = mo.ui.dropdown(options=list(VERSIONS), value=next(iter(VERSIONS)), label="Version")
    k = mo.ui.dropdown(options={str(n): n for n in KS}, value="8", label="Neighbours per gene (k)")
    return k, version


@app.cell(hide_code=True)
def _(clusters, k, mo, sweep, term_carriers, version):
    _settled = clusters.SETTING.get(version.value)
    _default = (
        _settled[1]
        if _settled and _settled[0] == k.value
        else clusters.default_resolution(sweep.loc[(sweep["version"] == version.value) & (sweep["k"] == k.value)])
    )
    resolution = mo.ui.slider(
        start=0.01,
        stop=0.8,
        step=0.01,
        value=_default if _default is not None else 0.15,
        label="CPM resolution",
        show_value=True,
    )
    hide_ce = mo.ui.checkbox(label="Hide common-essential clusters")
    show_edges = mo.ui.checkbox(label="Overlay graph edges")
    term = mo.ui.dropdown(
        options=sorted(term_carriers), searchable=True, label="Highlight a GO term (two or more hits)"
    )
    mo.vstack(
        [mo.hstack([version, resolution, k, hide_ce, show_edges], justify="start", gap=2), term]
    )
    return hide_ce, resolution, show_edges, term


@app.cell(hide_code=True)
def _(clusters, essential, family, k, knn_graph, labels, resolution, similarities, version):
    _genes, _similarity = similarities[version.value]
    graph = knn_graph(_genes, _similarity, k.value)
    cluster_of = clusters.leiden(graph, resolution.value)
    ce_ids = clusters.ce_clusters(cluster_of, essential)
    profile = clusters.profile(cluster_of, essential, labels, family)
    return ce_ids, cluster_of, graph, profile


@app.cell(hide_code=True)
def _(ce_ids, cluster_of, k, mo, profile, resolution, version):
    _sizes = profile["size"]
    _in_ce = sum(cluster_of[g] in ce_ids for g in cluster_of)
    mo.md(
        f"""
        **{version.value}, k = {k.value}, resolution {resolution.value:.2f}:** {len(profile)} clusters over
        {len(cluster_of)} genes; median size {_sizes.median():.0f}, largest {_sizes.max()},
        {int((_sizes == 1).sum())} singletons and {int((_sizes == 2).sum())} pairs.
        {len(ce_ids)} clusters are common essential, holding {_in_ce} genes; removing them leaves
        {len(cluster_of) - _in_ce} genes in {len(profile) - len(ce_ids)} clusters.
        """
    )
    return


@app.cell(hide_code=True)
def _(
    alt,
    ce_ids,
    cluster_of,
    essential,
    graph,
    hide_ce,
    layout,
    nodes,
    pd,
    profile,
    show_edges,
    term,
    term_carriers,
    version,
):
    _top = profile.loc[profile["size"] >= 2].nlargest(10, "size")["cluster"].tolist()
    _points = layout.loc[layout["version"] == version.value, ["gene", "umap_x", "umap_y"]].copy()
    _points["cluster"] = _points["gene"].map(cluster_of)
    _points["colour"] = [str(c) if c in _top else "other" for c in _points["cluster"]]
    _points["ce_cluster"] = _points["cluster"].isin(ce_ids)
    _points["common_essential"] = _points["gene"].map(essential)
    _points = _points.merge(nodes[["gene", "screens_hit"]], on="gene").merge(
        profile[["cluster", "size", "top_complex", "top_bp", "top_name_words"]], on="cluster"
    )
    if hide_ce.value:
        _points = _points.loc[~_points["ce_cluster"]]
    _xy = _points.set_index("gene")[["umap_x", "umap_y"]]
    _scale = alt.Scale(domain=[str(c) for c in _top] + ["other"])
    _dots = (
        alt.Chart(_points)
        .mark_circle(size=40, opacity=0.85)
        .encode(
            x=alt.X("umap_x", axis=None),
            y=alt.Y("umap_y", axis=None),
            color=alt.Color("colour:N", scale=_scale, title="Cluster (10 largest)"),
            tooltip=["gene", "cluster", "size", "common_essential", "ce_cluster", "screens_hit", "top_complex", "top_bp", "top_name_words"],
        )
    )
    _layers = [_dots]
    if show_edges.value:
        _rows = []
        for _e in graph.es:
            _a, _b = graph.vs[_e.source]["name"], graph.vs[_e.target]["name"]
            if _a in _xy.index and _b in _xy.index:
                _rows += [
                    {"edge": _e.index, "umap_x": _xy.at[_a, "umap_x"], "umap_y": _xy.at[_a, "umap_y"]},
                    {"edge": _e.index, "umap_x": _xy.at[_b, "umap_x"], "umap_y": _xy.at[_b, "umap_y"]},
                ]
        _layers.insert(
            0,
            alt.Chart(pd.DataFrame(_rows))
            .mark_line(strokeWidth=0.3, opacity=0.25, color="#8d99ae")
            .encode(x="umap_x", y="umap_y", detail="edge:N"),
        )
    if term.value:
        _lit = _points.loc[_points["gene"].isin(term_carriers[term.value])]
        _layers.append(
            alt.Chart(_lit)
            .mark_point(size=220, filled=False, strokeWidth=2, color="#1a1a1a")
            .encode(x="umap_x", y="umap_y", tooltip=["gene", "cluster", "top_complex", "top_bp"])
        )
        _layers.append(
            alt.Chart(_lit).mark_text(dy=-12, fontSize=11).encode(x="umap_x", y="umap_y", text="gene")
        )
    alt.layer(*_layers).properties(width=820, height=620).interactive()
    return


@app.cell(hide_code=True)
def _(cluster_of, mo, network, term, term_carriers, version):
    if not term.value:
        _out = mo.md("Choose a GO term above to see its carriers: which clusters they fall in and their nearest neighbours.")
    else:
        _genes = term_carriers[term.value]
        _rows = network.loc[network["gene"].isin(_genes), ["gene", f"neighbours_{version.value}"]].copy()
        _rows.insert(1, "cluster", _rows["gene"].map(cluster_of))
        _out = mo.vstack(
            [
                mo.md(
                    f"**{term.value}:** {len(_genes)} hits, in {_rows['cluster'].nunique()} clusters at this "
                    "setting. A gene sits in one cluster; its neighbours show its other relations."
                ),
                mo.ui.table(_rows.sort_values(["cluster", "gene"]), selection=None),
            ]
        )
    _out
    return


@app.cell(hide_code=True)
def _(mo, profile):
    cluster_pick = mo.ui.dropdown(
        options={f"{r.cluster} (n={r.size}{', CE' if r.ce_cluster else ''})": int(r.cluster) for r in profile.itertuples()},
        label="Cluster",
    )
    cluster_pick
    return (cluster_pick,)


@app.cell(hide_code=True)
def _(cluster_of, cluster_pick, mo, nodes, profile, screen_columns):
    if cluster_pick.value is None:
        _out = mo.md("Pick a cluster to see its members.")
    else:
        _row = profile.loc[profile["cluster"] == cluster_pick.value].iloc[0]
        _members = [g for g, c in cluster_of.items() if c == cluster_pick.value]
        _table = nodes.loc[nodes["gene"].isin(_members), ["gene", "common_essential", *screen_columns, "protein_names"]]
        _out = mo.vstack(
            [
                mo.md(
                    f"**Cluster {_row.cluster}:** {_row['size']} genes, {_row.n_common_essential} common "
                    f"essential ({_row.ce_share:.0%}).\n\n"
                    f"- **Complex:** {_row.top_complex or '-'}\n"
                    f"- **Biological process:** {_row.top_bp or '-'}\n"
                    f"- **Molecular function:** {_row.top_mf or '-'}\n"
                    f"- **Cellular component:** {_row.top_cc or '-'}\n"
                    f"- **Protein-name words:** {_row.top_name_words or '-'}\n"
                    f"- **Family:** {_row.family or '-'}"
                ),
                mo.ui.table(_table, selection=None),
            ]
        )
    _out
    return


@app.cell(hide_code=True)
def _(alt, k, mo, resolution, sweep):
    _long = sweep.loc[sweep["k"] == k.value].melt(
        id_vars=["version", "resolution"],
        value_vars=["n_clusters", "median_cluster_size", "n_singletons", "share_in_ce_clusters", "seed_agreement", "complex_pairs_together"],
    )
    _rule = alt.Chart().mark_rule(color="#b4532a").encode(x=alt.datum(resolution.value))
    _lines = (
        alt.Chart()
        .mark_line(point=True)
        .encode(x="resolution:Q", y=alt.Y("value:Q", title=None), color="version:N")
    )
    mo.vstack(
        [
            mo.md(
                f"## Resolution sweep at k = {k.value} (committed table, 10 seeds per resolution)\n\n"
                "`complex_pairs_together` is a consistency check, not evidence: complex terms are an "
                "input, and the share falls as clusters shrink."
            ),
            alt.layer(_lines, _rule, data=_long)
            .properties(width=240, height=160)
            .facet(facet="variable:N", columns=3)
            .resolve_scale(y="independent"),
        ]
    )
    return


@app.cell(hide_code=True)
def _(cluster_of, complex_carriers, mo, pd):
    _rows = []
    for _term, _genes in complex_carriers.items():
        _ids = pd.Series([cluster_of[g] for g in _genes]).value_counts()
        _rows.append(
            {
                "complex": _term,
                "hits": len(_genes),
                "clusters_spanned": len(_ids),
                "largest_share": round(_ids.iloc[0] / len(_genes), 2),
                "members": "; ".join(sorted(_genes)),
            }
        )
    _panel = pd.DataFrame(_rows).sort_values(["hits", "complex"], ascending=[False, True])
    mo.vstack(
        [
            mo.md(
                f"## Known complexes at this setting\n\nEvery GO complex term carried by two or more "
                f"embedded hits ({len(_panel)}): how many clusters its carriers span. A complex term is "
                "an input to the similarity, so an intact complex is consistency, not independent "
                f"evidence. **{int((_panel['clusters_spanned'] == 1).sum())}** are in a single cluster."
            ),
            mo.ui.table(_panel, selection=None),
        ]
    )
    return


@app.cell(hide_code=True)
def _(mo, profile):
    mo.vstack([mo.md("## All clusters at this setting"), mo.ui.table(profile, selection=None)])
    return


if __name__ == "__main__":
    app.run()
