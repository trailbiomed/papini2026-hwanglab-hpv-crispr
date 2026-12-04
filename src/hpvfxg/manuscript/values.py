"""Every number, parameter and version the captions and methods state, read from the repo.

Three kinds of source, never text typed into a template: committed tables (counts), constants
imported from the modules that use them (parameters), and committed records (the MAGeCK run log,
``uv.lock``, the reference pins). Each value is formatted here, so the templates hold prose only.
A fact no committed file records is an ``[AUTHOR: ...]`` marker instead, listed in
:data:`AUTHOR_MARKERS` so the review notebook can show every gap.
"""

from __future__ import annotations

import inspect
import re
from functools import cache

import numpy as np
import pandas as pd

from hpvfxg.annotate import biogrid, hpa
from hpvfxg.annotate.sources import BY_ID, HGNC_RRID
from hpvfxg.figures import expected_panels
from hpvfxg.io.provenance import read_gz
from hpvfxg.network import clusters, graph, physical, similarity, umap_figure
from hpvfxg.paths import Section, table_dir
from hpvfxg.screens import DONORS, REPO_ROOT, SCREENS, Engine, donor_label, get
from hpvfxg.stats import expected, mle
from hpvfxg.stats.hits import FDR_THRESHOLD

#: Facts the methods need that no committed file records. Each renders as a visible marker.
AUTHOR_MARKERS = {
    "author_mle_version": "MAGeCK MLE version: no committed file records the MAGeCK release the "
    "MLE runs used",
    "author_mle_permutation": "MAGeCK MLE options and permutation settings: no committed file "
    "records them, so defaults are assumed; confirm",
    "author_read_counting": "read alignment and guide counting upstream of the committed counts "
    "matrices: no committed file records the PoolQ version, its settings or how sequencing "
    "deliveries were combined",
}
#: Python packages the methods name, as locked in ``uv.lock``.
PACKAGES = ("pandas", "numpy", "scipy", "scikit-learn", "igraph", "umap-learn", "plotnine", "matplotlib")
VERSION = "bp_string"


def _n(value: int) -> str:
    return f"{value:,}"


def _rows(section: Section, name: str) -> int:
    return len(pd.read_csv(table_dir(section) / name, keep_default_na=False))


def _marker(text: str) -> str:
    return f"[AUTHOR: {text}]"


@cache
def mageck_rra() -> tuple[str, str]:
    """The MAGeCK release and options every scored RRA run logged, the same across the three."""
    found = set()
    for screen in (s for s in SCREENS if s.engine is Engine.RRA):
        log = screen.gene_summary_path().with_name(f"{screen.screen_id}_cmp_{screen.comparison_id}.log.gz")
        text = read_gz(log).decode()
        version = re.search(r"Welcome to MAGeCK v(\d+(?:\.\d+)+)", text)
        command = re.search(r"Parameters: .*?mageck test (.*)", text)
        if not version or not command:
            raise ValueError(f"{log} does not record the MAGeCK version and command")
        options = " ".join(f"--{o}" for o in ("norm-method total", "paired") if f"--{o}" in command[1])
        found.add((version[1], options))
    if len(found) != 1:
        raise ValueError(f"the RRA runs disagree on MAGeCK version or options: {found}")
    return found.pop()


@cache
def locked_versions() -> dict[str, str]:
    text = (REPO_ROOT / "uv.lock").read_text()
    pairs = re.findall(r'^name = "([^"]+)"\nversion = "([^"]+)"', text, flags=re.MULTILINE)
    return dict(pairs)


def pipeline_commit() -> str:
    """The one pipeline commit all five screens record. Raises naming each screen if they differ.

    A check, not a methods value: the commit is of a private pipeline a reader cannot open, but the
    screens agreeing on it is what says they came from one pipeline version.
    """
    import json

    by_screen = {
        s.screen_id: json.loads((s.local_prefix / "outputs" / "git_commit.json").read_text())["commit_hash"]
        for s in SCREENS
    }
    if len(set(by_screen.values())) != 1:
        listed = ", ".join(f"{sid} {commit[:7]}" for sid, commit in by_screen.items())
        raise ValueError(f"screens record different pipeline commits: {listed}")
    return next(iter(by_screen.values()))[:7]


def _screen_values() -> dict[str, str]:
    out = {}
    for s in SCREENS:
        key = s.screen_id.replace("-", "_").lower()
        out[f"{key}_title"] = s.short_title
        out[f"{key}_library"] = f"{s.library_name} ({s.library_id})"
        if s.comparison_label:
            out[f"{key}_comparison"] = s.comparison_label
    aim1 = get("CP-5_2")
    out["aim1_baseline"] = aim1.baseline or ""
    out["aim1_first_timepoint"] = aim1.betas[0]
    out["aim1_last_timepoint"] = aim1.betas[-1]
    out["donors"] = " and ".join(donor_label(d) for d in sorted(DONORS))
    cp14 = get("CP-14_1")
    # The recorded reason already names the held-out sample.
    out["cp_14_1_qc_exclusion"] = cp14.qc_exclusion_reason
    from hpvfxg.figures.qc_panels import LOW_COVERAGE_READS

    out["low_coverage_reads"] = str(LOW_COVERAGE_READS)
    return out


def _scored(name: str) -> dict[str, int]:
    """A scored-genes table as ``{"CRISPRi only": n, "CRISPRa only": n, "both": n}``."""
    table = pd.read_csv(table_dir(Section.HITS) / name)
    return {str(k): int(v) for k, v in zip(table["scored_by"], table["genes"], strict=True)}


def _count_values() -> dict[str, str]:
    union1 = pd.read_csv(table_dir(Section.HITS) / "aim1_union_hits.csv")
    control1 = np.asarray(union1["is_control"], dtype=bool)
    genes1 = union1.loc[~control1]
    clusters_table = pd.read_csv(table_dir(Section.INTEGRATION) / "embedding_clusters.csv")
    nodes = pd.read_csv(table_dir(Section.INTEGRATION) / "hit_nodes_network.csv", keep_default_na=False)
    scored1, scored2 = (_scored(f"{aim}_scored_genes.csv") for aim in ("aim1", "aim2"))
    hits2 = pd.read_csv(table_dir(Section.HITS) / "aim2_hits_per_screen.csv")
    profile = clusters_table.loc[clusters_table["version"] == VERSION]
    out = {
        "n_hits": _n(len(nodes)),
        "n_embedded": _n(int(np.sum(np.asarray(nodes["embedded"], dtype=str) == "True"))),
        "n_clusters": _n(len(profile)),
        "n_ce_clusters": _n(int(np.sum(np.asarray(profile["ce_cluster"], dtype=bool)))),
        "n_named_clusters": _n(int(np.sum(np.asarray(profile["size"], dtype=int) >= umap_figure.REGION_MIN_SIZE))),
        "aim1_gene_hit_rows": _n(len(genes1)),
        "aim1_control_hit_rows": _n(int(control1.sum())),
        "aim1_scored_both": _n(scored1["both"]),
        "aim1_scored_crispri_only": _n(scored1["CRISPRi only"]),
        "aim1_scored_crispra_only": _n(scored1["CRISPRa only"]),
        "aim2_scored_crispri": _n(scored2["CRISPRi only"] + scored2["both"]),
        "aim2_scored_crispra": _n(scored2["CRISPRa only"] + scored2["both"]),
        "aim2_scored_both": _n(scored2["both"]),
        "n_qc_samples": _n(_rows(Section.QC, "sample_metrics.csv")),
        "aim2_gene_hits": _n(int(np.sum(np.asarray(hits2["gene_hits"], dtype=int)))),
    }
    return out


def _table_rows() -> dict[str, str]:
    """``rows_<section>_<stem>`` for every committed table: what each legend states as its size."""
    out = {}
    for section in Section:
        for path in sorted(table_dir(section).glob("*.csv")):
            out[f"rows_{section.value}_{path.stem}"] = _n(_rows(section, path.name))
    return out


def _parameter_values() -> dict[str, str]:
    k, resolution = clusters.SETTING[VERSION]
    resolutions = clusters.RESOLUTIONS
    return {
        "fdr_threshold": f"{FDR_THRESHOLD:g}",
        "n_screens": str(len(SCREENS)),
        "n_neighbours_listed": str(inspect.signature(similarity.nearest).parameters["n"].default),
        "rank_columns": ", ".join(f"`{c}`" for c in mle.RANK_COLUMNS),
        "pca_seed": str(_pca_seed()),
        "embed_model": similarity.MODEL,
        "embed_revision": similarity.REVISION[:12],
        "embed_fields": _embed_fields(),
        "string_cutoff": str(physical.CUTOFF),
        "rwr_restart": f"{physical.RESTART:g}",
        "rwr_tolerance": f"{physical.TOLERANCE:g}",
        "rwr_max_steps": str(physical.MAX_STEPS),
        "knn_k": str(k),
        "knn_grid": ", ".join(str(x) for x in graph.KS),
        "cpm_resolution": f"{resolution:.2f}",
        "cpm_grid": f"{resolutions[0]:.2f} to {resolutions[-1]:.2f} in steps of {resolutions[1] - resolutions[0]:.2f}",
        "n_resolutions": str(len(resolutions)),
        "leiden_seed": str(clusters.SEED),
        "n_sweep_seeds": str(len(clusters.SWEEP_SEEDS)),
        "min_seed_agreement": f"{clusters.MIN_SEED_AGREEMENT:g}",
        "min_median_size": str(clusters.MIN_MEDIAN_SIZE),
        "ce_share": f"{clusters.CE_SHARE:g}",
        "top_terms": str(clusters.TOP_TERMS),
        "region_min_size": str(umap_figure.REGION_MIN_SIZE),
        "region_core": f"{umap_figure.REGION_CORE:.0%}",
        "region_spread": f"{umap_figure.REGION_SPREAD:g}",
        "umap_neighbors": str(umap_figure.N_NEIGHBORS),
        "umap_min_dist": f"{umap_figure.MIN_DIST:g}",
        "umap_seed": str(umap_figure.UMAP_SEED),
        "high_risk_types": ", ".join(sorted(biogrid.HIGH_RISK, key=int)),
        "hpa_atlases": ", ".join(name.removeprefix("RNA ") for name in hpa.ATLASES),
        "expected_genes": ", ".join(expected.GENES),
        "negative_control_families": " and ".join(f"`{p.rstrip('_')}`" for p in expected.NEGATIVE_CONTROL_PREFIXES),
    }


#: How the methods name each field a network version can be built from.
_FIELD_NAMES = {
    similarity.NAME_FIELD: "protein names",
    "go_bp": "GO biological process",
    "go_mf": "GO molecular function",
    "go_cc": "GO cellular component",
    similarity.COMPLEX_FIELD: "GO complex terms",
    similarity.PHYSICAL_FIELD: "the STRING physical network",
}


def _embed_fields() -> str:
    names = [_FIELD_NAMES[f] for f in similarity.VERSIONS[VERSION]]
    return ", ".join(names[:-1]) + " and " + names[-1] if len(names) > 1 else names[0]


def _pca_seed() -> int:
    from hpvfxg.qc.counts import PCA_RANDOM_STATE

    return PCA_RANDOM_STATE


def _version_values() -> dict[str, str]:
    version, options = mageck_rra()
    locked = locked_versions()
    return {
        "mageck_rra_version": version,
        "mageck_rra_options": options,
        "hgnc_version": BY_ID["hgnc"].version,
        "hgnc_rrid": HGNC_RRID,
        "depmap_version": BY_ID["depmap_common_essentials"].release_dir,
        "opentargets_version": BY_ID["opentargets_tractability"].version,
        "string_version": BY_ID["string_physical_links"].version,
        "biogrid_version": BY_ID["biogrid_hpv"].version,
        "hpa_version": BY_ID["hpa"].version,
        "python_packages": ", ".join(f"{p} {locked[p]}" for p in PACKAGES),
        "python_version": _python_version(),
        "sentence_transformers_version": locked["sentence-transformers"],
    }


def _python_version() -> str:
    # The pinned version, not the running interpreter's, so the text does not move with a reader's
    # patch release.
    return (REPO_ROOT / ".python-version").read_text().strip()


def _caption_values() -> dict[str, str]:
    bands = pd.read_csv(table_dir(Section.ANNOTATION) / "aim2_control_bands.csv")
    return {
        "umap_caption": umap_figure.CAPTION.replace("\n", " "),
        "expected_caption": expected_panels.caption(bands).replace("\n", " "),
    }


def values() -> dict[str, str]:
    """Every placeholder's text."""
    # Not a value, a precondition: the methods say every screen ran one pipeline version, so the
    # build checks it before writing that sentence.
    pipeline_commit()
    out = {
        **_screen_values(),
        **_count_values(),
        **_table_rows(),
        **_parameter_values(),
        **_version_values(),
        **_caption_values(),
    }
    for key, text in AUTHOR_MARKERS.items():
        out[key] = _marker(text)
    return out


__all__ = ["AUTHOR_MARKERS", "PACKAGES", "locked_versions", "mageck_rra", "pipeline_commit", "values"]
