"""Captions and methods, where a typed number, a stale value or an orphan citation would still read
as plausible prose."""

import pytest

from hpvfxg.manuscript.references import REFERENCES
from hpvfxg.manuscript.render import render

ALL_CITED = " ".join(f"$cite_{key}" for key in REFERENCES)


def test_an_unknown_placeholder_stops_the_render():
    with pytest.raises(ValueError, match="no value"):
        render({"k": "8"}, {"methods": f"k $k, resolution $resolution. {ALL_CITED}"})


def test_a_value_no_template_uses_stops_the_render():
    with pytest.raises(ValueError, match="no template uses"):
        render({"k": "8", "stale": "0.3"}, {"methods": f"k $k. {ALL_CITED}"})


def test_citations_and_the_reference_list_agree():
    with pytest.raises(ValueError, match="not in the reference list"):
        render({}, {"methods": f"{ALL_CITED} $cite_nonexistent"})
    first = next(iter(REFERENCES))
    with pytest.raises(ValueError, match="never cited"):
        render({}, {"methods": f"$cite_{first}"})
    text = render({}, {"methods": f"[$cite_{first}] {ALL_CITED}"})["methods"]
    assert text.startswith("[1] 1 ")
    assert text.count("\n1. ") == 1 and f"\n{len(REFERENCES)}. " in text


def _captions() -> dict[str, str]:
    from string import Template

    from hpvfxg.manuscript.render import TEMPLATE_DIR
    from hpvfxg.manuscript.values import values

    templates = {n: (TEMPLATE_DIR / f"{n}.md").read_text() for n in ("figures", "tables")}
    named = {i for text in templates.values() for i in Template(text).get_identifiers()}
    return render({k: v for k, v in values().items() if k in named}, templates)


def test_the_captions_name_exactly_the_committed_figures_and_tables():
    from hpvfxg.manuscript.render import entries, figure_stems, table_paths

    documents = _captions()
    assert sorted(entries(documents["figures"])) == figure_stems()
    assert sorted(entries(documents["tables"])) == table_paths()
    # Spot check: a row count read from the committed file, not typed.
    assert "674 rows" in documents["tables"]


def test_the_methods_state_the_codes_network_setting_and_cluster_count():
    import pandas as pd

    from hpvfxg.manuscript.values import values
    from hpvfxg.network.clusters import SETTING
    from hpvfxg.paths import Section, table_dir

    methods = render(values())["methods"]
    k, resolution = SETTING["bp_string"]
    n_clusters = len(pd.read_csv(table_dir(Section.INTEGRATION) / "embedding_clusters.csv"))
    assert f"{k} " in methods and f"{resolution:.2f}" in methods and f"{n_clusters} " in methods
