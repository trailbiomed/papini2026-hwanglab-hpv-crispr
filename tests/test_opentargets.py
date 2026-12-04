"""OpenTargets GO parsing, where a mis-split term list would still look like a list of terms."""

from hpvfxg.annotate.opentargets import target_annotation, terms

CHUK = "ENSG00000213341"


def test_a_term_with_a_comma_stays_whole():
    field = "['DNA-binding transcription factor activity, RNA polymerase II-specific', 'DNA binding']"
    assert terms(field) == [
        "DNA binding",
        "DNA-binding transcription factor activity, RNA polymerase II-specific",
    ]


def test_repeated_terms_appear_once_and_evidence_codes_drop():
    assert terms("['ribosome biogenesis', 'ribosome biogenesis']") == ["ribosome biogenesis"]
    assert terms("[('cytosol', 'IDA'), ('cytosol', 'TAS')]") == ["cytosol"]


def test_a_uniprot_style_string_splits_into_its_terms():
    field = "['extracellular region [GO:0005576]; plasma membrane [GO:0005886]']"
    assert terms(field) == ["extracellular region", "plasma membrane"]


def test_cellular_component_combines_both_confidence_fields():
    """CHUK's nucleoplasm is only high confidence, its CD40 receptor complex only medium."""
    go_cc = target_annotation().loc[CHUK, "go_cc"]
    assert "nucleoplasm" in go_cc
    assert "CD40 receptor complex" in go_cc
    assert "IkappaB kinase complex" in go_cc
