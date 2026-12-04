"""The node table: every gene that is a hit in any of the five screens, and what each says.

Hits are read from the committed hit tables rather than recomputed, so this view cannot disagree
with the sections that called them. Aim 1's union table is long form, one row per screen, feature
and selection, with hits at any time point; Aim 2's is wide, one row per gene. Neither lists
non-hits, so "not tested" comes from each screen's own gene summary through ``scored_genes``.

Functional annotation joins on HGNC ID, then the HGNC record's Ensembl gene ID, never on symbol. A
gene the OpenTargets release does not carry has empty term counts, not zero, so absent never reads
as annotated with nothing.
"""

from __future__ import annotations

import pandas as pd

from hpvfxg.annotate.depmap import common_essentials
from hpvfxg.annotate.hgnc import hgnc
from hpvfxg.annotate.opentargets import TERM_SEP, target_annotation
from hpvfxg.io.local import scored_genes
from hpvfxg.paths import Section, table_dir
from hpvfxg.screens import SCREENS, Aim
from hpvfxg.stats.hits import POS
from hpvfxg.stats.rra import SELECTIONS

NOT_HIT, NOT_TESTED = "not hit", "not tested"
GO_ASPECTS = ("go_bp", "go_mf", "go_cc")


def _hit_directions() -> dict[str, dict[str, str]]:
    """Screen id to {gene: direction} for every gene hit in that screen, controls excluded."""
    hits: dict[str, dict[str, str]] = {s.screen_id: {} for s in SCREENS}
    tables = table_dir(Section.HITS)
    aim1 = pd.read_csv(tables / "aim1_union_hits.csv")
    aim1 = aim1.loc[~aim1["is_control"].astype(bool)]
    for screen_id, gene, direction in zip(aim1["screen"], aim1["gene"], aim1["direction"], strict=True):
        hits[str(screen_id)][str(gene)] = str(direction)
    aim2 = pd.read_csv(tables / "aim2_union_hits.csv")
    for screen in SCREENS:
        if screen.aim is not Aim.ANOIKIS:
            continue
        for sel in SELECTIONS:
            called = aim2.loc[aim2[f"{screen.screen_id}_{sel}_hit"].fillna(False).astype(bool), "gene"]
            direction = screen.direction_of(enriched=sel == POS).value
            for gene in called:
                hits[screen.screen_id][str(gene)] = direction
    return hits


def hit_nodes() -> pd.DataFrame:
    """One row per union gene: identity, common essential, the five screen results, annotation."""
    hits = _hit_directions()
    genes = sorted(set().union(*(set(h) for h in hits.values())))
    resolver = hgnc()
    essential_ids = {r.hgnc_id for r in map(resolver.resolve, common_essentials()) if r is not None}
    scored = {s.screen_id: scored_genes(s) for s in SCREENS}
    annotation = target_annotation()

    rows = []
    for gene in genes:
        resolved = resolver.resolve(gene)
        hgnc_id = resolved.hgnc_id if resolved else ""
        ensembl = resolver.ensembl(hgnc_id) if hgnc_id else ""
        found = ensembl in annotation.index
        record = annotation.loc[ensembl] if found else None
        row: dict[str, object] = {
            "gene": gene,
            "hgnc_id": hgnc_id,
            "hgnc_symbol": resolved.symbol if resolved else "",
            "hgnc_match": resolved.match if resolved else "",
            "locus_group": resolver.locus_group(hgnc_id) if hgnc_id else "",
            "ensembl_gene_id": ensembl,
            "uniprot_id": record["uniprot_id"] if record is not None else "",
            "common_essential": hgnc_id in essential_ids,
        }
        for screen in SCREENS:
            if gene in hits[screen.screen_id]:
                row[screen.short_title] = hits[screen.screen_id][gene]
            else:
                row[screen.short_title] = NOT_HIT if gene in scored[screen.screen_id] else NOT_TESTED
        row["screens_hit"] = sum(gene in hits[s.screen_id] for s in SCREENS)
        row["in_opentargets"] = found
        row["protein_names"] = record["protein_names"] if record is not None else ""
        for aspect in GO_ASPECTS:
            names = record[aspect] if record is not None else []
            row[aspect] = TERM_SEP.join(names)
            row[f"n_{aspect}"] = len(names) if found else None
        rows.append(row)
    table = pd.DataFrame(rows)
    for aspect in GO_ASPECTS:
        table[f"n_{aspect}"] = table[f"n_{aspect}"].astype("Int64")
    return table.sort_values(["screens_hit", "gene"], ascending=[False, True]).reset_index(drop=True)


__all__ = ["GO_ASPECTS", "NOT_HIT", "NOT_TESTED", "hit_nodes"]
