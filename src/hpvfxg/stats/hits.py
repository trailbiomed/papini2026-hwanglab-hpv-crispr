"""What a hit is, in words both aims share.

The threshold, the selection labels and the control test are the same for the MLE time courses
and the RRA comparisons. They live here rather than in either engine's module, so Aim 2 does not
import Aim 1 to call a hit.
"""

from __future__ import annotations

import pandas as pd

FDR_THRESHOLD = 0.05

#: Selection by sign: enrichment and depletion. A beta of exactly 0 is neither.
POS, NEG = "pos", "neg"


def is_control(gene: str) -> bool:
    """Whether a feature is a control or unassigned one rather than a gene.

    Every control family in both libraries carries an underscore (``NO_SITE_*``,
    ``ONE_INTERGENIC_SITE_*``, ``POTENTIALLY_ACTIVE_*``, ``INACTIVE_*``, ``MULTIPLE_*``, and
    ``XLOC_*`` on Calabrese), and no HGNC symbol does.
    """
    return "_" in gene


def scored_genes(crispri: pd.DataFrame, crispra: pd.DataFrame) -> pd.DataFrame:
    """Genes scored by CRISPRi only, by CRISPRa only and by both, controls excluded."""
    genes = []
    for frame in (crispri, crispra):
        genes.append({str(g) for g, c in zip(frame["gene"], frame["is_control"], strict=True) if not c})
    i_genes, a_genes = genes
    return pd.DataFrame(
        [
            {"scored_by": "CRISPRi only", "genes": len(i_genes - a_genes)},
            {"scored_by": "CRISPRa only", "genes": len(a_genes - i_genes)},
            {"scored_by": "both", "genes": len(i_genes & a_genes)},
        ]
    )


__all__ = ["FDR_THRESHOLD", "NEG", "POS", "is_control", "scored_genes"]
