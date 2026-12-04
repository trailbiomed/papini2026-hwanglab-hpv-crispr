"""DepMap common essentials, read from the pinned 24Q4 file.

The file lists one gene per line as ``SYMBOL (entrez)``, under an ``Essentials`` header. The
Entrez suffix is stripped, so the set holds bare symbols. Two rules use it. The per-aim hit tables
match a screen symbol to these symbols exactly, as the Aim 1 notebook did. The integration node
table resolves both sides to HGNC IDs and matches on the ID, so a gene renamed since either
release still matches there.
"""

from __future__ import annotations

import re
from functools import cache

from hpvfxg.annotate.sources import BY_ID, reference_path
from hpvfxg.io.provenance import read_gz, sha256_bytes

_ENTREZ_SUFFIX = re.compile(r"\s*\(\d+\)\s*$")


@cache
def common_essentials() -> frozenset[str]:
    """The DepMap Public 24Q4 CRISPR-inferred common essentials, as bare symbols.

    Raises rather than returning an empty set when the file is missing or its bytes are not the
    pinned ones. The notebook fell back to an empty set, and an empty set annotates every gene
    as non-essential, which is a plausible answer on an activation screen.
    """
    source = BY_ID["depmap_common_essentials"]
    path = reference_path(source)
    data = read_gz(path)
    if source.sha256 and sha256_bytes(data) != source.sha256:
        raise ValueError(f"{path} does not match the pinned digest for {source.version}")
    lines = data.decode().splitlines()[1:]
    return frozenset(_ENTREZ_SUFFIX.sub("", line).strip() for line in lines if line.strip())


__all__ = ["common_essentials"]
