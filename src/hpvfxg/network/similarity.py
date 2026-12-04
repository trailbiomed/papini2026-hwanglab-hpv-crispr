"""Gene similarity from embeddings of each hit's functional annotation.

Every distinct annotation text the embedded hits use is embedded once, by hand, with a pinned
sentence-transformers model, and the vectors are committed (``scripts/fetch_embeddings.py``). This
module reads them; analysis never loads the model.

Each GO term is embedded on its own rather than as part of one long string per gene: the model
truncates at 384 tokens and was trained on 128, and 63 hits' biological process lists alone run past
that. Protein names are short and embedded whole.
"""

from __future__ import annotations

import io
import re
from collections import Counter
from collections.abc import Callable, Sequence

import numpy as np
import pandas as pd

from hpvfxg.annotate.opentargets import TERM_SEP, target_annotation
from hpvfxg.io.provenance import read_gz
from hpvfxg.network.physical import physical_field
from hpvfxg.screens import DATA_ROOT

MODEL = "sentence-transformers/all-mpnet-base-v2"
#: Hugging Face commit of the model, pinned so a re-embed uses the same weights.
REVISION = "e8c3b32edf5434bc2275fc9bab85f82640a19130"
EMBEDDING_DIR = DATA_ROOT / "derived" / "embeddings" / MODEL.split("/")[-1] / REVISION
TEXTS_PATH = EMBEDDING_DIR / "texts.tsv.gz"
VECTORS_PATH = EMBEDDING_DIR / "vectors.npy.gz"

GO_FIELDS = ("go_mf", "go_bp", "go_cc")
NAME_FIELD = "protein_names"
#: Cellular component terms that name a complex, as a field of their own. Inside cellular
#: component a complex term is averaged in with broad compartments and barely moves the vector.
COMPLEX_FIELD = "go_complex"
#: The top-level term every complex term descends from; it says nothing about which complex.
GENERIC_COMPLEX = frozenset({"protein-containing complex"})
#: The STRING physical network, as a field: see :mod:`hpvfxg.network.physical`.
PHYSICAL_FIELD = "string_physical"
#: The fields genes are compared on. For a mechanistic reading a gene is described by what it is
#: called, the processes it takes part in and the proteins it binds. Molecular function, which
#: groups kinases and other families by biochemical activity, is left out, as are cellular
#: component and complex terms: compartments say where, not what, and the physical network carries
#: complex membership. A dictionary so a further version can be compared without code changes.
VERSIONS: dict[str, tuple[str, ...]] = {
    "bp_string": (NAME_FIELD, "go_bp", PHYSICAL_FIELD),
}
#: Weight of a field in the concatenation; unlisted fields weigh 1. Every field weighs
#: the same: biological process was doubled during review, then set back when the physical network
#: came in to carry pathway relations.
FIELD_WEIGHTS: dict[str, float] = {}
#: Fields a cluster is labelled by, as label column to field.
LABEL_FIELDS = {"top_bp": "go_bp", "top_mf": "go_mf", "top_cc": "go_cc", "top_complex": COMPLEX_FIELD}
_WORD = re.compile(r"[a-z][a-z0-9/-]{2,}")


def embedded_nodes(nodes: pd.DataFrame) -> pd.DataFrame:
    """The node-table rows that are embedded: every gene with an OpenTargets 25.09 record."""
    return nodes.loc[nodes["in_opentargets"].astype(str) == "True"].reset_index(drop=True)


def gene_terms(nodes: pd.DataFrame, field: str) -> list[list[str]]:
    """Each embedded gene's terms in one GO field, split from the node table's joined cell.

    The complex field is derived from cellular component: its terms that name a complex.
    """
    source = "go_cc" if field == COMPLEX_FIELD else field
    lists = [cell.split(TERM_SEP) if cell else [] for cell in embedded_nodes(nodes)[source].fillna("")]
    if field == COMPLEX_FIELD:
        return [[t for t in terms if "complex" in t and t not in GENERIC_COMPLEX] for terms in lists]
    return lists


def annotation_texts(nodes: pd.DataFrame) -> pd.DataFrame:
    """Every distinct text to embed, as ``kind`` (``name`` or ``term``) and ``text``, sorted."""
    embedded = embedded_nodes(nodes)
    names = {str(n) for n in embedded[NAME_FIELD] if n}
    terms = {t for field in GO_FIELDS for genes in gene_terms(nodes, field) for t in genes}
    rows = [("name", n) for n in names] + [("term", t) for t in terms]
    return pd.DataFrame(sorted(rows), columns=["kind", "text"])


def read_texts() -> pd.DataFrame:
    return pd.read_csv(io.BytesIO(read_gz(TEXTS_PATH)), sep="\t", dtype=str, keep_default_na=False)


def read_vectors() -> np.ndarray:
    return np.load(io.BytesIO(read_gz(VECTORS_PATH)))


def field_matrix(
    term_lists: Sequence[Sequence[str]], vector_of: Callable[[str], np.ndarray]
) -> tuple[np.ndarray, np.ndarray]:
    """Each gene's field vector, and whether the gene has the field at all.

    A gene's vector is the mean of its terms' vectors weighted by ``log(N / max(n_t, 2))``, where
    ``n_t`` of the ``N`` genes carry term ``t`` in this field, then scaled to unit length. A term
    every gene carries says nothing about how genes differ, so it weighs nothing; if all of a gene's
    terms are like that, the unweighted mean stands in. A term only one gene carries is weighed as if
    two did: plain inverse frequency gives such terms the most weight of all, yet they link the gene
    to nothing, and they took a third of the weight of genes like NF2 and LATS2, burying the terms
    they share ("hippo signaling"). A gene with no terms gets a zero row and ``False``.
    """
    n = len(term_lists)
    carriers = Counter(t for terms in term_lists for t in set(terms))
    first = next(t for terms in term_lists for t in terms)
    out = np.zeros((n, vector_of(first).shape[0]), dtype=np.float64)
    present = np.array([bool(terms) for terms in term_lists])
    for i, terms in enumerate(term_lists):
        if not terms:
            continue
        stacked = np.stack([vector_of(t) for t in terms]).astype(np.float64)
        weights = np.array([np.log(n / max(carriers[t], 2)) for t in terms])
        mean = weights @ stacked if weights.sum() > 0 else stacked.mean(axis=0)
        out[i] = mean / np.linalg.norm(mean)
    return out, present


def concatenate(
    fields: Sequence[tuple[np.ndarray, np.ndarray]], weights: Sequence[float] | None = None
) -> np.ndarray:
    """Each gene's unit field vectors laid end to end, a missing field as zeros, scaled to unit length.

    The cosine of two such vectors is the sum of their shared fields' cosines over the square root
    of (fields one gene has x fields the other has): with every field present, the plain mean of
    the field cosines. A gene missing a field is less similar to everyone in proportion to the
    evidence it lacks. Averaging over shared fields instead made such genes hubs: a mean over fewer
    fields is noisier, so its top values are more extreme, and genes without a physical profile were
    picked as a nearest neighbour three times as often as the rest. A field's weight scales its
    block by its square root.
    """
    weights = weights or [1.0] * len(fields)
    stacked = np.hstack([vectors * np.sqrt(w) for (vectors, _), w in zip(fields, weights, strict=True)])
    norm = np.linalg.norm(stacked, axis=1, keepdims=True)
    if (norm == 0).any():
        raise ValueError("a gene has no field at all; every embedded gene needs protein names")
    return stacked / norm


def nearest(genes: Sequence[str], similarity: np.ndarray, n: int = 5) -> dict[str, str]:
    """Each gene's ``n`` most similar genes with their similarity, as ``"IKBKB (0.934); ..."``.

    A cluster holds a gene in one group; its neighbours show every relation at once, so a kinase
    in the Hippo pathway lists its kinase and its Hippo neighbours side by side.
    """
    masked = similarity.copy()
    np.fill_diagonal(masked, -np.inf)
    order = np.argsort(-masked, axis=1, kind="stable")[:, :n]
    return {
        genes[i]: "; ".join(f"{genes[j]} ({similarity[i, j]:.3f})" for j in order[i])
        for i in range(len(genes))
    }


def text_lookup(nodes: pd.DataFrame) -> dict[tuple[str, str], np.ndarray]:
    """The committed vector for every ``(kind, text)`` the node table needs.

    Stops, naming them, if any text has no committed vector: embedding here would need the model,
    and dropping the text would quietly change a gene's annotation.
    """
    committed = read_texts()
    vectors = read_vectors()
    index = {(k, t): i for i, (k, t) in enumerate(zip(committed["kind"], committed["text"], strict=True))}
    needed = annotation_texts(nodes)
    missing = [t for k, t in zip(needed["kind"], needed["text"], strict=True) if (k, t) not in index]
    if missing:
        raise SystemExit(
            f"{len(missing)} annotation texts have no committed vector (run `make embeddings`): "
            f"{missing[:5]}"
        )
    return {key: vectors[i] for key, i in index.items()}


def gene_vectors(nodes: pd.DataFrame, version: str) -> tuple[list[str], np.ndarray]:
    """The embedded genes, in node-table order, and their concatenated vectors for ``version``."""
    lookup = text_lookup(nodes)
    embedded = embedded_nodes(nodes)
    fields = []
    genes = embedded["gene"].astype(str).tolist()
    for field in VERSIONS[version]:
        if field == PHYSICAL_FIELD:
            fields.append(physical_field(nodes, genes))
        elif field == NAME_FIELD:
            names = [[str(n)] if n else [] for n in embedded[NAME_FIELD]]
            fields.append(field_matrix(names, lambda t: lookup[("name", t)]))
        else:
            fields.append(field_matrix(gene_terms(nodes, field), lambda t: lookup[("term", t)]))
    weights = [FIELD_WEIGHTS.get(field, 1.0) for field in VERSIONS[version]]
    return genes, concatenate(fields, weights)


def gene_similarity(nodes: pd.DataFrame, version: str) -> tuple[list[str], np.ndarray]:
    """The embedded genes and their cosine similarity for ``version``, from :func:`gene_vectors`."""
    genes, vectors = gene_vectors(nodes, version)
    return genes, np.clip(vectors @ vectors.T, -1.0, 1.0)


def label_terms(nodes: pd.DataFrame) -> dict[str, dict[str, list[str]]]:
    """Per label column, each embedded gene's terms: the GO fields, then protein-name words.

    Name words are lower-cased words of three or more characters starting with a letter, which
    leaves out EC numbers; near-universal words like "protein" fall out of the ranking itself.
    """
    genes = embedded_nodes(nodes)["gene"].astype(str).tolist()
    labels = {
        column: dict(zip(genes, gene_terms(nodes, field), strict=True))
        for column, field in LABEL_FIELDS.items()
    }
    names = embedded_nodes(nodes)[NAME_FIELD].astype(str).str.lower()
    labels["top_name_words"] = {g: sorted(set(_WORD.findall(n))) for g, n in zip(genes, names, strict=True)}
    return labels


def families(nodes: pd.DataFrame) -> dict[str, str]:
    """Each embedded gene's UniProt protein family, from OpenTargets 25.09, or empty."""
    family = target_annotation()["family"]
    embedded = embedded_nodes(nodes)
    return {
        str(g): str(family.get(e, ""))
        for g, e in zip(embedded["gene"], embedded["ensembl_gene_id"], strict=True)
    }


def complex_pairs(nodes: pd.DataFrame) -> list[tuple[str, str]]:
    """Every pair of embedded genes sharing a GO complex term, each pair once, sorted."""
    genes = embedded_nodes(nodes)["gene"].astype(str).tolist()
    carriers: dict[str, list[str]] = {}
    for gene, terms in zip(genes, gene_terms(nodes, COMPLEX_FIELD), strict=True):
        for term in terms:
            carriers.setdefault(term, []).append(gene)
    pairs = {(a, b) for members in carriers.values() for a in members for b in members if a < b}
    return sorted(pairs)


def version_terms(nodes: pd.DataFrame, version: str) -> dict[str, list[str]]:
    """Each embedded gene's GO terms across the version's GO fields, for describing clusters."""
    embedded = embedded_nodes(nodes)
    fields = [f for f in VERSIONS[version] if f != NAME_FIELD]
    per_field = [gene_terms(nodes, f) for f in fields]
    return {
        str(gene): sorted({t for lists in per_field for t in lists[i]})
        for i, gene in enumerate(embedded["gene"])
    }


__all__ = [
    "COMPLEX_FIELD",
    "EMBEDDING_DIR",
    "FIELD_WEIGHTS",
    "GENERIC_COMPLEX",
    "GO_FIELDS",
    "LABEL_FIELDS",
    "MODEL",
    "NAME_FIELD",
    "PHYSICAL_FIELD",
    "REVISION",
    "TEXTS_PATH",
    "VECTORS_PATH",
    "VERSIONS",
    "annotation_texts",
    "complex_pairs",
    "concatenate",
    "embedded_nodes",
    "families",
    "field_matrix",
    "gene_similarity",
    "gene_terms",
    "gene_vectors",
    "label_terms",
    "nearest",
    "read_texts",
    "read_vectors",
    "text_lookup",
    "version_terms",
]
