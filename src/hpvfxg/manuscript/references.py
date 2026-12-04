"""The methods' references, as data. Each entry's DOI was resolved and checked when it was added.

The methods template cites by key (``$cite_<key>``); the renderer numbers citations in order of
first use and writes this list in that order. An entry no template cites, or a citation of a key
not listed here, stops the build.
"""

from __future__ import annotations

from typing import NamedTuple


class Reference(NamedTuple):
    authors: str
    year: int
    title: str
    venue: str
    #: A DOI, or a stable URL where the work has none.
    locator: str

    def text(self) -> str:
        link = self.locator if self.locator.startswith("http") else f"https://doi.org/{self.locator}"
        return f"{self.authors} ({self.year}). {self.title}. *{self.venue}*. {link}"


REFERENCES: dict[str, Reference] = {
    "mageck": Reference(
        "Li W, Xu H, Xiao T, et al.", 2014,
        "MAGeCK enables robust identification of essential genes from genome-scale CRISPR/Cas9 knockout screens",
        "Genome Biology 15:554", "10.1186/s13059-014-0554-4",
    ),
    "mageck_mle": Reference(
        "Li W, Köster J, Xu H, et al.", 2015,
        "Quality control, modeling, and visualization of CRISPR screens with MAGeCK-VISPR",
        "Genome Biology 16:281", "10.1186/s13059-015-0843-6",
    ),
    "libraries": Reference(
        "Sanson KR, Hanna RE, Hegde M, et al.", 2018,
        "Optimized libraries for CRISPR-Cas9 genetic screens with multiple modalities",
        "Nature Communications 9:5416", "10.1038/s41467-018-07901-8",
    ),
    "chronos": Reference(
        "Dempster JM, Boyle I, Vazquez F, et al.", 2021,
        "Chronos: a cell population dynamics model of CRISPR experiments that improves inference of gene "
        "fitness effects",
        "Genome Biology 22:343", "10.1186/s13059-021-02540-7",
    ),
    "depmap": Reference(
        "DepMap, Broad", 2024, "DepMap 24Q4 Public", "Figshare+", "10.25452/figshare.plus.27993248.v1",
    ),
    "hgnc": Reference(
        "Seal RL, Braschi B, Gray K, et al.", 2026,
        "Genenames.org: the HGNC and PGNC resources in 2026",
        "Nucleic Acids Research 54:D1098-D1107", "10.1093/nar/gkaf1229",
    ),
    "uniprot": Reference(
        "The UniProt Consortium", 2025,
        "UniProt: the Universal Protein Knowledgebase in 2025",
        "Nucleic Acids Research 53:D609-D617", "10.1093/nar/gkae1010",
    ),
    "chembl": Reference(
        "Zdrazil B, Felix E, Hunter F, et al.", 2024,
        "The ChEMBL Database in 2023: a drug discovery platform spanning multiple bioactivity data types "
        "and time periods",
        "Nucleic Acids Research 52:D1180-D1192", "10.1093/nar/gkad1004",
    ),
    "opentargets": Reference(
        "Buniello A, Suveges D, Cruz-Castillo C, et al.", 2025,
        "Open Targets Platform: facilitating therapeutic hypotheses building in drug discovery",
        "Nucleic Acids Research 53:D1467-D1475", "10.1093/nar/gkae1128",
    ),
    "go": Reference(
        "The Gene Ontology Consortium", 2023,
        "The Gene Ontology knowledgebase in 2023",
        "Genetics 224:iyad031", "10.1093/genetics/iyad031",
    ),
    "string": Reference(
        "Szklarczyk D, Nastou K, Koutrouli M, et al.", 2025,
        "The STRING database in 2025: protein networks with directionality of regulation",
        "Nucleic Acids Research 53:D730-D737", "10.1093/nar/gkae1113",
    ),
    "mashup": Reference(
        "Cho H, Berger B, Peng J", 2016,
        "Compact integration of multi-network topology for functional analysis of genes",
        "Cell Systems 3:540-548.e5", "10.1016/j.cels.2016.10.017",
    ),
    "sbert": Reference(
        "Reimers N, Gurevych I", 2019,
        "Sentence-BERT: sentence embeddings using Siamese BERT-networks",
        "Proceedings of EMNLP-IJCNLP 2019, 3980-3990", "10.18653/v1/D19-1410",
    ),
    "mpnet": Reference(
        "Song K, Tan X, Qin T, Lu J, Liu TY", 2020,
        "MPNet: masked and permuted pre-training for language understanding",
        "Advances in Neural Information Processing Systems 33:16857-16867",
        "https://proceedings.neurips.cc/paper_files/paper/2020/hash/"
        "c3a690be93aa602ee2dc0ccab5b7b67e-Abstract.html",
    ),
    "leiden": Reference(
        "Traag VA, Waltman L, van Eck NJ", 2019,
        "From Louvain to Leiden: guaranteeing well-connected communities",
        "Scientific Reports 9:5233", "10.1038/s41598-019-41695-z",
    ),
    "cpm": Reference(
        "Traag VA, Van Dooren P, Nesterov Y", 2011,
        "Narrow scope for resolution-limit-free community detection",
        "Physical Review E 84:016114", "10.1103/PhysRevE.84.016114",
    ),
    "igraph": Reference(
        "Csárdi G, Nepusz T", 2006,
        "The igraph software package for complex network research",
        "InterJournal Complex Systems 1695", "https://igraph.org",
    ),
    "ari": Reference(
        "Hubert L, Arabie P", 1985, "Comparing partitions", "Journal of Classification 2:193-218",
        "10.1007/BF01908075",
    ),
    "umap": Reference(
        "McInnes L, Healy J, Melville J", 2018,
        "UMAP: uniform manifold approximation and projection for dimension reduction",
        "arXiv 1802.03426", "https://arxiv.org/abs/1802.03426",
    ),
    "biogrid": Reference(
        "Oughtred R, Rust J, Chang C, et al.", 2021,
        "The BioGRID database: a comprehensive biomedical resource of curated protein, genetic, and "
        "chemical interactions",
        "Protein Science 30:187-200", "10.1002/pro.3978",
    ),
    "iarc": Reference(
        "IARC Working Group on the Evaluation of Carcinogenic Risks to Humans", 2012,
        "Biological agents. IARC Monographs on the Evaluation of Carcinogenic Risks to Humans, Volume 100B",
        "International Agency for Research on Cancer", "https://publications.iarc.who.int/119",
    ),
    "tdl": Reference(
        "Oprea TI, Bologa CG, Brunak S, et al.", 2018,
        "Unexplored therapeutic opportunities in the human genome",
        "Nature Reviews Drug Discovery 17:317-332", "10.1038/nrd.2018.14",
    ),
    "hpa_tissue": Reference(
        "Uhlén M, Fagerberg L, Hallström BM, et al.", 2015,
        "Tissue-based map of the human proteome",
        "Science 347:1260419", "10.1126/science.1260419",
    ),
    "hpa_pathology": Reference(
        "Uhlén M, Zhang C, Lee S, et al.", 2017,
        "A pathology atlas of the human cancer transcriptome",
        "Science 357:eaan2507", "10.1126/science.aan2507",
    ),
    "hpa_single_cell": Reference(
        "Karlsson M, Zhang C, Méar L, et al.", 2021,
        "A single-cell type transcriptomics map of human tissues",
        "Science Advances 7:eabh2169", "10.1126/sciadv.abh2169",
    ),
    "scipy": Reference(
        "Virtanen P, Gommers R, Oliphant TE, et al.", 2020,
        "SciPy 1.0: fundamental algorithms for scientific computing in Python",
        "Nature Methods 17:261-272", "10.1038/s41592-019-0686-2",
    ),
    "sklearn": Reference(
        "Pedregosa F, Varoquaux G, Gramfort A, et al.", 2011,
        "Scikit-learn: machine learning in Python",
        "Journal of Machine Learning Research 12:2825-2830", "https://jmlr.org/papers/v12/pedregosa11a.html",
    ),
}

__all__ = ["REFERENCES", "Reference"]
