"""Pinned reference annotations.

Every source is pinned to an immutable artifact and, where the publisher offers one, a digest.
Pinning is by digest rather than by path because the same filename does not mean the same bytes:
HGNC's rolling ``hgnc_complete_set.txt`` is replaced monthly under one name, BioGRID's
``-LATEST.zip`` moves every release, and copies of the DepMap common-essential list have diverged
across the lab, some carrying 1,526 entries where this one carries 1,523.

Every source names a public download, and the fetch checks its bytes against the pin. Each pin
also carries its publisher's terms, read from the publisher's own page, so the third-party notice
and the data licence's share-alike list are rendered from here rather than written a second time.
"""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path

from hpvfxg.screens import REPO_ROOT

#: HGNC's Research Resource Identifier, which HGNC asks to be cited beside the resource.
HGNC_RRID = "RRID:SCR_002827"

#: Licences that require adaptations to be shared under the same terms.
SHARE_ALIKE_PREFIX = "CC BY-SA"


@dataclass(frozen=True)
class Embedded:
    """A database whose content a pinned file carries under that database's own terms."""

    name: str
    license: str
    terms_url: str
    citation: str
    notice: str = ""


@dataclass(frozen=True)
class Source:
    source_id: str
    version: str
    filename: str
    url: str
    #: SHA-256 of the uncompressed bytes, where the publisher or a prior pin recorded one.
    sha256: str | None = None
    note: str = ""
    #: Fetched only when explicitly named. Large, or belongs to a later manuscript section.
    on_demand: bool = False
    #: Directory name under data/reference/<source_id>/. Defaults to ``version`` when that is
    #: already path-safe; set it where the human-readable version is not.
    release: str | None = None
    #: Name of the filter applied before the bytes are stored, for a reference committed as a
    #: filtered copy of the pinned download rather than as fetched. Each reference module
    #: (``string``, ``biogrid``, ``hpa``) registers its own in ``FILTERS``.
    filter: str | None = None
    #: Committed filename, where it differs from the download's because the content was filtered.
    stored_as: str | None = None
    #: The publisher's licence, its terms page and the citation it asks for. Required: a pin a
    #: reader cannot attribute is one the release cannot redistribute.
    license: str = ""
    terms_url: str = ""
    citation: str = ""
    #: Text the licence requires to travel with copies, verbatim. Empty when none is required.
    notice: str = ""
    #: Other databases whose content this file carries under their own terms.
    embedded: tuple[Embedded, ...] = ()

    def __post_init__(self) -> None:
        for field in ("license", "terms_url", "citation"):
            if not getattr(self, field):
                raise ValueError(f"{self.source_id}: pin has no {field}")

    @property
    def release_dir(self) -> str:
        return self.release or self.version

    @property
    def share_alike(self) -> bool:
        """True when the file carries content whose licence requires share-alike redistribution."""
        licences = [self.license, *(e.license for e in self.embedded)]
        return any(lic.startswith(SHARE_ALIKE_PREFIX) for lic in licences)


SOURCES: tuple[Source, ...] = (
    Source(
        source_id="hgnc",
        version="2026-08-07",
        filename="hgnc_complete_set_2026-08-07.txt",
        url=(
            "https://storage.googleapis.com/public-download-files/hgnc/archive/archive/"
            "monthly/tsv/hgnc_complete_set_2026-08-07.txt"
        ),
        sha256="faaeb6ae1e2a596be658b5f23ee44937c9c5379fa37d1f5ace54b94b16962b1c",
        note=(
            "Dated monthly archive, not the rolling hgnc_complete_set.txt: that URL's bytes change "
            "under one name every month, so a symbol map built from it re-resolves genes silently."
        ),
        license="CC0 1.0",
        terms_url="https://www.genenames.org/about/license/",
        citation=(
            "Seal RL, Braschi B, Gray K, et al. (2026). Genenames.org: the HGNC and PGNC resources in "
            "2026. Nucleic Acids Research 54:D1098-D1107. https://doi.org/10.1093/nar/gkaf1229. "
            f"HGNC ({HGNC_RRID})"
        ),
    ),
    Source(
        source_id="depmap_common_essentials",
        version="Public 24Q4 (2025-06-25)",
        release="24Q4",
        filename="CRISPRInferredCommonEssentials.csv",
        # Figshare+ file 51064916 of the DepMap 24Q4 Public record, DOI
        # 10.25452/figshare.plus.27993248.v1. The ndownloader address redirects to signed storage,
        # so the digest, not the URL, holds the release.
        url="https://ndownloader.figshare.com/files/51064916",
        sha256="0352de5335ae3bf72250dd136d1b0df87a6b72f653df34c2560cce17c0e7d928",
        note=(
            "1,523 genes. The DepMap portal serves this behind a form; the Figshare+ record of the "
            "same release offers a direct download, whose bytes match the pin."
        ),
        license="CC BY 4.0",
        terms_url="https://creativecommons.org/licenses/by/4.0/",
        citation=(
            "DepMap, Broad (2024). DepMap 24Q4 Public. Figshare+. Dataset. "
            "https://doi.org/10.25452/figshare.plus.27993248.v1"
        ),
    ),
    Source(
        source_id="opentargets_tractability",
        version="25.09",
        filename="tractability.tsv",
        url=(
            "https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/25.09/input/target/"
            "tractability/tractability.tsv"
        ),
        sha256="b89a58980d6c85a0d7f3a3dec27fdf968c6a6181cb94251786726ac3f17796e1",
        note=(
            "Open Targets publishes no digest. The pin is the content digest of the copy first "
            "retrieved on 2025-12-10, which the EBI download matched on 2026-12-04."
        ),
        license="CC0 1.0",
        terms_url="https://platform-docs.opentargets.org/licence",
        citation=(
            "Buniello A, Suveges D, Cruz-Castillo C, et al. (2025). Open Targets Platform: "
            "facilitating therapeutic hypotheses building in drug discovery. Nucleic Acids Research "
            "53:D1467-D1475. https://doi.org/10.1093/nar/gkae1128"
        ),
        # The drug columns are ChEMBL's and the protein function text UniProt's; each keeps its own
        # licence inside the CC0 release, and ChEMBL's is share-alike.
        embedded=(
            Embedded(
                name="ChEMBL",
                license="CC BY-SA 3.0",
                terms_url="https://chembl.gitbook.io/chembl-interface-documentation/about",
                citation=(
                    "Zdrazil B, Felix E, Hunter F, et al. (2024). The ChEMBL Database in 2023: a drug "
                    "discovery platform spanning multiple bioactivity data types and time periods. "
                    "Nucleic Acids Research 52:D1180-D1192. https://doi.org/10.1093/nar/gkad1004"
                ),
                notice=(
                    "The ChEMBL data is made available on a Creative Commons Attribution-Share Alike "
                    "3.0 Unported License."
                ),
            ),
            Embedded(
                name="UniProt",
                license="CC BY 4.0",
                terms_url="https://www.uniprot.org/help/license",
                citation=(
                    "The UniProt Consortium (2025). UniProt: the Universal Protein Knowledgebase in "
                    "2025. Nucleic Acids Research 53:D609-D617. https://doi.org/10.1093/nar/gkae1010"
                ),
                notice=(
                    "We have chosen to apply the Creative Commons Attribution 4.0 International "
                    "(CC BY 4.0) License to all copyrightable parts of our databases."
                ),
            ),
        ),
    ),
    Source(
        source_id="string_aliases",
        version="12.5",
        filename="9606.protein.aliases.v12.5.txt.gz",
        url=(
            "https://stringdb-downloads.org/download/protein.aliases.v12.5/"
            "9606.protein.aliases.v12.5.txt.gz"
        ),
        sha256="510631e358af51784446f19eb482d112d29bc1e233d920b03125155ab765d2de",
        note=(
            "20 MB as published. Committed filtered to its Ensembl_HGNC_symbol rows, the map from "
            "STRING protein ids to HGNC symbols. Fetched before the edge file, which uses it."
        ),
        on_demand=True,
        filter="hgnc_aliases",
        stored_as="9606.protein.aliases.v12.5.hgnc.txt",
        license="CC BY 4.0",
        terms_url="https://string-db.org/cgi/access",
        citation=(
            "Szklarczyk D, Nastou K, Koutrouli M, et al. (2025). The STRING database in 2025: protein "
            "networks with directionality of regulation. Nucleic Acids Research 53:D730-D737. "
            "https://doi.org/10.1093/nar/gkae1113"
        ),
    ),
    Source(
        source_id="string_physical_links",
        version="12.5",
        filename="9606.protein.physical.links.v12.5.txt.gz",
        url=(
            "https://stringdb-downloads.org/download/protein.physical.links.v12.5/"
            "9606.protein.physical.links.v12.5.txt.gz"
        ),
        sha256="4ddb9cbcaf52ec6f8c27529540a7d8bc4afdaa6bf36d2d11c3217290ac5a1141",
        note=(
            "7.3 MB as published. Combined score is 0-1000; 400 is medium confidence, 700 high. "
            "The physical-network field of the embedding network reads the 700 pairs."
        ),
        on_demand=True,
        filter="hgnc_edges",
        stored_as="9606.protein.physical.links.v12.5.hgnc_400.txt",
        license="CC BY 4.0",
        terms_url="https://string-db.org/cgi/access",
        citation=(
            "Szklarczyk D, Nastou K, Koutrouli M, et al. (2025). The STRING database in 2025: protein "
            "networks with directionality of regulation. Nucleic Acids Research 53:D730-D737. "
            "https://doi.org/10.1093/nar/gkae1113"
        ),
    ),
    Source(
        source_id="biogrid_hpv",
        version="5.0.262",
        filename="BIOGRID-PROJECT-human_papilloma_virus_hpv_project-5.0.262.zip",
        url=(
            "https://downloads.thebiogrid.org/Download/BioGRID/Release-Archive/BIOGRID-5.0.262/"
            "BIOGRID-PROJECT-human_papilloma_virus_hpv_project-5.0.262.zip"
        ),
        sha256="54bfb32baf95cb9138daa6629a317c6d20114c5e0e65f863a72a79dffb2cc8ca",
        note=(
            "The numbered release, not -LATEST.zip, which is replaced monthly. 18.5 MB as "
            "published, a zip of interactions, chemicals, PTMs and a gene index, with no CRISPR "
            "(ORCS) file. Its E6 and E7 rows span 20 HPV types, HPV16 the most studied. Committed "
            "as the interactions file's E6/E7-human rows."
        ),
        on_demand=True,
        filter="hpv_e6e7_human",
        stored_as="BIOGRID-PROJECT-human_papilloma_virus_hpv_project-INTERACTIONS-5.0.262.e6e7_human.txt",
        license="See BioGRID's terms and conditions",
        terms_url="https://wiki.thebiogrid.org/doku.php/terms_and_conditions",
        citation=(
            "Oughtred R, Rust J, Chang C, et al. (2021). The BioGRID database: a comprehensive "
            "biomedical resource of curated protein, genetic, and chemical interactions. Protein "
            "Science 30:187-200. https://doi.org/10.1002/pro.3978"
        ),
    ),
    Source(
        source_id="hpa",
        version="25.1",
        filename="proteinatlas.tsv.zip",
        url="https://v25.proteinatlas.org/download/proteinatlas.tsv.zip",
        sha256="ad401f8519ecdee5b67b0ad3bf28175d402d1ea0ad6c542b90fcab2bee39b470",
        note=(
            "Human Protein Atlas 25.1, released 2026-05-25 on Ensembl 109. 7.5 MB as published. "
            "The v25 address redirects to www.proteinatlas.org while 25 is current, so the digest, "
            "not the URL, holds the release: once 26 ships, the URL serves the v25 archive or the "
            "fetch fails on the pin. Committed as its RNA specificity and two prognostic columns."
        ),
        on_demand=True,
        filter="hpa_specificity",
        stored_as="proteinatlas.specificity.tsv",
        license="CC BY 4.0",
        terms_url="https://www.proteinatlas.org/about/licence",
        citation=(
            "Uhlén M, Fagerberg L, Hallström BM, et al. (2015). Tissue-based map of the human "
            "proteome. Science 347:1260419. https://doi.org/10.1126/science.1260419. Data from "
            "v25.proteinatlas.org"
        ),
    ),
)

BY_ID: dict[str, Source] = {s.source_id: s for s in SOURCES}


@dataclass(frozen=True)
class TableCopy:
    """A committed table that copies a share-alike source's columns, so it carries that licence."""

    path: str
    source_id: str
    columns: tuple[str, ...]


#: Every committed table copying a share-alike pin's content. ``sm_drugs`` holds ChEMBL drug names
#: taken from the OpenTargets tractability file.
SHARE_ALIKE_TABLES: tuple[TableCopy, ...] = (
    TableCopy("tables/annotation/hit_annotations.csv", "opentargets_tractability", ("sm_drugs",)),
)

def reference_path(source: Source) -> Path:
    """Where a fetched reference is committed: ``data/reference/<id>/<release>/<file>.gz``."""
    stem = (source.stored_as or source.filename).removesuffix(".gz")
    return REPO_ROOT / "data" / "reference" / source.source_id / source.release_dir / f"{stem}.gz"
