"""The third-party notice and the data licence, rendered from the reference pins.

A source's terms are recorded once, on its pin in :mod:`hpvfxg.annotate.sources`. Both documents
are built from there, so a pin added or a licence corrected reaches them on the next
``make figures``, and ``make figures-check`` fails while the committed copies lag behind.
"""

from __future__ import annotations

from hpvfxg.annotate import biogrid, hpa, string
from hpvfxg.annotate.sources import SHARE_ALIKE_TABLES, SOURCES, Embedded, Source, reference_path
from hpvfxg.manuscript.render import TEMPLATE_DIR, render
from hpvfxg.screens import REPO_ROOT

#: Template name to the file it renders to, at the repo root where a reader looks for terms.
NOTICE_DOCUMENTS = {
    "third_party_notices": REPO_ROOT / "THIRD_PARTY_NOTICES.md",
    "data_license": REPO_ROOT / "DATA_LICENSE.md",
}

#: What each filter kept, as the module that applies it states it: the statement of changes.
TRANSFORMS = {**string.TRANSFORMS, **biogrid.TRANSFORMS, **hpa.TRANSFORMS}


def _committed(source: Source) -> str:
    return str(reference_path(source).relative_to(REPO_ROOT))


def _quoted(text: str) -> str:
    return "\n".join(f"> {line}" if line else ">" for line in text.splitlines())


def _embedded(item: Embedded) -> str:
    lines = [
        f"- **{item.name}** content, under its own licence: {item.license} ({item.terms_url}).",
        f"  Cite: {item.citation}",
    ]
    if item.notice:
        # Indented under its bullet, so the notice stays attached to the database it belongs to.
        lines += ["", "\n".join(f"  {line}" for line in _quoted(item.notice).splitlines())]
    return "\n".join(lines)


def source_entry(source: Source) -> str:
    """One source's notice: what is committed, its terms, its citation and what was changed."""
    lines = [
        f"### {source.source_id} {source.version}",
        "",
        f"- Committed as: `{_committed(source)}`",
        f"- Downloaded from: {source.url}",
        f"- Licence: {source.license} ({source.terms_url})",
        f"- Cite: {source.citation}",
    ]
    if source.filter:
        lines.append(f"- Changes: committed as a filtered copy of the download, keeping {TRANSFORMS[source.filter]}.")
    else:
        lines.append("- Changes: none; the download is committed as published, gzip-compressed.")
    if source.notice:
        lines += ["", "Notice, reproduced as its terms require:", "", _quoted(source.notice)]
    if source.embedded:
        lines += ["", "This file carries content from other databases:", ""]
        lines += ["\n\n".join(_embedded(item) for item in source.embedded)]
    return "\n".join(lines)


def share_alike_files() -> list[tuple[str, str]]:
    """Each of the repo's own tables licensed CC BY-SA 4.0, with the source it copies from.

    Only tables are listed: a pinned reference is the publisher's file, redistributed under the
    publisher's terms as the notice states them, not relicensed here.
    """
    by_id = {s.source_id: s for s in SOURCES}
    files = []
    for copy in SHARE_ALIKE_TABLES:
        source = by_id[copy.source_id]
        names = [e.name for e in source.embedded if e.license.startswith("CC BY-SA")] or [source.source_id]
        columns = ", ".join(f"`{c}`" for c in copy.columns)
        files.append((copy.path, f"{columns} copies {', '.join(names)} content from `{_committed(source)}`"))
    return files


def values() -> dict[str, str]:
    return {
        "sources": "\n\n".join(source_entry(s) for s in SOURCES),
        "share_alike_files": "\n".join(f"- `{path}`: {why}." for path, why in share_alike_files()),
    }


def documents() -> dict[str, str]:
    """Each notice document's text. Raises if a listed share-alike file is not committed."""
    missing = [path for path, _ in share_alike_files() if not (REPO_ROOT / path).is_file()]
    if missing:
        raise ValueError(f"share-alike files listed but not committed: {missing}")
    templates = {name: (TEMPLATE_DIR / f"{name}.md").read_text(encoding="utf-8") for name in NOTICE_DOCUMENTS}
    return render(values(), templates)


__all__ = ["NOTICE_DOCUMENTS", "documents", "share_alike_files", "source_entry", "values"]
