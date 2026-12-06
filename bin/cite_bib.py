#!/usr/bin/env python3
"""Format stored paper records as a bibliography in a named journal style, without the network.

A wrapper of citeproc-py (BSD-2-Clause-Views) with the CSL style repository packaged by
citeproc-py-styles (MIT); both pinned by the execution block in sharables/paper/bibliography.json.
The upstream code and the style files are installed by the runner, never copied here.

    cite_bib.py <records.json|dir> --style nature [--format plain|html] [--sort year|author|key]

Records may be CSL-JSON already, or the plainer shape a lab's own paper records tend to have
(key, title, authors as names, year, venue, doi, pmid), which is mapped onto CSL-JSON here. A
record with no title, or a style that is not installed, REFUSES and names it: a bibliography
with an entry quietly missing or mis-styled is worse than none, because nobody re-reads it.
"""
import argparse
import json
import os
import re
import sys

CSL_TYPES = {"article-journal", "article", "book", "chapter", "paper-conference", "thesis",
             "report", "webpage", "preprint", "dataset", "patent"}


def split_name(name):
    """'Victoria E. Ahn' or 'Ahn, Victoria E.' -> {'family': ..., 'given': ...}."""
    name = " ".join(str(name).split())
    if not name:
        return None
    if "," in name:
        family, _, given = name.partition(",")
        return {"family": family.strip(), "given": given.strip()}
    parts = name.split()
    if len(parts) == 1:
        return {"family": parts[0], "given": ""}
    # A trailing suffix stays with the family name: "Gilbert G. Privé Jr."
    if parts[-1].rstrip(".").lower() in ("jr", "sr", "ii", "iii", "iv"):
        return {"family": " ".join(parts[-2:]), "given": " ".join(parts[:-2])}
    return {"family": parts[-1], "given": " ".join(parts[:-1])}


def authors_of(record):
    people = record.get("author") or record.get("authors") or []
    out = []
    for person in people:
        if isinstance(person, dict):
            if person.get("family") or person.get("given"):
                out.append({"family": person.get("family", ""), "given": person.get("given", "")})
            elif person.get("name"):
                parsed = split_name(person["name"])
                if parsed:
                    out.append(parsed)
            elif person.get("literal"):
                out.append({"literal": person["literal"]})
        else:
            parsed = split_name(person)
            if parsed:
                out.append(parsed)
    return out


def year_of(record):
    issued = record.get("issued")
    if isinstance(issued, dict) and issued.get("date-parts"):
        try:
            return int(issued["date-parts"][0][0])
        except (ValueError, TypeError, IndexError):
            return None
    for key in ("year", "date", "published"):
        value = record.get(key)
        if value is None:
            continue
        match = re.search(r"\b(1[5-9]\d\d|20\d\d|21\d\d)\b", str(value))
        if match:
            return int(match.group(1))
    return None


def to_csl(record, source):
    """A record in whatever shape -> CSL-JSON. Raises SystemExit when it cannot be cited."""
    key = str(record.get("id") or record.get("key") or record.get("source")
               or os.path.splitext(os.path.basename(source))[0])
    title = record.get("title")
    if not title:
        raise SystemExit(f"REFUSED: {source}: a record with no title cannot be cited "
                         f"(key {key!r}); fix the record or leave it out deliberately")
    item = {"id": key, "title": " ".join(str(title).split())}
    kind = record.get("type") or record.get("doc_type") or "article-journal"
    item["type"] = kind if kind in CSL_TYPES else "article-journal"
    people = authors_of(record)
    if people:
        item["author"] = people
    year = year_of(record)
    if year:
        item["issued"] = {"date-parts": [[year]]}
    venue = (record.get("container-title") or record.get("venue") or record.get("journal")
             or record.get("booktitle"))
    if venue:
        item["container-title"] = str(venue)
    for src, dst in (("volume", "volume"), ("issue", "issue"), ("pages", "page"),
                     ("page", "page"), ("publisher", "publisher"), ("URL", "URL"),
                     ("url", "URL"), ("abstract", "abstract"), ("edition", "edition")):
        if record.get(src) and dst not in item:
            item[dst] = str(record[src])
    if record.get("doi") or record.get("DOI"):
        item["DOI"] = str(record.get("doi") or record.get("DOI"))
    note = []
    for label, field in (("PMID", "pmid"), ("PMCID", "pmcid")):
        if record.get(field):
            note.append(f"{label}: {record[field]}")
    if note:
        item["note"] = "; ".join(note)
    return item


def load_records(target):
    """-> [(csl_item, source_path)] from a JSON file, an array, or a directory of records."""
    paths = []
    if os.path.isdir(target):
        for root, dirs, files in os.walk(target):
            dirs[:] = sorted(d for d in dirs if not d.startswith("."))
            for name in sorted(files):
                if name.endswith(".json") and not name.startswith("."):
                    paths.append(os.path.join(root, name))
    elif os.path.isfile(target):
        paths = [target]
    else:
        raise SystemExit(f"REFUSED: no such file or directory: {target}")

    out, read = [], 0
    for path in paths:
        try:
            with open(path) as fh:
                data = json.load(fh)
        except (ValueError, OSError):
            continue                       # not a record file; the count below makes this visible
        read += 1
        records = data if isinstance(data, list) else [data]
        for record in records:
            if isinstance(record, dict) and (record.get("title") or record.get("id")
                                             or record.get("key")):
                out.append((to_csl(record, path), path))
    if not out:
        # Absence is not zero: nothing citable is a refusal, not an empty bibliography.
        raise SystemExit(f"REFUSED: no citable record in {target} "
                         f"({len(paths)} JSON file(s), {read} readable); nothing was formatted")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("records", help="CSL-JSON, a record file, or a directory of record JSONs")
    ap.add_argument("--style", default="nature",
                    help="a CSL style name (nature, american-chemical-society, apa, cell, "
                         "science, pnas, ...) or the path of a .csl file; default nature")
    ap.add_argument("--format", choices=("plain", "html"), default="plain")
    ap.add_argument("--sort", choices=("year", "author", "key"), default="year",
                    help="order of the entries (default year, oldest first)")
    ap.add_argument("--numbered", action="store_true", help="number the entries 1., 2., ...")
    a = ap.parse_args()

    from citeproc import CitationStylesStyle, CitationStylesBibliography
    from citeproc import Citation, CitationItem, formatter
    from citeproc.source.json import CiteProcJSON
    from citeproc_styles import get_style_filepath
    from citeproc_styles.errors import StyleNotFoundError

    items = load_records(a.records)
    if a.sort == "year":
        items.sort(key=lambda p: (year_of(p[0]) or 0, p[0]["id"]))
    elif a.sort == "author":
        items.sort(key=lambda p: ((p[0].get("author") or [{}])[0].get("family", "").lower(),
                                  year_of(p[0]) or 0))
    else:
        items.sort(key=lambda p: p[0]["id"])

    if os.path.exists(a.style):
        style_path = a.style
    else:
        try:
            style_path = get_style_filepath(a.style)
        except StyleNotFoundError:
            raise SystemExit(f"REFUSED: no CSL style called {a.style!r} is installed. "
                             f"Give an installed style name (nature, "
                             f"american-chemical-society, apa, cell, science) or the path of a "
                             f".csl file.")

    source = CiteProcJSON([item for item, _path in items])
    style = CitationStylesStyle(style_path, validate=False)
    bib = CitationStylesBibliography(style, source,
                                     formatter.html if a.format == "html" else formatter.plain)
    for item, _path in items:
        bib.register(Citation([CitationItem(item["id"])]))

    entries = [str(e) for e in bib.bibliography()]
    style_name = os.path.splitext(os.path.basename(style_path))[0]
    print(f"{len(entries)} reference(s), style {style_name}, sorted by {a.sort}")

    # A style silently renders what it is given. Say what was missing, or an incomplete
    # bibliography reads as a finished one.
    thin = [i["id"] for i, _p in items if not i.get("volume") or not i.get("page")]
    noauthor = [i["id"] for i, _p in items if not i.get("author")]
    noyear = [i["id"] for i, _p in items if not i.get("issued")]
    for label, missing in (("volume or pages", thin), ("an author", noauthor),
                           ("a year", noyear)):
        if missing:
            shown = ", ".join(missing[:3]) + (", ..." if len(missing) > 3 else "")
            print(f"note: {len(missing)} of {len(items)} record(s) have no {label} "
                  f"({shown}); the style prints what it has", file=sys.stderr)
    for n, entry in enumerate(entries, 1):
        # Some styles emit their own number label; strip it so --numbered is the only numbering.
        text = re.sub(r"^\(?\d+\)?\.?\s*", "", entry).strip()
        print(f"{n}. {text}" if a.numbered else text)


if __name__ == "__main__":
    main()
