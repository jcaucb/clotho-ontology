#!/usr/bin/env python3
"""A folder of plasmid maps audited: which open, which only open after repair, which refuse.

DIY, written 2026-12-20. No outside package does this; it is built on this repository's own
`bin/_genbank.py`, the one definition of what ApE writes wrong, so the audit answers for exactly
the readers every other capability here uses.

    map_audit.py <folder-or-file> [...] [--all] [--ext .seq,.gb] [--no-features]

The question it answers is the one a lab has every reason to ask of its own repository: can the
toolkit actually open these maps? A library that is silently half-readable looks exactly like a
library that is fine, right up to the moment a capability is pointed at it.
"""
import argparse
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

MAP_EXT = (".seq", ".gb", ".gbk", ".ape", ".genbank")
DNA = set("ACGTUNRYKMSWBDHVacgtunrykmswbdhv \t\r\n0123456789/")


def shape(text):
    """What a file that is not GenBank actually looks like, so 'not a map' is never the answer
    to 'what is this'."""
    stripped = text.lstrip()
    if not stripped:
        return "empty file"
    if stripped.startswith(">"):
        return "FASTA"
    if stripped[:1] in "@+" and stripped.count("\n@") > 1:
        return "FASTQ"
    body = stripped[:4000]
    letters = [c for c in body if c.isalpha()]
    if letters and sum(1 for c in body if c in DNA) / len(body) > 0.95:
        return "raw sequence text"
    if "\x00" in body[:200]:
        return "binary"
    return "text, not a sequence format"


def classify(path, want_features):
    """-> (verdict, detail, facts). Verdict is one of READS, REPAIRED, REFUSED, NOT GENBANK."""
    import _genbank
    from Bio import SeqIO

    try:
        with open(path, "r", errors="replace") as fh:
            text = fh.read()
    except OSError as err:
        return "REFUSED", f"cannot be opened: {err}", {}

    if not re.search(r"^LOCUS", text, re.M):
        return "NOT GENBANK", shape(text), {}

    import io
    import warnings

    def parse(payload):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            return list(SeqIO.parse(io.StringIO(payload), "genbank"))

    plain = None
    try:
        plain = parse(text)
    # Not just ValueError: a malformed header makes Biopython raise AttributeError from inside
    # its own scanner (seen on a real map while auditing all fifteen worlds). A reader that
    # crashes and a file that cannot be read mean the same thing here -- the file is refused --
    # and an audit that dies on one file in 1,614 has failed at the one job it has.
    except Exception as err:                                       # noqa: BLE001
        plain_err = "%s: %s" % (type(err).__name__, err) if not isinstance(err, ValueError) \
            else str(err)
    else:
        plain_err = None if plain else "the file holds no GenBank record"

    def facts_of(recs):
        if not recs or not want_features:
            return {"records": len(recs)}
        rec = recs[0]
        _, circular = None, None
        try:
            circular = _genbank.topology_of(path, rec)
        except Exception:                                          # noqa: BLE001
            circular = None
        return {"records": len(recs), "bp": len(rec.seq),
                "features": len([f for f in rec.features if f.type != "source"]),
                "topology": "circular" if circular else "linear"}

    if plain:
        return "READS", "", facts_of(plain)

    try:
        recs = _genbank.parse_genbank(path)
    except Exception as err:                                       # noqa: BLE001
        detail = str(err) if isinstance(err, ValueError) else "%s: %s" % (type(err).__name__, err)
        return "REFUSED", detail.split(": ", 1)[-1] if isinstance(err, ValueError) else detail, {}
    if not recs:
        return "REFUSED", plain_err or "no GenBank record in the file", {}

    # It needed a repair. WHICH one is worth saying -- they are different defects with different
    # fixes upstream, and a lab that knows its maps carry one can stop making more. Each repair
    # is tried ON ITS OWN and the answer is which one was actually sufficient, rather than which
    # one changed the text: `canonical_locus` rewrites a valid LOCUS line's spacing too, so
    # "it changed something" would blame the LOCUS line for every brace-only file.
    head = text.lstrip().split("\n", 1)[0]
    fixed_head = _genbank.canonical_locus(head) if head.startswith("LOCUS") else None
    locus_only = (text.replace(head, fixed_head, 1)
                  if fixed_head and fixed_head != head else None)
    brace_only = _genbank.repair_locations(text)
    comment_only = _genbank.repair_structured_comment(text)
    needed = []
    for label, payload in (("LOCUS line", locus_only),
                           ("brace location", brace_only if brace_only != text else None),
                           ("re-wrapped structured COMMENT",
                            comment_only if comment_only != text else None)):
        if payload is None:
            continue
        try:
            if parse(payload):
                return "REPAIRED", label, facts_of(recs)
        except Exception:                                          # noqa: BLE001
            pass
        needed.append(label)
    which = " and ".join(needed) if needed else "repair"
    return "REPAIRED", which, facts_of(recs)


def collect(targets, exts):
    files = []
    for t in targets:
        if os.path.isfile(t):
            files.append(t)
        elif os.path.isdir(t):
            for root, dirs, names in os.walk(t):
                dirs[:] = [d for d in dirs if d != ".git"]
                for n in sorted(names):
                    if os.path.splitext(n)[1].lower() in exts:
                        files.append(os.path.join(root, n))
        else:
            sys.exit(f"map_audit: no such file or folder: {t}")
    return sorted(set(files))


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("targets", nargs="+", help="folders or files to audit")
    p.add_argument("--all", action="store_true",
                   help="list every file, not only the ones that are not plainly readable")
    p.add_argument("--ext", help=f"comma-separated extensions (default {','.join(MAP_EXT)})")
    p.add_argument("--no-features", action="store_true",
                   help="do not open readable records to count their features (faster)")
    p.add_argument("--strict", action="store_true",
                   help="exit 2 when any file refuses, for a check that should fail")
    args = p.parse_args()

    exts = tuple(e if e.startswith(".") else "." + e
                 for e in (args.ext.lower().split(",") if args.ext else MAP_EXT))
    files = collect(args.targets, exts)
    if not files:
        sys.exit(f"map_audit: no file with a map extension ({', '.join(exts)}) under "
                 f"{', '.join(args.targets)}")

    rows = [(f,) + classify(f, not args.no_features) for f in files]
    order = {"REFUSED": 0, "REPAIRED": 1, "NOT GENBANK": 2, "READS": 3}
    base = os.path.commonpath([os.path.abspath(f) for f in files]) if len(files) > 1 else ""

    print(f"{len(files)} file(s) with a map extension ({', '.join(exts)}) under "
          f"{', '.join(args.targets)}")
    shown = [r for r in rows if args.all or r[1] != "READS"]
    for path, verdict, detail, facts in sorted(shown, key=lambda r: (order[r[1]], r[0])):
        name = os.path.relpath(os.path.abspath(path), base) if base else path
        extra = ""
        if facts.get("bp"):
            extra = (f"  [{facts['bp']} bp {facts.get('topology', '')}, "
                     f"{facts['features']} feature(s)]")
        print(f"  {verdict:<11} {name}{(': ' + detail) if detail else ''}{extra}")

    counts = {}
    for _, verdict, detail, _ in rows:
        counts[verdict] = counts.get(verdict, 0) + 1
    genbank = counts.get("READS", 0) + counts.get("REPAIRED", 0) + counts.get("REFUSED", 0)
    print(f"{genbank} of {len(files)} are GenBank; "
          f"{counts.get('READS', 0)} open with a standard reader, "
          f"{counts.get('REPAIRED', 0)} only after repair, "
          f"{counts.get('REFUSED', 0)} refuse")

    for verdict in ("REPAIRED", "REFUSED", "NOT GENBANK"):
        by = {}
        for _, v, detail, _ in rows:
            if v == verdict:
                by[detail] = by.get(detail, 0) + 1
        for detail, n in sorted(by.items(), key=lambda kv: (-kv[1], kv[0])):
            print(f"  {verdict}: {n} x {detail}")

    bare = [r for r in rows if r[1] in ("READS", "REPAIRED") and r[3].get("features") == 0]
    if bare:
        print(f"  {len(bare)} map(s) open but carry no features at all: "
              + ", ".join((os.path.relpath(os.path.abspath(r[0]), base) if base
                             else r[0]) for r in bare[:5])
              + (" ..." if len(bare) > 5 else ""))

    if args.strict and counts.get("REFUSED"):
        sys.exit(2)   # an audit that finds problems has SUCCEEDED; --strict is for a gate


if __name__ == "__main__":
    main()
