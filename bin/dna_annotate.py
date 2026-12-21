#!/usr/bin/env python3
"""A bare sequence annotated against a library of known parts, and written out as a map.

A raw Sanger read, a FASTA, or a map that opens and carries no features is searched on both
strands against libraries of known parts -- ApE feature libraries, FASTA, part tables, or the
features of maps you already have -- and written out as an annotated GenBank that ApE and every
other editor opens.

No network, no credentials, no files outside the arguments given.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def revcomp(seq):
    return seq.translate(str.maketrans("ACGTRYKMSWBDHVN", "TGCAYRMKSWVHDBN"))[::-1]


def load_query(path, which):
    import dna_search
    found = dna_search.read_sequences(path)
    if not found:
        raise SystemExit(f"REFUSED: no DNA sequence could be read from {path}. "
                         f"`dna/map-audit` will say what the file actually is.")
    if which >= len(found):
        raise SystemExit(f"REFUSED: {path} holds {len(found)} sequence(s); there is no #{which + 1}")
    return found[which], len(found)


def load_parts(paths, min_length):
    """-> ([(name, kind, seq)], files_read, skipped_short). Duplicate name+sequence collapsed."""
    import dna_search
    parts, seen, read, short = [], set(), 0, 0
    for path in dna_search.walk(paths):
        if not os.path.isfile(path):
            raise SystemExit(f"REFUSED: no such part library file or directory: {path}")
        found = dna_search.read_sequences(path)
        if not found:
            continue
        read += 1
        for name, desc, seq, feats in found:
            # A map handed in as a library contributes its ANNOTATED FEATURES as parts, not its
            # whole sequence: a plasmid used as a parts source is useful for the parts on it.
            if feats:
                for ftype, fname, start, end, strand in feats:
                    sub = seq[start:end]
                    if strand == "-":
                        sub = revcomp(sub)
                    add(parts, seen, fname or ftype, ftype, sub, min_length)
            else:
                kind = next((d.split("=", 1)[1] for d in desc.split()
                             if d.startswith("type=")), "misc_feature")
                add(parts, seen, name, kind, seq, min_length)
    for name, kind, seq in list(parts):
        if len(seq) < min_length:
            short += 1
    parts = [p for p in parts if len(p[2]) >= min_length]
    return parts, read, short


def add(parts, seen, name, kind, seq, min_length):
    seq = (seq or "").upper()
    if not seq or not name:
        return
    key = (name, seq)
    if key in seen:
        return
    seen.add(key)
    parts.append((name, kind or "misc_feature", seq))


def hamming_at_most(a, b, k):
    bad = 0
    for x, y in zip(a, b):
        if x != y:
            bad += 1
            if bad > k:
                return None
    return bad


def find_part(query, part_seq, mismatches):
    """-> [(start0, strand, mismatches)] for every placement of this part in the query."""
    hits = []
    for strand, probe in (("+", part_seq), ("-", revcomp(part_seq))):
        if strand == "-" and probe == part_seq:
            continue                      # a palindrome: do not report it twice
        if mismatches == 0:
            start = query.find(probe)
            while start != -1:
                hits.append((start, strand, 0))
                start = query.find(probe, start + 1)
        else:
            n = len(probe)
            for start in range(0, len(query) - n + 1):
                bad = hamming_at_most(query[start:start + n], probe, mismatches)
                if bad is not None:
                    hits.append((start, strand, bad))
    return hits


def write_genbank(path, name, seq, circular, hits, source_note):
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from Bio.SeqFeature import SeqFeature, SimpleLocation
    from Bio import SeqIO

    rec = SeqRecord(Seq(seq), id=name[:16] or "sequence", name=(name or "sequence")[:16],
                    description=name or "")
    rec.annotations["molecule_type"] = "DNA"
    rec.annotations["topology"] = "circular" if circular else "linear"
    rec.annotations["comment"] = source_note
    for h in hits:
        q = {"label": [h["name"]], "note": ["annotated by clotho-ontology dna/annotate"]}
        if h["mismatches"]:
            q["note"].append("%d mismatch(es) to the library sequence" % h["mismatches"])
        rec.features.append(SeqFeature(
            SimpleLocation(h["start"], h["end"], strand=1 if h["strand"] == "+" else -1),
            type=h["kind"] or "misc_feature", qualifiers=q))
    rec.features.sort(key=lambda f: int(f.location.start))
    SeqIO.write([rec], path, "genbank")


def main():
    ap = argparse.ArgumentParser(
        description="Annotate a bare sequence against libraries of known parts.")
    ap.add_argument("sequence", help="the sequence to annotate: FASTA, GenBank/ApE, or raw text")
    ap.add_argument("library", nargs="+",
                    help="part libraries: ApE feature library, FASTA, part table, GenBank maps, "
                         "or folders of them")
    ap.add_argument("--min-length", type=int, default=12,
                    help="ignore library parts shorter than this (default 12); short parts match "
                         "everywhere and bury the real annotation")
    ap.add_argument("--mismatches", type=int, default=0,
                    help="allow up to this many mismatched bases per part (default 0, exact). "
                         "Anything above 0 is a much slower scan")
    ap.add_argument("--which", type=int, default=1, metavar="N",
                    help="annotate the Nth sequence in the file (default 1)")
    ap.add_argument("--out", metavar="GENBANK", help="write the annotated map here")
    ap.add_argument("--circular", action="store_true", help="mark the written map circular")
    args = ap.parse_args()

    if args.mismatches < 0 or args.min_length < 1:
        raise SystemExit("REFUSED: --mismatches cannot be negative and --min-length must be >= 1")

    (name, _desc, query, existing), total = load_query(args.sequence, args.which - 1)
    parts, files_read, short = load_parts(args.library, args.min_length)
    if not parts:
        raise SystemExit(
            f"REFUSED: no usable parts in {len(args.library)} librar(y/ies). Nothing was "
            f"annotated. A library is an ApE feature library, a FASTA, a part table with name "
            f"and sequence columns, or GenBank maps whose features are used as the parts.")

    hits = []
    for pname, kind, pseq in parts:
        if len(pseq) > len(query):
            continue
        for start, strand, bad in find_part(query, pseq, args.mismatches):
            hits.append({"name": pname, "kind": kind, "start": start,
                         "end": start + len(pseq), "strand": strand, "mismatches": bad})
    hits.sort(key=lambda h: (h["start"], -(h["end"] - h["start"])))

    covered = set()
    for h in hits:
        covered.update(range(h["start"], h["end"]))

    print(f"{name}: {len(query)} bp"
          + (f"  (sequence {args.which} of {total} in the file)" if total > 1 else ""))
    print(f"searched {len(parts)} part(s) from {files_read} librar(y/ies) on both strands, "
          f"{'exact matches only' if not args.mismatches else f'up to {args.mismatches} mismatch(es)'}"
          + (f"; {short} part(s) shorter than {args.min_length} bp ignored" if short else ""))
    if existing:
        print(f"  NOTE: this file ALREADY carries {len(existing)} feature(s). They are left "
              f"exactly as they are and are not re-annotated; what is written out is the "
              f"library's annotation of the sequence.")
    print()

    if not hits:
        print("no part in the library was found in this sequence.")
        print("That is a real answer: the sequence may be of something the library does not "
              "describe. --mismatches 1 or 2 will find a part carrying a sequencing error, and "
              "--min-length lower will admit shorter parts.")
        return 0

    print(f"  {'part':<28}  {'type':<14}  {'start..end':>13}  str  bp  mism")
    for h in hits:
        print(f"  {h['name'][:28]:<28}  {h['kind'][:14]:<14}  "
              f"{str(h['start'] + 1) + '..' + str(h['end']):>13}  {h['strand']:^3}  "
              f"{h['end'] - h['start']:>4}  {h['mismatches'] if h['mismatches'] else '':>4}")
    print()
    pct = 100.0 * len(covered) / len(query) if query else 0.0
    print(f"{len(hits)} feature(s) placed, covering {len(covered)} of {len(query)} bp ({pct:.1f}%)")
    gaps = unannotated_runs(covered, len(query))
    if gaps:
        biggest = max(gaps, key=lambda g: g[1] - g[0])
        print(f"{len(gaps)} stretch(es) match no part in the library; the longest is "
              f"{biggest[1] - biggest[0]} bp at {biggest[0] + 1}..{biggest[1]}. "
              f"dna/search will say whether it is something known elsewhere, and dna/orfs what "
              f"it would encode.")

    if args.out:
        write_genbank(args.out, name, query, args.circular, hits,
                      "Annotated by clotho-ontology dna/annotate against %d part(s) from %d "
                      "library file(s). Placements are sequence matches, not evidence of "
                      "function." % (len(parts), files_read))
        print(f"wrote {args.out}")
    return 0


def unannotated_runs(covered, length):
    runs, start = [], None
    for i in range(length):
        if i not in covered:
            if start is None:
                start = i
        elif start is not None:
            runs.append((start, i))
            start = None
    if start is not None:
        runs.append((start, length))
    return [r for r in runs if r[1] - r[0] >= 20]


if __name__ == "__main__":
    sys.exit(main())
