#!/usr/bin/env python3
"""Find where every part of a DNA sequence comes from, by searching a library of sequence files.

A wrapper of mappy, the minimap2 Python binding (MIT), with Biopython (BSD-3-Clause) reading the
reference files and their annotations; both pinned by the execution block in sharables/dna/search.json.
The upstream code is installed by the runner, never copied here.

    dna_search.py <query> <reference> [<reference> ...] [--min-segment N] [--preset NAME]

A reference may be a file (FASTA, GenBank or plain sequence) or a directory, which is searched
to its leaves. Both strands of the query are searched. The query is reported as a run of
segments along its length: each one named with the reference sequence it came from, where, on
which strand, and — where the reference is annotated — the features it lands in. Any stretch
that matched nothing is printed as UNEXPLAINED with its coordinates and its first bases, so
what to search for next is always to hand.

Reading no reference sequence at all REFUSES rather than reporting an unexplained query: a
library that could not be read must never look like a query that matches nothing.
"""
import argparse
import os
import sys
import tempfile
import warnings

# The lab's own maps are written by ApE and by hand: unescaped quotes in qualifiers, short LOCUS
# lines. Biopython reads them anyway and warns per file, which buries the answer on a sweep.
warnings.filterwarnings("ignore", module="Bio")

FASTA_EXT = {".fa", ".fasta", ".fna", ".fas", ".ffn", ".mfa"}
GENBANK_EXT = {".gb", ".gbk", ".genbank", ".ape"}
PLAIN_EXT = {".seq", ".txt", ".dna"}
TABLE_EXT = {".csv", ".tsv"}
DNA_LETTERS = set("ACGTURYKMSWBDHVNacgturykmswbdhvn-* \t\r\n")


def read_plain(path):
    """A file that is just the sequence, as a .seq file saves it. -> [(name, seq)] or []."""
    with open(path, "r", errors="replace") as fh:
        text = fh.read()
    if not text.strip() or set(text) - DNA_LETTERS:
        return []
    seq = "".join(text.split()).replace("-", "").replace("*", "")
    if not seq:
        return []
    return [(os.path.basename(path), "", seq, [])]


def read_ape_feature_library(path):
    """ApE's own feature library. -> [(name, description, seq, [])], or [] when it is not one.

    The plasmid editor most of this group's maps are drawn in keeps its known parts in a
    HEADERLESS tab-separated file -- `name <tab> sequence <tab> type <tab> fwdcolour <tab>
    revcolour <tab> n <tab> n` -- and the lab's own libraries are exactly that
    (cloning-tutorials/sequences/Default_Features.txt holds 633 parts: pMB1 ori, bla, KnR,
    F1 ori, TP_lpp and the rest; Pimar/feature_libs/Features likewise). They are saved as
    .txt, which made them fall through to `read_plain` and read as one non-sequence, so the
    lab's own parts list was unreadable by every capability in this repository.

    Recognised by SHAPE, not by extension, because the file carries no header naming its
    columns and no magic first line: at least three tab-separated columns and a second column
    that is DNA, holding for most of the rows. The type column is kept as the description, so
    a caller can say a hit is a promoter rather than only a name.
    """
    try:
        with open(path, "r", errors="replace") as fh:
            lines = [l.rstrip("\n") for l in fh if l.strip()]
    except OSError:
        return []
    out, looked = [], 0
    for line in lines:
        cells = line.split("\t")
        if len(cells) < 3:
            continue
        looked += 1
        name, seq = cells[0].strip(), "".join(cells[1].split()).upper()
        if not name or not seq or set(seq) - set("ACGTURYKMSWBDHVN"):
            continue
        kind = cells[2].strip()
        out.append((name, "type=%s" % kind if kind else "", seq, []))
    # Some other three-column table could have one DNA-looking cell by accident. Demanding
    # that MOST candidate rows parse keeps this from claiming a spreadsheet, while a library
    # carrying a few comment or header lines still reads.
    if looked == 0 or len(out) < max(2, looked * 0.6):
        return []
    return out


def read_table(path):
    """A CSV or TSV with a name column and a sequence column. -> [(name, description, seq, [])].

    A collection of short parts is normally kept as a table, not a FASTA: the Anderson promoter
    collection is (name, sequence, activity). The other columns are not dropped silently; each
    row's remaining cells become its description, so whatever a caller prints beside the name
    still carries them. Returns [] when the file has no header naming both columns, so an
    ordinary spreadsheet handed in by mistake reads as 'holds no sequence' rather than as rows.
    """
    import csv
    delim = "\t" if os.path.splitext(path)[1].lower() == ".tsv" else ","
    try:
        with open(path, "r", errors="replace", newline="") as fh:
            rows = list(csv.DictReader(fh, delimiter=delim))
    except (OSError, csv.Error):
        return []
    if not rows or not rows[0]:
        return []
    cols = {(c or "").strip().lower(): c for c in rows[0]}
    name_col = next((cols[c] for c in ("name", "id", "identifier", "part") if c in cols), None)
    seq_col = next((cols[c] for c in ("sequence", "seq", "dna") if c in cols), None)
    if not name_col or not seq_col:
        return []
    out = []
    for r in rows:
        seq = "".join((r.get(seq_col) or "").split()).upper()
        name = (r.get(name_col) or "").strip()
        if not seq or not name or set(seq) - set("ACGTURYKMSWBDHVN"):
            continue
        rest = " ".join("%s=%s" % (k, v) for k, v in r.items()
                        if k not in (name_col, seq_col) and v not in (None, ""))
        out.append((name, rest, seq, []))
    return out


def features_of(record):
    out = []
    for f in record.features:
        if f.type == "source":
            continue
        # Biopython hands back a feature with location None when it could not parse the
        # location at all, and reading .start off that crashed the whole capability with an
        # AttributeError -- one file in the mounted worlds does it
        # (UCB_iGEM_Cheese .../pptpi.ape). A feature that cannot be placed cannot be searched
        # or drawn, so it is dropped and the other features of the map are still answered;
        # losing one annotation is not a reason to refuse somebody their map.
        if f.location is None:
            continue
        name = (f.qualifiers.get("gene") or f.qualifiers.get("product")
                or f.qualifiers.get("mobile_element_type") or f.qualifiers.get("label")
                or f.qualifiers.get("note") or [""])[0]
        out.append((f.type, name, int(f.location.start), int(f.location.end),
                    "-" if f.location.strand == -1 else "+"))
    return out


# `repair_locus` used to live here: a second rebuild of ApE's LOCUS line, beside the one in
# _genbank.py. It worked -- it read 831 of the 919 maps in the mounted worlds against
# _genbank's 832 -- which is exactly why it was dangerous rather than obviously broken. When
# _genbank learned to repair ApE's brace-closed locations (2026-12-19) the two drifted apart in
# a single commit and this reader fell 87 maps behind, so `dna/search`, `ab1/map` and
# `dna/family` could not open maps `dna/map` could. One definition now, in _genbank.


def sniff(path):
    """What a file actually is, by its first line — ApE saves GenBank as .seq, and often .txt."""
    try:
        with open(path, "r", errors="replace") as fh:
            head = fh.readline()
    except OSError:
        return None
    if head.startswith(">"):
        return "fasta"
    if head.startswith("LOCUS"):
        return "genbank"
    return None


def short_name(name):
    """A database FASTA header's usable label: `sp|P24205|LPXM_ECOLI` -> `LPXM_ECOLI`.

    UniProt, RefSeq and the NCBI nr headers all put the readable name third, behind two
    pipe-separated accessions, and the whole header is what every figure would otherwise be
    labelled with. One definition, because there were three: seq_tree.py split on `>= 2` pipes
    and protein_hydropathy.py on `== 2`, so a header carrying three pipes was already being
    labelled differently by two capabilities in this repository (found 2026-12-24).
    """
    parts = (name or "").split("|")
    return parts[2].strip() or name if len(parts) >= 3 and parts[2].strip() else name


def read_sequences(path):
    """-> [(name, description, sequence, features)] for one file; [] when it holds no sequence."""
    import io
    from Bio import SeqIO
    ext = os.path.splitext(path)[1].lower()
    fmt = sniff(path)
    if fmt is None:
        if ext in FASTA_EXT:
            fmt = "fasta"
        elif ext in GENBANK_EXT:
            fmt = "genbank"
        elif ext in TABLE_EXT:
            return read_table(path) or read_ape_feature_library(path)
        else:
            # An ApE feature library is tried BEFORE the plain reader, because it is normally
            # saved as .txt and the plain reader would call the whole file one bad sequence.
            # It recognises itself by shape and returns [] for anything else, so a genuinely
            # plain .seq still reaches read_plain untouched.
            library = read_ape_feature_library(path)
            if library:
                return library
            return read_plain(path) if ext in PLAIN_EXT else []
    if fmt == "genbank":
        # One definition of what ApE writes wrong, in _genbank: the LOCUS line's columns and a
        # complement location closed with a brace. This reader keeps the jobs _genbank does not
        # do -- sniffing the format, FASTA, tables, plain text, and pulling the features out.
        import _genbank
        try:
            records = _genbank.parse_genbank(path)
        except Exception:
            return []
    else:
        try:
            records = list(SeqIO.parse(path, fmt))
        except Exception:
            records = []
    if not records:
        return []
    out = []
    for r in records:
        seq = str(r.seq).upper()
        if not seq or seq.strip("N") == "":
            continue
        name = short_name(r.id) if fmt == "fasta" else r.id
        out.append((name or os.path.basename(path), r.description or "", seq,
                    features_of(r) if fmt == "genbank" else []))
    return out


def walk(targets):
    for t in targets:
        if os.path.isdir(t):
            for root, dirs, files in os.walk(t):
                dirs[:] = sorted(d for d in dirs if not d.startswith("."))
                for name in sorted(files):
                    if not name.startswith("."):
                        yield os.path.join(root, name)
        else:
            yield t


def load_library(targets):
    """-> (entries, files_read, files_seen). An entry is (key, file, name, desc, seq, features)."""
    entries, files_read, files_seen = [], 0, 0
    for path in walk(targets):
        if not os.path.isfile(path):
            raise SystemExit(f"REFUSED: no such reference file or directory: {path}")
        files_seen += 1
        found = read_sequences(path)
        if found:
            files_read += 1
        for i, (name, desc, seq, feats) in enumerate(found):
            entries.append((f"s{len(entries)}", path, name, desc, seq, feats))
    return entries, files_read, files_seen


def overlapping(features, start, end):
    return [f for f in features if f[2] < end and f[3] > start]


def describe(feature):
    kind, name, start, end, strand = feature
    label = f"{kind} {name}".strip()
    return f"{label} {start + 1}..{end} ({strand})"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("query", help="the sequence to explain: FASTA, GenBank or a plain .seq file")
    ap.add_argument("reference", nargs="+", help="sequence files or directories to search")
    ap.add_argument("--min-segment", type=int, default=30, metavar="N",
                    help="ignore matches shorter than N bases (default 30)")
    ap.add_argument("--min-unexplained", type=int, default=20, metavar="N",
                    help="report unmatched stretches of at least N bases (default 20)")
    ap.add_argument("--preset", default="map-ont",
                    help="minimap2 preset (default map-ont, which finds short junction segments; "
                         "asm10 and asm20 miss them)")
    a = ap.parse_args()

    import mappy
    from Bio import SeqIO

    entries, files_read, files_seen = load_library(a.reference)
    if not entries:
        # Absence is not zero: nothing readable is a refusal, not an unexplained query.
        raise SystemExit(f"REFUSED: no sequence could be read from {files_seen} reference file(s); "
                         f"nothing was searched")
    by_key = {e[0]: e for e in entries}
    total_bp = sum(len(e[4]) for e in entries)

    queries = read_sequences(a.query)
    if not queries:
        raise SystemExit(f"REFUSED: no sequence could be read from the query file {a.query}")

    with tempfile.TemporaryDirectory() as tmp:
        index = os.path.join(tmp, "reference.fa")
        with open(index, "w") as fh:
            for key, _path, _name, _desc, seq, _feats in entries:
                fh.write(f">{key}\n{seq}\n")
        aligner = mappy.Aligner(index, preset=a.preset)
        if not aligner:
            raise SystemExit("REFUSED: minimap2 could not index the reference library")

        print(f"library: {files_read} of {files_seen} file(s) held sequence, "
              f"{len(entries)} sequence(s), {total_bp:,} bp; preset {a.preset}")
        for qname, qdesc, qseq, _f in queries:
            hits = [h for h in aligner.map(qseq) if h.q_en - h.q_st >= a.min_segment]
            hits.sort(key=lambda h: (h.q_st, -(h.q_en - h.q_st)))
            covered = sum(h.q_en - h.q_st for h in hits)
            gaps, at = [], 0
            for h in hits:
                if h.q_st > at and h.q_st - at >= a.min_unexplained:
                    gaps.append((at, h.q_st))
                at = max(at, h.q_en)
            if len(qseq) - at >= a.min_unexplained:
                gaps.append((at, len(qseq)))
            unexplained = sum(e - s for s, e in gaps)
            print(f"{qname}: {len(qseq):,} bp, {len(hits)} segment(s) matched, "
                  f"{unexplained:,} bp unexplained")
            for h in hits:
                key, path, name, desc, _seq, feats = by_key[h.ctg]
                strand = "+" if h.strand == 1 else "-"
                pct = 100.0 * h.mlen / h.blen if h.blen else 0.0
                head = (f"  {h.q_st + 1}-{h.q_en} ({h.q_en - h.q_st:,} bp) -> {name} "
                        f"{h.r_st + 1}-{h.r_en} ({strand}), {h.mlen}/{h.blen} "
                        f"identities ({pct:.1f}%)")
                print(head)
                print(f"      in {os.path.basename(path)}" + (f": {desc}" if desc else ""))
                for f in overlapping(feats, h.r_st, h.r_en):
                    print(f"      lands in {describe(f)}")
            for start, end in gaps:
                shown = qseq[start:start + 60]
                print(f"  UNEXPLAINED {start + 1}-{end} ({end - start:,} bp): {shown}"
                      + ("..." if end - start > 60 else ""))
            if not hits:
                print("  nothing in the library matched any part of this sequence")


if __name__ == "__main__":
    main()
