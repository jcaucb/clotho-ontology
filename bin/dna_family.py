#!/usr/bin/env python3
"""Align a family of related DNA sequences to one of them and draw where they differ.

The members of a promoter, RBS or terminator library, or the clones of one part, stacked under
a reference with every base that differs from it coloured and every varied column marked, so a
library's design and what came back can be compared by eye. Built 2026-12-09 as a wrap of
pyMSAviz (moshi4, MIT), which draws the stacked alignment; the members are aligned to the
reference pairwise by Biopython's PairwiseAligner (BSD-3-Clause, by its dual licence), because
every multiple aligner on PyPI (pyfamsa, pymuscle5) is GPL-3.0. Both are pinned by the
execution block in sharables/dna/family.json; nothing upstream is copied here. The sequence
reader is dna_search.py's own, imported, not copied.

    dna_family.py <file> [<file> ...] --out <file.png> [--ref NAME] [--wrap N]

A file is FASTA (several records), GenBank or plain sequence. The reference is the first
sequence read unless --ref names one. A FASTA whose records already carry '-' and are all one
length is taken as an alignment and drawn as it is.

Each member is aligned to the reference on both strands and the better strand kept (said, so a
member read backwards never shows as wholly different). A base the member has that the
reference lacks becomes an insertion column; a reference base the member lacks is a '-'. All
differences are named in the reference's own coordinates (1-based).
"""
import argparse
import os
import sys
import tempfile
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dna_search  # noqa: E402  the sequence reader (ApE quirks included), one definition

COMP = str.maketrans("ACGTRYKMSWBDHVN-", "TGCAYRMKSWVHDBN-")
BASE_COLOURS = {"A": "#7fd3a8", "C": "#7fb3e0", "G": "#f2cc7f", "T": "#eba07f"}
SAME, REF_ROW, OTHER = "#f2f2f2", "#dfe6ee", "#cccccc"
IUPAC = {frozenset(k): v for k, v in {
    "A": "A", "C": "C", "G": "G", "T": "T", "AG": "R", "CT": "Y", "GT": "K", "AC": "M",
    "CG": "S", "AT": "W", "CGT": "B", "AGT": "D", "ACT": "H", "ACG": "V", "ACGT": "N"}.items()}


def revcomp(s):
    return s.translate(COMP)[::-1]


def aligner():
    from Bio import Align
    al = Align.PairwiseAligner()
    al.mode = "global"
    al.match_score, al.mismatch_score = 2, -3
    al.open_gap_score, al.extend_gap_score = -5, -2
    # a member shorter or longer at its ends is not penalised for it
    al.end_gap_score = 0
    return al


def pairwise(al, ref, seq):
    """-> (score, [(ref_index or None, member_base or '-')] in alignment order)."""
    a = al.align(ref, seq)[0]
    rows = a[0], a[1]
    out, i = [], 0
    for r, m in zip(*rows):
        if r == "-":
            out.append((None, m))         # the member's extra base, after ref index i-1
        else:
            out.append((i, m))
            i += 1
    return a.score, out


def build(names, seqs, ref_i):
    """Reference-anchored alignment. -> (rows, ref_col_of, strands)."""
    al = aligner()
    ref = seqs[ref_i]
    L = len(ref)
    per = []            # per member: (bases at ref positions, insertions after each ref position)
    strands = []
    for k, s in enumerate(seqs):
        if k == ref_i:
            per.append((list(ref), {}))
            strands.append("+")
            continue
        fwd = pairwise(al, ref, s)
        rev = pairwise(al, ref, revcomp(s))
        score, path = fwd if fwd[0] >= rev[0] else rev
        strands.append("+" if fwd[0] >= rev[0] else "-")
        at = ["-"] * L
        ins = {}
        last = -1                       # insertions before ref position 0 are keyed -1
        for ri, m in path:
            if ri is None:
                ins.setdefault(last, []).append(m)
            else:
                at[ri] = m
                last = ri
        per.append((at, ins))
    width = Counter()
    for _, ins in per:
        for key, bases in ins.items():
            width[key] = max(width[key], len(bases))
    rows = []
    for at, ins in per:
        cols = list("".join(ins.get(-1, [])).ljust(width[-1], "-"))
        for p in range(L):
            cols.append(at[p])
            cols.extend("".join(ins.get(p, [])).ljust(width[p], "-"))
        rows.append("".join(cols))
    ref_col_of = []      # alignment column -> reference position (1-based), or None in an insertion
    for p in [-1] + list(range(L)):
        if p >= 0:
            ref_col_of.append(p + 1)
        ref_col_of.extend([None] * width[p])
    return rows, ref_col_of, strands


def differences(row, ref_row, ref_col_of):
    """Named in reference coordinates: A6G, ins 12^13 AT, del 14-15, N at 7."""
    out, c, n = [], 0, len(row)
    while c < n:
        r, m, p = ref_row[c], row[c], ref_col_of[c]
        if p is None:                       # an insertion column
            j = c
            while j < n and ref_col_of[j] is None:
                j += 1
            extra = "".join(x for x in row[c:j] if x != "-")
            if extra:
                before = next((ref_col_of[k] for k in range(c - 1, -1, -1) if ref_col_of[k]), 0)
                out.append(f"ins {before}^{before + 1} {extra}")
            c = j
        elif m == "-":
            # an insertion column empty in this member does not end its deletion
            j, last = c, p
            while j < n and row[j] == "-":
                if ref_col_of[j] is not None:
                    last = ref_col_of[j]
                j += 1
            out.append(f"del {p}" if last == p else f"del {p}-{last}")
            c = j
        else:
            if m != r:
                out.append(f"{m} at {p}" if m not in "ACGT" else f"{r}{p}{m}")
            c += 1
    return out


def consensus(rows):
    """IUPAC code of the bases in each column; lower case where most members have a gap."""
    out = []
    for col in zip(*rows):
        bases = frozenset(b for b in col if b in "ACGT")
        code = IUPAC.get(bases, "-") if bases else "-"
        out.append(code.lower() if 2 * sum(b == "-" for b in col) > len(col) else code)
    return "".join(out)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("files", nargs="+")
    ap.add_argument("--out", required=True, help="the PNG to write (overwritten)")
    ap.add_argument("--ref", help="the reference sequence's name; default the first read")
    ap.add_argument("--wrap", type=int, default=60, help="columns per row of the figure")
    a = ap.parse_args()

    names, seqs, raw = [], [], []
    for path in a.files:
        if not os.path.isfile(path):
            sys.exit(f"dna_family: COULD NOT READ {path}: no such file")
        got = dna_search.read_sequences(path)
        if not got:
            sys.exit(f"dna_family: COULD NOT READ {path}: no sequence in it")
        for name, _desc, seq, _feats in got:
            names.append(name)
            seqs.append(seq)
        if dna_search.sniff(path) == "fasta":   # keep the gaps the reader may have dropped
            from Bio import SeqIO
            raw.extend(str(r.seq).upper() for r in SeqIO.parse(path, "fasta"))
    if len(seqs) < 2:
        sys.exit("dna_family: need at least two sequences to compare; read "
                 f"{len(seqs)}")
    if len(set(names)) != len(names):
        dup = [n for n, k in Counter(names).items() if k > 1][0]
        sys.exit(f"dna_family: two sequences are both named {dup!r}; rename one")
    if a.ref and a.ref not in names:
        sys.exit(f"dna_family: no sequence named {a.ref!r}; read: {', '.join(names)}")
    ref_i = names.index(a.ref) if a.ref else 0

    prealigned = (len(raw) == len(seqs) and any("-" in s for s in raw)
                  and len({len(s) for s in raw}) == 1)
    if prealigned:
        rows = raw
        ref_col_of, p = [], 0
        for b in rows[ref_i]:
            if b == "-":
                ref_col_of.append(None)
            else:
                p += 1
                ref_col_of.append(p)
        strands = ["+"] * len(rows)
    else:
        seqs = [x.replace("-", "") for x in seqs]
        rows, ref_col_of, strands = build(names, seqs, ref_i)
    ref_len = len(seqs[ref_i].replace("-", ""))
    ref_row = rows[ref_i]
    ncol = len(ref_row)
    varied = [c for c in range(ncol) if len({r[c] for r in rows}) > 1]

    how = "taken as aligned" if prealigned else "aligned pairwise to it"
    print(f"{len(rows)} sequence(s); reference {names[ref_i]} "
          f"({ref_len} bp), {how}; {ncol} column(s), {len(varied)} varied")
    print(f"consensus (IUPAC): {consensus(rows)}")
    print("varied columns (reference position: bases seen):")
    for c in varied:
        p = ref_col_of[c]
        where = f"{p}" if p else "ins"
        seen = Counter(r[c] for r in rows)
        print(f"    {where:>5}  " + " ".join(f"{b}x{k}" for b, k in
                                         sorted(seen.items(), key=lambda t: (-t[1], t[0]))))
    w = max(len(n) for n in names)
    for k, (name, row) in enumerate(zip(names, rows)):
        if k == ref_i:
            print(f"{name:<{w}}  reference")
            continue
        diffs = differences(row, ref_row, ref_col_of)
        same = sum(1 for c in range(ncol) if row[c] == ref_row[c] and row[c] != "-")
        flip = " (reverse complement)" if strands[k] == "-" else ""
        print(f"{name:<{w}}  {100 * same / ref_len:.1f}% identical "
              f"({same}/{ref_len}){flip}  " + (" ".join(diffs) if diffs else "same"))

    draw(a.out, names, rows, ref_i, varied, a.wrap)
    print(a.out)


def draw(out, names, rows, ref_i, varied, wrap):
    os.environ["MPLCONFIGDIR"] = tempfile.mkdtemp(prefix="dna-family-")
    # the macOS system-font scan hangs with nobody logged in; bundled fonts only
    os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
    import matplotlib
    matplotlib.use("Agg")
    from Bio.Align import MultipleSeqAlignment
    from Bio.Seq import Seq
    from Bio.SeqRecord import SeqRecord
    from pymsaviz import MsaViz

    label = [n + ("  (ref)" if k == ref_i else "") for k, n in enumerate(names)]
    msa = MultipleSeqAlignment([SeqRecord(Seq(r), id=label[k], description="")
                                for k, r in enumerate(rows)])
    ref_row = rows[ref_i]

    def colour(row, col, ch, _msa):
        if ch == "-":
            return "#ffffff"
        if row == ref_i:
            return REF_ROW
        if ch == ref_row[col]:
            return SAME
        return BASE_COLOURS.get(ch, OTHER)

    mv = MsaViz(msa, wrap_length=min(wrap, len(ref_row)), show_count=False, show_grid=True)
    mv.set_custom_color_func(colour)
    if varied:
        mv.add_markers([c + 1 for c in varied], marker="v", color="#555555", size=5)
    mv.savefig(out, dpi=150)


if __name__ == "__main__":
    main()
