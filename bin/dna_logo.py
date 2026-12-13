#!/usr/bin/env python3
"""A sequence logo of a family of DNA sequences: what each position conserves, in bits.

Built 2026-12-13. A wrapper over logomaker 0.8.7 (Tareen and Kinney 2020, MIT), which turns the
aligned sequences into a counts matrix and an information matrix and draws the logo, and over
Biopython 1.88, which reads the sequences and, when they differ in length, aligns each to a
reference. Pinned by the execution block in sharables/dna/logo.json. No upstream code is copied.

    dna_logo.py <family.fasta|.csv|.tsv> --out <file.png> [--ref NAME] [--first N] [--last N]

The members are the sequences of one library or one part family: promoter, RBS or terminator
library members, binding sites, clones of one part. When they are all one length (or a FASTA
already aligned with '-') they are taken column by column as they are. When they differ, --ref
names the member every other is aligned to (Biopython global alignment, the scoring dna/family
uses), and the logo is drawn in the reference's coordinates: a deletion in a member is a gap in
that column, an insertion relative to the reference is left out and counted.

Each column's height is its information, 2 - H bits over the bases present, scaled by the
fraction of members that have a base there, so a column most members lack is short however
pure it is. Small families overstate it: a column of n random bases still reads about
3 / (2 n ln 2) bits, and that figure is printed so a reader can tell conservation from chance.
"""
import argparse
import csv
import math
import os
import sys
import tempfile

BASES = "ACGT"


def read(path):
    """-> [(name, sequence)] from FASTA, or from a CSV/TSV with a name and a sequence column."""
    low = path.lower()
    if low.endswith((".csv", ".tsv", ".txt")):
        with open(path, newline="", errors="replace") as fh:
            sample = fh.read(4096)
            fh.seek(0)
            rows = list(csv.DictReader(fh, delimiter="\t" if "\t" in sample.split("\n")[0]
                                       else ","))
        if not rows:
            raise SystemExit(f"COULD NOT READ {path}: no rows")
        header = {h.strip().lower(): h for h in rows[0]}
        cn = next((header[k] for k in ("name", "id", "identifier", "part") if k in header), None)
        cs = next((header[k] for k in ("sequence", "seq", "dna") if k in header), None)
        if cn is None or cs is None:
            raise SystemExit(f"{path}: needs a name column (name/id/identifier/part) and a "
                             f"sequence column (sequence/seq/dna); found {list(rows[0])}")
        return [(r[cn].strip(), r[cs].strip().upper()) for r in rows if r.get(cs, "").strip()]
    from Bio import SeqIO
    try:
        return [(r.id, str(r.seq).upper()) for r in SeqIO.parse(path, "fasta")]
    except Exception as e:  # noqa: BLE001 -- any parse failure is the same answer to a reader
        raise SystemExit(f"COULD NOT READ {path}: {e}")


def to_reference(members, ref_name):
    """Align every member to the reference -> ({name: ref-coordinate string}, insertions)."""
    from Bio.Align import PairwiseAligner
    from Bio.Seq import Seq
    al = PairwiseAligner(mode="global", match_score=2, mismatch_score=-3,
                         open_gap_score=-5, extend_gap_score=-2)
    al.end_gap_score = 0
    ref = dict(members)[ref_name]
    out, ins = {}, {}
    for name, s in members:
        best = None
        for strand, q in (("+", s), ("-", str(Seq(s).reverse_complement()))):
            a = al.align(ref, q)[0]
            if best is None or a.score > best[0].score:
                best = (a, strand, q)
        a, strand, q = best
        cols = ["-"] * len(ref)
        n_ins = 0
        (rs, qs) = a.aligned
        for (r0, r1), (q0, q1) in zip(rs, qs):
            for k in range(r1 - r0):
                cols[r0 + k] = q[q0 + k]
        n_ins = len(q) - sum(q1 - q0 for q0, q1 in qs)
        out[name] = "".join(cols)
        ins[name] = (n_ins, strand)
    return out, ins


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("family")
    ap.add_argument("--out", required=True)
    ap.add_argument("--ref", help="the member the others are aligned to, when lengths differ; "
                    "its coordinates number the logo")
    ap.add_argument("--first", type=int, help="first position drawn (1-based, inclusive)")
    ap.add_argument("--last", type=int, help="last position drawn (1-based, inclusive)")
    a = ap.parse_args()

    os.environ["MPLCONFIGDIR"] = tempfile.mkdtemp(prefix="dna-logo-")
    # the macOS system-font scan hangs with nobody logged in; bundled fonts only
    os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
    import logomaker
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    members = read(a.family)
    if len(members) < 2:
        raise SystemExit(f"{a.family}: {len(members)} sequence(s); a logo needs at least two")
    names = [n for n, _ in members]
    dup = {n for n in names if names.count(n) > 1}
    if dup:
        raise SystemExit("two sequences share a name: " + ", ".join(sorted(dup)))
    lengths = {len(s) for _, s in members}
    if a.ref and a.ref not in names:
        raise SystemExit(f"--ref {a.ref} names none of the {len(names)} sequences")
    if a.ref:
        aligned, ins = to_reference(members, a.ref)
        how = f"aligned to {a.ref} ({len(aligned[a.ref])} bp), numbered in its coordinates"
    elif len(lengths) == 1:
        aligned, ins = dict(members), {}
        how = f"all {lengths.pop()} long, taken column by column as given"
    else:
        raise SystemExit(f"the sequences are {min(lengths)}-{max(lengths)} long, so they must be "
                         "aligned first: name a reference with --ref")
    seqs = [aligned[n] for n in names]
    n = len(seqs)
    L = len(seqs[0])
    lo = max(1, a.first or 1)
    hi = min(L, a.last or L)
    if lo > hi:
        raise SystemExit(f"--first {lo} is after --last {hi} (the alignment is {L} long)")

    counts = logomaker.alignment_to_matrix(seqs, to_type="counts", characters_to_ignore=".-N")
    for b in BASES:
        if b not in counts.columns:
            counts[b] = 0
    counts = counts[list(BASES)]
    other = sorted({c for s in seqs for c in s} - set(BASES) - set("-.N"))
    if other:
        print(f"note: ambiguity codes {', '.join(other)} are not counted as bases",
              file=sys.stderr)
    info = logomaker.transform_matrix(counts, from_type="counts", to_type="information",
                                      pseudocount=0)
    present = counts.sum(axis=1)
    frac = present / n
    info = info.mul(frac, axis=0).fillna(0.0)
    info.index = range(1, L + 1)
    counts.index = range(1, L + 1)
    bits = info.sum(axis=1)
    bias = 3 / (2 * n * math.log(2))

    print(f"{n} sequences, {how}")
    if ins:
        extra = {k: v for k, v in ins.items() if v[0] or v[1] == "-"}
        for k, (m, strand) in extra.items():
            print(f"    {k}: " + ", ".join(
                x for x in ((f"{m} base(s) inserted relative to {a.ref}, left out" if m else ""),
                            ("read on the reverse strand" if strand == "-" else "")) if x))
    print(f"information per position in bits (2 = one base in every member); with {n} members "
          f"a random column still reads about {bias:.2f} bits")
    print("pos\tconsensus\tbits\tA\tC\tG\tT\tgap")
    variable = []
    for p in range(lo, hi + 1):
        row = counts.loc[p]
        tot = int(row.sum())
        cons = BASES[int(row.values.argmax())] if tot else "-"
        if tot and row.max() < tot:
            cons = cons.lower()
            variable.append(p)
        print(f"{p}\t{cons}\t{bits[p]:.2f}\t" + "\t".join(str(int(row[b])) for b in BASES)
              + f"\t{n - tot}")
    cons_str = "".join((BASES[int(counts.loc[p].values.argmax())] if counts.loc[p].sum() else "-")
                       if counts.loc[p].max() == counts.loc[p].sum() else
                       BASES[int(counts.loc[p].values.argmax())].lower()
                       for p in range(lo, hi + 1))
    print(f"consensus {lo}-{hi} (lower case where members differ): {cons_str}")
    print(f"{len(variable)} of {hi - lo + 1} positions vary: "
          + (", ".join(str(p) for p in variable) if variable else "none"))
    gapped = [p for p in range(lo, hi + 1) if counts.loc[p].sum() < n]
    if gapped:
        print(f"{len(gapped)} position(s) missing from some member (a deletion, or the end of a "
              "shorter read): " + ", ".join(str(p) for p in gapped))

    sub = info.loc[lo:hi]
    width = max(6.0, 0.32 * len(sub) + 1.5)
    fig, ax = plt.subplots(figsize=(width, 2.8))
    logo = logomaker.Logo(sub, ax=ax, color_scheme="classic", font_name="DejaVu Sans Mono")
    for p in variable:
        if lo <= p <= hi:
            logo.highlight_position(p=p, color="#fff2cc", alpha=1.0)
    ax.set_ylim(0, 2)
    ax.set_ylabel("bits")
    step = 1 if len(sub) <= 40 else 5 if len(sub) <= 200 else 20
    ax.set_xticks([p for p in sub.index if p == lo or p % step == 0])
    ax.set_title(f"{os.path.basename(a.family)}: {n} sequences"
                 + (f", in {a.ref} coordinates" if a.ref else "")
                 + "; shaded positions vary", fontsize=10, loc="left")
    logo.style_spines(visible=False)
    logo.style_spines(spines=["left", "bottom"], visible=True)
    fig.tight_layout()
    fig.savefig(a.out, dpi=150)
    plt.close(fig)
    print(a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
