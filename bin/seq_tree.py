#!/usr/bin/env python3
"""A tree built from a set of related sequences, and drawn.

A WRAPPER, written 2026-12-16. The pairwise alignment, the distance matrix, the tree and the
drawing are all Biopython (BSD-3-Clause by its dual licence, https://github.com/biopython/biopython),
pinned by the execution block in sharables/sequence/tree.json. No upstream code is copied.

    seq_tree.py <sequences.fasta|.gb|.csv|.tsv> --out <file.png>
                [--method nj|upgma] [--type dna|protein|auto] [--newick <file.nwk>]
                [--name COL] [--seq COL] [--title TEXT]

Reads FASTA, GenBank, or a table with a name column and a sequence column. Every pair is
aligned (global, with a substitution matrix for protein and a simple match/mismatch score for
DNA); the distance between two sequences is the fraction of aligned columns that differ, so a
distance of 0 is identity and 1 is no column in common.
"""
import argparse
import os
import sys

TABLE_NAME = ("name", "id", "label", "part", "member", "sample", "strain", "accession")
TABLE_SEQ = ("sequence", "seq", "dna", "protein", "bases", "residues")
DNA_LETTERS = set("ACGTUNRYSWKMBDHV-")


def read_sequences(path, a):
    """Return [(name, sequence)] from FASTA, GenBank or a table."""
    if not os.path.isfile(path):
        sys.exit(f"seq_tree: no such file: {path}")
    low = path.lower()
    if low.endswith((".csv", ".tsv", ".tab")):
        import csv
        delim = "\t" if low.endswith((".tsv", ".tab")) else ","
        with open(path, newline="", encoding="utf-8-sig") as fh:
            rows = list(csv.reader(fh, delimiter=delim))
        rows = [r for r in rows if any((c or "").strip() for c in r)]
        if len(rows) < 2:
            sys.exit(f"seq_tree: {path} has no rows under its header")
        header = rows[0]
        low_h = [h.strip().lower() for h in header]

        def pick(given, names, what):
            if given:
                if given in header:
                    return header.index(given)
                sys.exit(f"seq_tree: no column '{given}' (columns: {', '.join(header)})")
            for n in names:
                for i, h in enumerate(low_h):
                    if h == n or h.startswith(n + " ") or h.startswith(n + "("):
                        return i
            sys.exit(f"seq_tree: no {what} column found (columns: {', '.join(header)}); "
                     f"name it with --{what}")
        ni, si = pick(a.name, TABLE_NAME, "name"), pick(a.seq, TABLE_SEQ, "seq")
        out = []
        for r in rows[1:]:
            if max(ni, si) < len(r) and (r[si] or "").strip():
                out.append(((r[ni] or "").strip() or f"row{len(out) + 1}",
                            (r[si] or "").strip().upper()))
        return out

    from Bio import SeqIO
    # By the first line, not the extension: ApE saves GenBank as `.seq`, which is the commonest
    # map extension in this group's worlds, and reading one as FASTA finds no sequence at all.
    with open(path, "r", errors="replace") as fh:
        is_locus = fh.readline().startswith("LOCUS")
    fmt = "genbank" if (is_locus or low.endswith((".gb", ".gbk", ".genbank", ".ape"))) else "fasta"
    out = []
    if fmt == "genbank":
        # Through _genbank: ApE's LOCUS line makes Biopython refuse the record outright.
        from _genbank import parse_genbank
        records = parse_genbank(path)
    else:
        records = SeqIO.parse(path, fmt)
    for rec in records:
        name = rec.id or rec.name
        if fmt == "fasta":              # sp|P24205|LPXM_ECOLI -> LPXM_ECOLI, one definition
            from dna_search import short_name
            name = short_name(name)
        out.append((name, str(rec.seq).upper()))
    if not out:
        sys.exit(f"seq_tree: no sequences read from {path} (tried {fmt})")
    return out


def guess_type(seqs):
    letters = set("".join(s for _, s in seqs))
    frac = len(letters & DNA_LETTERS) / max(len(letters), 1)
    return "dna" if frac > 0.9 else "protein"


def main():
    p = argparse.ArgumentParser(description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("sequences")
    p.add_argument("--out", required=True, help="PNG to write (overwritten)")
    p.add_argument("--method", default="nj", choices=("nj", "upgma"))
    p.add_argument("--type", default="auto", choices=("auto", "dna", "protein"))
    p.add_argument("--newick", default=None, help="also write the tree as Newick here")
    p.add_argument("--name"), p.add_argument("--seq")
    p.add_argument("--title", default=None)
    a = p.parse_args()

    seqs = read_sequences(a.sequences, a)
    if len(seqs) < 3:
        sys.exit(f"seq_tree: {len(seqs)} sequence(s) read; a tree needs at least 3")

    names = [n for n, _ in seqs]
    if len(set(names)) != len(names):
        seen, fixed = {}, []
        for n in names:
            seen[n] = seen.get(n, 0) + 1
            fixed.append(n if seen[n] == 1 else f"{n}#{seen[n]}")
        print(f"{len(names) - len(set(names))} duplicate name(s) made unique with #2, #3")
        names = fixed

    kind = guess_type(seqs) if a.type == "auto" else a.type
    print(f"{len(seqs)} sequences, {kind}, lengths "
          f"{min(len(s) for _, s in seqs)}-{max(len(s) for _, s in seqs)}; "
          f"distances from all {len(seqs) * (len(seqs) - 1) // 2} pairwise alignments")

    from Bio import Align, Phylo
    from Bio.Phylo.TreeConstruction import DistanceMatrix, DistanceTreeConstructor

    aligner = Align.PairwiseAligner()
    aligner.mode = "global"
    if kind == "protein":
        from Bio.Align import substitution_matrices
        aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
        aligner.open_gap_score, aligner.extend_gap_score = -11, -1
    else:
        aligner.match_score, aligner.mismatch_score = 1, -1
        aligner.open_gap_score, aligner.extend_gap_score = -5, -0.5

    matrix, identicals, saturated = [], [], []
    for i in range(len(seqs)):
        row = []
        for j in range(i + 1):
            if i == j:
                row.append(0.0)
                continue
            al = aligner.align(seqs[i][1], seqs[j][1])[0]
            top, bottom = str(al[0]), str(al[1])
            cols = len(top)
            same = sum(1 for x, y in zip(top, bottom) if x == y and x != "-")
            d = 1.0 - same / cols if cols else 1.0
            if d == 0.0:
                identicals.append((names[i], names[j]))
            if d > (0.55 if kind == "dna" else 0.80):
                saturated.append((names[i], names[j], d))
            row.append(d)
        matrix.append(row)

    dm = DistanceMatrix(names=list(names), matrix=matrix)
    tree = getattr(DistanceTreeConstructor(), a.method)(dm)
    tree.ladderize()
    for clade in tree.find_clades():
        if clade.name and clade.name.startswith("Inner"):
            clade.name = None                      # unlabelled internal nodes draw cleaner

    closest = min(((matrix[i][j], names[i], names[j])
                   for i in range(len(seqs)) for j in range(i)), default=None)
    farthest = max(((matrix[i][j], names[i], names[j])
                    for i in range(len(seqs)) for j in range(i)), default=None)
    if closest:
        print(f"closest pair {closest[1]} and {closest[2]}: {closest[0] * 100:.1f}% of aligned "
              f"columns differ")
        print(f"farthest pair {farthest[1]} and {farthest[2]}: {farthest[0] * 100:.1f}% differ")
    for x, y in identicals:
        print(f"IDENTICAL - {x} and {y} differ at no aligned column; the tree cannot separate them")
    if saturated:
        floor = "55%" if kind == "dna" else "80%"
        print(f"UNRELATED-LEVEL DISTANCES - {len(saturated)} pair(s) differ at more than {floor} "
              f"of aligned columns, which is about where two sequences with no relationship land; "
              f"a tree is still drawn, but those branch lengths carry little:")
        for x, y, d in saturated[:8]:
            print(f"    {x} and {y}: {d * 100:.1f}% differ")

    newick = None
    if a.newick:
        from io import StringIO
        buf = StringIO()
        Phylo.write(tree, buf, "newick")
        newick = buf.getvalue().strip()
        with open(os.path.abspath(a.newick), "w") as fh:
            fh.write(newick + "\n")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7.5, 0.5 * len(seqs) + 1.6))
    Phylo.draw(tree, axes=ax, do_show=False,
               label_func=lambda c: c.name if c.name else "")
    ax.set_title(a.title or f"{os.path.basename(a.sequences)} ({a.method.upper()}, "
                            f"{kind}, distance = fraction of aligned columns differing)",
                 fontsize=9)
    ax.set_xlabel("distance")
    ax.set_ylabel("")
    ax.set_yticks([])
    lo, hi = ax.get_xlim()
    ax.set_xlim(lo, hi + 0.35 * (hi - lo))      # room for the longest label
    fig.tight_layout()
    out = os.path.abspath(a.out)
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    fig.savefig(out, dpi=150)
    plt.close(fig)
    if newick:
        print(os.path.abspath(a.newick))
    print(out)


if __name__ == "__main__":
    main()
