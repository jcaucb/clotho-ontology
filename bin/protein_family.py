#!/usr/bin/env python3
"""Align a family of related protein sequences to one of them and draw their conservation.

Homologues of one enzyme, or the mutants of a design, stacked under a reference with every
residue that differs from it coloured by what kind of residue it is, so which positions the
family NEVER varies -- and which ones a design actually changed -- can be seen rather than
inferred. Built 2026-12-24 as the protein half of `dna/family`: the alignment, the difference
naming, the reading and the drawing are dna_family.py's own functions, imported, not copied
(the one-definition rule needs 44 and 51 were raised by). Only three things are alphabet
specific and all three are parameters there: the aligner (BLOSUM62 here, match/mismatch for
DNA), the both-strands choice (a peptide has one strand) and the per-column summary -- a DNA
family gets an IUPAC consensus a degenerate oligo could carry, which is meaningless for
protein, so a protein family gets a conservation row instead.

    protein_family.py <file> [<file> ...] --out <file.png> [--ref NAME] [--wrap N]
                      [--max-differences N]

A file is FASTA (several records), GenBank or a table. The reference is the first sequence read
unless --ref names one.

Where this differs from the DNA capability, and why: a DNA library's members differ at a
handful of positions, so `dna/family` lists every VARIED column. Homologues differ at most
columns, so listing those would be hundreds of lines saying nothing; this lists the CONSERVED
columns instead, which is the question actually asked of a protein family.
"""
import argparse
import os
import sys
from collections import Counter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dna_family  # noqa: E402  the alignment, difference naming, reader and figure

# The 20 residues plus selenocysteine and pyrrolysine. B (N/D), Z (Q/E), J (I/L) and X are
# ambiguity codes: reported as 'X at 7', never as a substitution, the same rule dna_family
# applies to N in DNA.
DEFINITE = "ACDEFGHIKLMNPQRSTVWYUO"

# Clustal's own groups, which is what the * : . row means wherever anybody has seen one before.
STRONG = ("STA", "NEQK", "NHQK", "NDEQ", "QHRK", "MILV", "MILF", "HY", "FYW")
WEAK = ("CSA", "ATV", "SAG", "STNK", "STPA", "SGND", "SNDEQK", "NDEQHK", "NEQHRK", "FVLIM", "HFY")

CLASSES = {
    "AVLIM": "#8fbce6",     # aliphatic
    "FWY": "#b7a3dd",       # aromatic
    "STNQ": "#8fd3b0",      # polar
    "DE": "#ec8f8f",        # acidic
    "KRH": "#f0c674",       # basic
    "GP": "#d7a3c9",        # the two that break a chain's shape
    "C": "#eba07f",         # the one that bonds
}
RESIDUE_COLOURS = {r: c for group, c in CLASSES.items() for r in group}


def conservation(rows):
    """Clustal's row: '*' every member identical, ':' strongly similar, '.' weakly, ' ' not."""
    out = []
    for col in zip(*rows):
        seen = set(col)
        if "-" in seen or not seen:
            out.append(" ")
        elif len(seen) == 1:
            out.append("*")
        elif any(seen <= set(g) for g in STRONG):
            out.append(":")
        elif any(seen <= set(g) for g in WEAK):
            out.append(".")
        else:
            out.append(" ")
    return "".join(out)


def runs(positions):
    """[3,4,5,9] -> ['3-5', '9'], so a conserved stretch reads as one."""
    out, start, prev = [], None, None
    for p in positions + [None]:
        if prev is not None and p == prev + 1:
            prev = p
            continue
        if start is not None:
            out.append(f"{start}" if start == prev else f"{start}-{prev}")
        start = prev = p
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("files", nargs="+")
    ap.add_argument("--out", required=True, help="the PNG to write (overwritten)")
    ap.add_argument("--ref", help="the reference sequence's name; default the first read")
    ap.add_argument("--wrap", type=int, default=60, help="columns per row of the figure")
    ap.add_argument("--max-differences", type=int, default=20,
                    help="per member, how many differences to name; 0 for all")
    a = ap.parse_args()

    names, seqs, raw, ref_i = dna_family.read_family(a.files, a.ref, prog="protein_family")

    # A family given as an aligned FASTA is drawn as it was aligned, never realigned.
    prealigned = (len(raw) == len(seqs) and any("-" in s for s in raw)
                  and len({len(s) for s in raw}) == 1)
    if prealigned:
        rows = raw
        ref_col_of = dna_family.anchor(rows, ref_i)
    else:
        seqs = [x.replace("-", "") for x in seqs]
        rows, ref_col_of, _strands = dna_family.build(names, seqs, ref_i, kind="protein")

    ref_len = len(seqs[ref_i].replace("-", ""))
    ref_row = rows[ref_i]
    ncol = len(ref_row)
    varied = [c for c in range(ncol) if len({r[c] for r in rows}) > 1]
    cons = conservation(rows)

    how = "taken as aligned" if prealigned else "aligned pairwise to it (BLOSUM62)"
    print(f"{len(rows)} sequence(s); reference {names[ref_i]} "
          f"({ref_len} aa), {how}; {ncol} column(s), {len(varied)} varied")
    identical = [c for c in range(ncol) if cons[c] == "*"]
    print(f"conservation: {len(identical)} column(s) identical in every member, "
          f"{cons.count(':')} strongly similar, {cons.count('.')} weakly similar")

    kept = [ref_col_of[c] for c in identical if ref_col_of[c] is not None]
    shown = runs(kept)
    print("invariant positions (reference coordinates): "
          + (", ".join(shown[:40]) + (f", and {len(shown) - 40} more" if len(shown) > 40 else "")
             if shown else "none"))

    # The reference over its conservation row, Clustal's own layout, so a conserved block is
    # visible as a block rather than as a list of numbers.
    print("alignment (reference over * identical, : strongly similar, . weakly similar):")
    for start in range(0, ncol, a.wrap):
        pos = next((ref_col_of[c] for c in range(start, min(start + a.wrap, ncol))
                    if ref_col_of[c] is not None), None)
        print(f"  {pos or '':>5}  {ref_row[start:start + a.wrap]}")
        print(f"  {'':>5}  {cons[start:start + a.wrap]}")

    w = max(len(n) for n in names)
    for k, (name, row) in enumerate(zip(names, rows)):
        if k == ref_i:
            print(f"{name:<{w}}  reference")
            continue
        diffs = dna_family.differences(row, ref_row, ref_col_of, definite=DEFINITE)
        same = sum(1 for c in range(ncol) if row[c] == ref_row[c] and row[c] != "-")
        head = f"{name:<{w}}  {100 * same / ref_len:.1f}% identical ({same}/{ref_len})  "
        if not diffs:
            print(head + "same")
        elif a.max_differences and len(diffs) > a.max_differences:
            print(head + f"{len(diffs)} differences, first {a.max_differences}: "
                  + " ".join(diffs[:a.max_differences]))
        else:
            print(head + " ".join(diffs))

    # The figure marks the INVARIANT columns, not the varied ones dna/family marks: homologues
    # vary at most columns (305 of 345 in the worked example), so marking those marks almost
    # everything and says nothing. The 40 that never vary are the ones worth a glance.
    dna_family.draw(a.out, names, rows, ref_i, identical, a.wrap, colours=RESIDUE_COLOURS)
    print(a.out)


if __name__ == "__main__":
    main()
