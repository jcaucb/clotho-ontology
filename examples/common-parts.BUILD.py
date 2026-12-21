#!/usr/bin/env python3
"""Rebuild dna/annotate's worked example from the public GenBank records beside it.

    python3 examples/common-parts.BUILD.py     (writes common-parts.txt, puc19-is1-clone.fasta)

WHY THESE TWO FILES. The need behind dna/annotate is that 693 of the 1,619 map-extension files
across the mounted worlds are raw sequence text with no annotation at all, while the parts that
would annotate them are sitting in a feature library the lab already keeps. The example has to
be that situation and nothing else: a BARE sequence, and a LIBRARY of known parts.

  common-parts.txt       a parts library in ApE's own format -- headerless, tab separated,
                         `name <tab> sequence <tab> type` -- which is the format the lab's real
                         libraries are in (cloning-tutorials/sequences/Default_Features.txt,
                         633 parts; Pimar/feature_libs/Features). Built here from the ANNOTATED
                         FEATURES of two public GenBank records already in this directory, so
                         every part is a real published sequence and nothing is invented:
                         map-library/pUC19-annotated.gb (L09137.2, Yanisch-Perron, Vieira
                         & Messing, Gene 33:103-119, 1985: bla, lacZ-alpha and the pMB1 origin)
                         and ecoli-is1-region.gb (U00096, E. coli K-12 MG1655: the IS1 genes
                         insA1 and insB1, and its neighbours).

  puc19-is1-clone.fasta  the sequence of puc19-is1-clone.gb with EVERY annotation stripped --
                         the same molecule as a raw FASTA, which is what a sequencing facility
                         hands back. The right answer is therefore known exactly: whatever the
                         .gb says is there.

The example is honest about what it proves because the parts come from the parents and the
query is the product. That is the real case -- you annotate a new construct against the parts
you built it from -- and it is checkable, which invented data never is.
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "bin"))

from Bio.Seq import Seq                                                  # noqa: E402

import _genbank                                                          # noqa: E402

WANTED = {"CDS", "rep_origin", "promoter", "terminator", "mobile_element", "misc_feature"}


def parts_from(path):
    out = []
    for rec in _genbank.parse_genbank(path):
        seq = str(rec.seq).upper()
        for f in rec.features:
            if f.type not in WANTED or f.location is None:
                continue
            name = (f.qualifiers.get("gene") or f.qualifiers.get("label")
                    or f.qualifiers.get("product") or [""])[0]
            if not name:
                continue
            sub = seq[int(f.location.start):int(f.location.end)]
            if f.location.strand == -1:
                sub = str(Seq(sub).reverse_complement())
            if len(sub) < 20:
                continue
            out.append((name, sub, f.type))
    return out


def main():
    parts, seen = [], set()
    for src in (os.path.join("map-library", "pUC19-annotated.gb"), "ecoli-is1-region.gb"):
        for name, seq, kind in parts_from(os.path.join(HERE, src)):
            if (name, seq) in seen:
                continue
            seen.add((name, seq))
            parts.append((name, seq, kind))

    lib = os.path.join(HERE, "common-parts.txt")
    with open(lib, "w") as fh:
        for name, seq, kind in parts:
            fh.write("%s\t%s\t%s\tcyan\tcyan\t0\t0\n" % (name, seq.lower(), kind))
    print("wrote %s: %d part(s)" % (lib, len(parts)))

    clone = _genbank.parse_genbank(os.path.join(HERE, "puc19-is1-clone.gb"))[0]
    fa = os.path.join(HERE, "puc19-is1-clone.fasta")
    seq = str(clone.seq).upper()
    with open(fa, "w") as fh:
        fh.write(">pUC19-IS1 sequence only, every annotation stripped\n")
        for i in range(0, len(seq), 70):
            fh.write(seq[i:i + 70] + "\n")
    print("wrote %s: %d bp, %d feature(s) dropped"
          % (fa, len(seq), len(clone.features)))

    # The point of the example, checked rather than asserted: the parts really are findable in
    # the product, on one strand or the other.
    rc = seq.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    found = sum(1 for _n, s, _k in parts if s.upper() in seq or s.upper() in rc)
    print("check: %d of %d part(s) occur exactly in the clone" % (found, len(parts)))


if __name__ == "__main__":
    main()
