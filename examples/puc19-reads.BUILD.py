#!/usr/bin/env python3
"""Rebuild ab1.map's worked example from the two public GenBank records beside it.

    python3 examples/puc19-reads.BUILD.py      (writes puc19-annotated.gb and puc19-reads.fasta)

puc19-annotated.gb is puc19.gb (GenBank L09137.2) with three features added, each checked here
against the sequence rather than taken on trust: bla and lacZ-alpha by translating to a start
and a stop, and the multiple cloning site from its EcoRI and HindIII sites.

puc19-reads.fasta is SYNTHETIC: three reads cut from that map, standing for the shapes a real
Sanger run takes, not reads from any instrument.
"""
import os

from Bio import SeqIO
from Bio.SeqFeature import FeatureLocation, SeqFeature

HERE = os.path.dirname(os.path.abspath(__file__))
COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


rec = SeqIO.read(os.path.join(HERE, "puc19.gb"), "genbank")
seq = str(rec.seq).upper()

bla = rec.seq[1625:2486].reverse_complement().translate()
assert bla.startswith("M") and bla.endswith("*") and "*" not in bla[:-1], "bla"
lacz = rec.seq[145:469].reverse_complement().translate()
assert lacz.startswith("M") and lacz.endswith("*") and "*" not in lacz[:-1], "lacZ-alpha"
hind, eco = seq.index("AAGCTT"), seq.index("GAATTC")
lo, hi = min(hind, eco), max(hind, eco) + 6
assert hi - lo < 80, "one MCS"
rec.features += [
    SeqFeature(FeatureLocation(1625, 2486, strand=-1), type="CDS",
               qualifiers={"gene": ["bla"], "product": ["beta-lactamase"]}),
    SeqFeature(FeatureLocation(145, 469, strand=-1), type="CDS",
               qualifiers={"gene": ["lacZ-alpha"]}),
    SeqFeature(FeatureLocation(lo, hi, strand=1), type="misc_feature",
               qualifiers={"label": ["MCS"], "note": ["EcoRI to HindIII"]}),
]
SeqIO.write(rec, os.path.join(HERE, "puc19-annotated.gb"), "genbank")

# 1-based positions on pUC19; one substitution in bla that both reads covering it carry
SUB = 2000
alt = {"A": "C", "C": "A", "G": "T", "T": "G"}[seq[SUB - 1]]
mutant = seq[:SUB - 1] + alt + seq[SUB:]

is1 = SeqIO.read(os.path.join(HERE, "ecoli-is1-region.gb"), "genbank")
is1_start = str(is1.seq[796:1000]).upper()  # the first 204 bp of IS1A

reads = {
    # forward over bla, carrying the substitution
    "fwd-bla": mutant[1599:2500],
    # reverse from past bla's start back to 1800, then on into IS1: a read that leaves its map
    "rev-into-is1": rc(is1_start + mutant[1799:2650]),
    # forward across the origin into lacZ-alpha and the MCS: a circular map read as one
    "fwd-origin": mutant[2399:] + mutant[:500],
}
with open(os.path.join(HERE, "puc19-reads.fasta"), "w") as fh:
    for name, s in reads.items():
        fh.write(f">{name}\n")
        for i in range(0, len(s), 70):
            fh.write(s[i:i + 70] + "\n")
print(f"substitution {seq[SUB - 1]}{SUB}{alt}; MCS {lo + 1}..{hi}")
