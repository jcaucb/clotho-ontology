#!/usr/bin/env python3
"""Cut dna.codons's worked example out of the public GenBank record beside it.

    python3 examples/lycopene-crt-genes.BUILD.py      (writes lycopene-crt-genes.fasta)

examples/pantoea-crt-cluster.gb is GenBank M87280.1, the Pantoea agglomerans carotenoid
biosynthesis cluster, fetched unchanged from NCBI. Its five complete, named coding sequences are
cut out here: crtE, crtX, crtY, crtB and crtZ — the genes a carotenoid pathway puts into E.
coli, which is why their codon usage is worth scoring against an E. coli host.

crtI (phytoene desaturase) is deliberately left out, although crtE + crtB + crtI is exactly the
lycopene pathway: its CDS is partial in this record (7956..>9414), so it is not a whole gene and
must not be scored as one.

Every CDS is checked here rather than taken on trust: Biopython translates it as a coding
sequence (cds=True), which requires a whole number of codons, a bacterial start codon, a
terminal stop and no internal stop. crtY starts GTG, which is a start codon in table 11 and
translates as M in that mode.
"""
import os

from Bio import SeqIO

HERE = os.path.dirname(os.path.abspath(__file__))
WANTED = ["crtE", "crtX", "crtY", "crtB", "crtZ"]

rec = SeqIO.read(os.path.join(HERE, "pantoea-crt-cluster.gb"), "genbank")
out = []
for feat in rec.features:
    if feat.type != "CDS":
        continue
    gene = (feat.qualifiers.get("gene") or [""])[0]
    if gene not in WANTED:
        continue
    if "<" in str(feat.location) or ">" in str(feat.location):
        continue                                   # partial CDS: not a whole gene
    seq = feat.extract(rec.seq)
    prot = seq.translate(table=11, cds=True)       # raises unless it is a whole, clean CDS
    assert prot.startswith("M") and "*" not in prot, gene
    product = (feat.qualifiers.get("product") or [""])[0]
    out.append(f">{gene} {product} [Pantoea agglomerans, GenBank M87280.1 "
               f"{int(feat.location.start) + 1}..{int(feat.location.end)}]\n{seq}\n")

assert len(out) == len(WANTED), [o.split()[0] for o in out]
path = os.path.join(HERE, "lycopene-crt-genes.fasta")
with open(path, "w") as fh:
    fh.write("".join(out))
print(path, len(out), "coding sequences")
