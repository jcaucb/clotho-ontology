#!/usr/bin/env python3
"""Rebuild oligo/sequencing-primers' worked example from the two public GenBank records beside it.

    python3 examples/puc19-is1-clone.BUILD.py      (writes puc19-is1-clone.gb, stock-primers.txt)

THE PRODUCT IS CONSTRUCTED, FROM REAL PUBLIC SEQUENCE. Both parents are public-domain GenBank
records already in examples/: puc19.gb (L09137.2, Yanisch-Perron, Vieira & Messing 1985) and
ecoli-is1-region.gb (U00096, E. coli K-12 MG1655). The product is what you would hold after two
ordinary bench operations on them, done here in software:

  1. the IS1 element (the mobile_element feature of the MG1655 record, 768 bp) dropped into
     pUC19's unique EcoRI site in the multiple cloning site -- the shape of any insert cloned
     into a vector, and the shape that actually bit this group: need 17's pBET9 sweep called a
     650 bp block "unmatched" when it was a complete IS1;
  2. one SILENT third-base change in bla, 1.9 kb away on the other side of the plasmid, standing
     for the sort of incidental difference a product carries away from its parent.

Two differences far apart is the point of the example: no single primer reads both, so the tool
has to pick two, and that is checked below rather than asserted in prose.

stock-primers.txt is the freezer: eleven primers any molecular biology lab owns, by their
published names and sequences. Eight bind pUC19 once; T7, T3 and SP6 do not bind it at all,
which is left in deliberately so the example shows a stock oligo being ruled out.
"""
import os

from Bio import SeqIO
from Bio.Seq import Seq
from Bio.SeqFeature import FeatureLocation, SeqFeature

HERE = os.path.dirname(os.path.abspath(__file__))

# Published sequencing primers. Names and sequences are decades-old common knowledge, sold by
# every oligo house; each is checked against pUC19 below rather than trusted.
STOCK = [
    ("M13F-20", "GTAAAACGACGGCCAGT"),
    ("M13F-40", "GTTTTCCCAGTCACGAC"),
    ("M13R", "CAGGAAACAGCTATGAC"),
    ("M13R-48", "AGCGGATAACAATTTCACACAGG"),
    ("pBRforEco", "GGGAAACGCCTGGTATCTTT"),
    ("pBRrevBam", "ATCGGTGCGGGCCTCTTC"),
    ("AmpR-promoter", "CTGACGCTCAGTGGAACGAA"),
    ("pUC-ori-F", "GGGTCGGAACAGGAGAGCGC"),
    ("T7", "TAATACGACTCACTATAGGG"),
    ("T3", "ATTAACCCTCACTAAAGGGA"),
    ("SP6", "ATTTAGGTGACACTATAG"),
]

COMP = str.maketrans("ACGT", "TGCA")


def rc(s):
    return s.translate(COMP)[::-1]


vec = SeqIO.read(os.path.join(HERE, "puc19.gb"), "genbank")
don = SeqIO.read(os.path.join(HERE, "ecoli-is1-region.gb"), "genbank")
vseq = str(vec.seq).upper()

# --- the insert: the annotated IS1 of the MG1655 record, taken by its own feature ---------
mob = [f for f in don.features if f.type == "mobile_element"]
assert len(mob) == 1, "expected exactly one mobile_element in the MG1655 record"
is1 = str(don.seq[int(mob[0].location.start):int(mob[0].location.end)]).upper()
assert len(is1) == 768, "IS1 should be 768 bp, got %d" % len(is1)

# --- cut the vector at its unique EcoRI site -----------------------------------------------
site = "GAATTC"
assert vseq.count(site) == 1, "EcoRI must cut pUC19 exactly once, cuts %d" % vseq.count(site)
assert is1.count(site) == 0, "the insert must carry no EcoRI site"
cut = vseq.index(site) + 1                      # G^AATTC
product = vseq[:cut] + is1 + vseq[cut:]
assert len(product) == len(vseq) + len(is1)

# --- one silent change in bla ---------------------------------------------------------------
# bla runs 1626..2486 on the minus strand of pUC19 (checked by translating it).
bla_lo, bla_hi = 1625, 2486
bla_aa = str(Seq(vseq[bla_lo:bla_hi]).reverse_complement().translate())
assert bla_aa.startswith("M") and bla_aa.endswith("*") and "*" not in bla_aa[:-1], "bla"

shift = len(is1)                                # bla sits after the insertion point

# Where can the stock actually read? The silent change is placed somewhere a primer in the
# freezer reaches, because that is what anybody marking a construct would do -- and because an
# example whose every answer is "order a new primer" demonstrates nothing. The insert, which was
# NOT placed for convenience, is what shows the tool saying no.
LO, HI = 120, 560                               # comfortably inside the tool's default 50-700 window
readable = set()
for name, seq in STOCK:
    for pat, strand in ((seq, 1), (rc(seq), -1)):
        if product.count(pat) != 1:
            continue
        i = product.index(pat)
        tp = i + len(pat) - 1 if strand == 1 else i
        rng = range(tp + LO, tp + HI + 1) if strand == 1 else range(tp - HI, tp - LO + 1)
        readable |= {p % len(product) for p in rng}
assert readable, "no stock primer reads anything on the product"

target = None
for codon_i in range(40, 260):                  # solidly inside the gene, both halves tried
    pos = bla_hi - 1 - (codon_i * 3 + 2)        # third base of the codon, plus-strand index
    if pos + shift not in readable:
        continue
    old = product[pos + shift]
    for new in "ACGT":
        if new == old:
            continue
        trial = product[:pos + shift] + new + product[pos + shift + 1:]
        aa = str(Seq(trial[bla_lo + shift:bla_hi + shift]).reverse_complement().translate())
        if aa == bla_aa:
            target, product = (pos + shift, old, new), trial
            break
    if target:
        break
assert target, "no silent third-base change found in bla inside a stock primer's read"
# the change must not land inside a primer's own binding site, which would stop it priming
for name, seq in STOCK:
    for pat in (seq, rc(seq)):
        i = product.find(pat)
        assert not (i != -1 and i <= target[0] < i + len(pat)), \
            "the bla change landed inside %s's binding site" % name
aa_after = str(Seq(product[bla_lo + shift:bla_hi + shift]).reverse_complement().translate())
assert aa_after == bla_aa, "the bla change was not silent after all"

# --- the two differences really are the only two, and really are far apart ------------------
plain = vseq
rebuilt = product[:cut] + product[cut + len(is1):]
mismatches = [i for i, (a, b) in enumerate(zip(plain, rebuilt)) if a != b]
assert len(mismatches) == 1, "expected exactly one point change outside the insert, got %d" % len(mismatches)
assert abs(mismatches[0] - cut) > 1200, "the point change must be far from the insert to need a second primer"

rec = vec[:0]
rec.seq = Seq(product)
rec.id = rec.name = "pUC19-IS1"
rec.description = "pUC19 with IS1 cloned into the EcoRI site and one silent change in bla"
rec.annotations = {"molecule_type": "DNA", "topology": "circular",
                   "organism": "Cloning vector", "date": "17-DEC-2026"}
rec.features = [
    SeqFeature(FeatureLocation(cut, cut + len(is1), strand=1), type="mobile_element",
               qualifiers={"label": ["IS1"], "note": ["from E. coli K-12 MG1655, U00096"]}),
    SeqFeature(FeatureLocation(bla_lo + shift, bla_hi + shift, strand=-1), type="CDS",
               qualifiers={"gene": ["bla"], "product": ["beta-lactamase"],
                           "note": ["one silent third-base change vs pUC19"]}),
]
out_gb = os.path.join(HERE, "puc19-is1-clone.gb")
SeqIO.write(rec, out_gb, "genbank")

# --- the stock file, every primer checked against the vector --------------------------------
lines = ["# Published sequencing primers, as any lab holds them. name<TAB>sequence",
         "# Checked against pUC19 by examples/puc19-is1-clone.BUILD.py: 8 bind once, 3 not at all."]
for name, seq in STOCK:
    n = vseq.count(seq) + vseq.count(rc(seq))
    assert n <= 1, "%s binds pUC19 %d times; the example assumes 0 or 1" % (name, n)
    lines.append("%s\t%s" % (name, seq))
binders = sum(1 for n, s in STOCK if vseq.count(s) + vseq.count(rc(s)) == 1)
assert binders == 8, "expected 8 of the 11 stock primers to bind pUC19, got %d" % binders
out_txt = os.path.join(HERE, "stock-primers.txt")
open(out_txt, "w").write("\n".join(lines) + "\n")

print("%s  %d bp circular (pUC19 %d + IS1 %d), silent bla change at %d (%s->%s)"
      % (os.path.basename(out_gb), len(product), len(vseq), len(is1),
         target[0] + 1, target[1], target[2]))
print("%s  %d primers, %d of them binding pUC19 once" % (os.path.basename(out_txt), len(STOCK), binders))
