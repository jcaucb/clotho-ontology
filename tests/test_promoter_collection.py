"""Run: python3 tests/test_promoter_collection.py

The Anderson promoter collection datum (sharables/dna/anderson-promoters.json and the CSV it
points at), and dna.family reading that CSV as a family of sequences.
"""
import csv
import json
import os
import subprocess
import sys
import tempfile

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))

datum = json.load(open(os.path.join(ROOT, "sharables/dna/anderson-promoters.json")))
schema = json.load(open(os.path.join(ROOT, "sharables/dna/promoter-collection.json")))
assert datum["type"] == "datum" and schema["type"] == "schema"
assert datum["conforms"] == schema["id"]

csv_path = os.path.join(ROOT, datum["path"])
rows = list(csv.DictReader(open(csv_path)))
assert [f for f in rows[0]] == ["name", "sequence", "activity"], rows[0]
assert len(rows) == 20, len(rows)
by = {r["name"]: r for r in rows}
assert by["BBa_J23100"]["activity"] == "1", by["BBa_J23100"]          # the reference, by definition
assert by["BBa_J23112"]["activity"] == "0.00"                          # measured zero
assert by["BBa_J23119"]["activity"] == ""                              # n/a on the page: NOT zero
assert by["BBa_J23103"]["sequence"] == by["BBa_J23112"]["sequence"]    # the twins, said in notes
assert "J23112" in datum["notes"] and "J23103" in datum["notes"]
assert all(set(r["sequence"]) <= set("ACGT") and len(r["sequence"]) == 35 for r in rows)

# the sequences are the FASTA's, not a second hand-typed copy
fa, name = {}, None
for line in open(os.path.join(ROOT, "examples/anderson-promoters.fasta")):
    if line.startswith(">"):
        name = line[1:].split()[0]
        fa[name] = ""
    else:
        fa[name] += line.strip()
assert {n: r["sequence"] for n, r in by.items()} == fa

# every value's source is cited, and the citation names the page the activities came from
lic = open(csv_path + ".LICENSE").read()
assert "parts.igem.org/Promoters/Catalog/Anderson" in lic and "TG1" in lic

# the reader dna.family and dna.search share takes the CSV as a family of sequences. (The
# drawing itself needs matplotlib, which only the runner's pinned environment has, so the
# example is what exercises the whole program; this is the part that can run anywhere.)
sys.path.insert(0, os.path.join(ROOT, "bin"))
import dna_search  # noqa: E402

read = dna_search.read_sequences(csv_path)
assert len(read) == 20, read
assert {n for n, _, _, _ in read} == set(by)
assert dict((n, s) for n, _, s, _ in read) == fa
assert "activity=0.00" in dict((n, d) for n, d, _, _ in read)["BBa_J23112"]
assert dna_search.read_sequences(os.path.join(ROOT, "examples/plate-reads.csv")) == []

example = json.load(open(os.path.join(ROOT, "sharables/dna/family.json")))["examples"][0]
assert any(a.endswith("anderson-promoters.csv") for a in example["input"]), example["input"]

print("PASS anderson promoter collection")
