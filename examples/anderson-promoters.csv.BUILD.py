#!/usr/bin/env python3
"""Build examples/anderson-promoters.csv from the two sources it cites. Run from the repo root.

    python3 examples/anderson-promoters.csv.BUILD.py

The SEQUENCES are not retyped here: they are read from examples/anderson-promoters.fasta, which
holds the iGEM Registry API's own records (see its .LICENSE). The ACTIVITIES are the only values
typed in, transcribed from the Registry's Anderson promoter collection catalog page,
https://parts.igem.org/Promoters/Catalog/Anderson, column "Measured Strength b", fetched
2026-12-09. The page's footnote b: "The relative strengths of these promoters were measured by
Chris Anderson and the 2006 Berkeley iGEM team." Its Measured strengths section: "Reported
activities of the promoters are given as the relative fluorescence of these plasmids in strain
TG1 grown in LB media to saturation."

BBa_J23119 carries "n/a" on that page, not a number, and is written here as an empty cell: not
measured is not zero (BBa_J23112 IS 0.00). The script refuses if the catalog sequence does not
match the FASTA record, so a retyped activity can never ride along with a sequence that drifted.
"""
import csv
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))

# transcribed from the catalog page's table: identifier -> (sequence as the page shows it,
# "Measured Strength b" exactly as written). Kept beside the activity so the check below is real.
CATALOG = {
    "BBa_J23100": ("ttgacggctagctcagtcctaggtacagtgctagc", "1"),
    "BBa_J23101": ("tttacagctagctcagtcctaggtattatgctagc", "0.70"),
    "BBa_J23102": ("ttgacagctagctcagtcctaggtactgtgctagc", "0.86"),
    "BBa_J23103": ("ctgatagctagctcagtcctagggattatgctagc", "0.01"),
    "BBa_J23104": ("ttgacagctagctcagtcctaggtattgtgctagc", "0.72"),
    "BBa_J23105": ("tttacggctagctcagtcctaggtactatgctagc", "0.24"),
    "BBa_J23106": ("tttacggctagctcagtcctaggtatagtgctagc", "0.47"),
    "BBa_J23107": ("tttacggctagctcagccctaggtattatgctagc", "0.36"),
    "BBa_J23108": ("ctgacagctagctcagtcctaggtataatgctagc", "0.51"),
    "BBa_J23109": ("tttacagctagctcagtcctagggactgtgctagc", "0.04"),
    "BBa_J23110": ("tttacggctagctcagtcctaggtacaatgctagc", "0.33"),
    "BBa_J23111": ("ttgacggctagctcagtcctaggtatagtgctagc", "0.58"),
    "BBa_J23112": ("ctgatagctagctcagtcctagggattatgctagc", "0.00"),
    "BBa_J23113": ("ctgatggctagctcagtcctagggattatgctagc", "0.01"),
    "BBa_J23114": ("tttatggctagctcagtcctaggtacaatgctagc", "0.10"),
    "BBa_J23115": ("tttatagctagctcagcccttggtacaatgctagc", "0.15"),
    "BBa_J23116": ("ttgacagctagctcagtcctagggactatgctagc", "0.16"),
    "BBa_J23117": ("ttgacagctagctcagtcctagggattgtgctagc", "0.06"),
    "BBa_J23118": ("ttgacggctagctcagtcctaggtattgtgctagc", "0.56"),
    "BBa_J23119": ("ttgacagctagctcagtcctaggtataatgctagc", "n/a"),
}


def fasta(path):
    out, name = {}, None
    with open(path) as fh:
        for line in fh:
            if line.startswith(">"):
                name = line[1:].split()[0]
                out[name] = ""
            elif name:
                out[name] += line.strip()
    return out


def main():
    seqs = fasta(os.path.join(HERE, "anderson-promoters.fasta"))
    if set(seqs) != set(CATALOG):
        sys.exit("FASTA and catalog table hold different parts: %s" % (set(seqs) ^ set(CATALOG)))
    rows = []
    for name in sorted(seqs):
        page_seq, strength = CATALOG[name]
        if page_seq.upper() != seqs[name].upper():
            sys.exit("%s: catalog sequence does not match the FASTA record" % name)
        rows.append({"name": name,
                     "sequence": seqs[name].upper(),
                     "activity": "" if strength == "n/a" else strength})
    out = os.path.join(HERE, "anderson-promoters.csv")
    with open(out, "w", newline="") as fh:
        w = csv.DictWriter(fh, ["name", "sequence", "activity"])
        w.writeheader()
        w.writerows(rows)

    # the datum record holds the same rows as JSON; written from here so the two cannot drift
    record = os.path.join(os.path.dirname(HERE), "sharables/dna/anderson-promoters.json")
    with open(record) as fh:
        datum = json.load(fh)
    datum["data"]["rows"] = [{"name": r["name"], "sequence": r["sequence"],
                              "activity": None if r["activity"] == "" else float(r["activity"])}
                             for r in rows]
    with open(record, "w") as fh:
        json.dump(datum, fh, indent=2)
        fh.write("\n")
    print("%d row(s) -> %s and %s" % (len(rows), out, record))


if __name__ == "__main__":
    main()
