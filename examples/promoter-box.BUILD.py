#!/usr/bin/env python3
"""Build inventory.box-map's worked example: a freezer box of the Anderson promoter collection.

    python3 examples/promoter-box.BUILD.py          (writes promoter-box.tsv)

The box is NOT anybody's freezer. The tube NAMES are public: BBa_J23100 through BBa_J23119, the
Anderson constitutive promoter family, the same parts examples/anderson-promoters.fasta holds
(see its LICENSE). The arrangement is made up here, in the shape a real -80 box of a part
collection takes, so that the example exercises what the tool has to get right:

  * a 9x9 cardboard box, the commonest shape, laid out one part per well in Registry order,
    each with a glycerol stock and a miniprep tube, so wells fill in pairs;
  * TWO TUBES IN ONE WELL (A1), because that happens and must be shown rather than silently
    overwritten by whichever row was read second;
  * TWO TUBES WITH NO WELL RECORDED, which per the inventory convention means the tube is in
    the box and its position is not tracked -- never that the tube is missing;
  * a mixture of verified and blank `verified` cells, because a blank is a tube nobody has
    checked yet and not a failed check.

Deterministic: no randomness, so the file rebuilds byte for byte.
"""
import csv
import os
import string

PARTS = [f"BBa_J231{n:02d}" for n in range(20)]
HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "promoter-box.tsv")

COLUMNS = ["box", "row", "col", "well", "construct", "label", "concentration",
           "clone", "host", "verified", "verified-on"]


def well(r, c):
    return f"{string.ascii_uppercase[r]}{c + 1}"


def main():
    rows, slot = [], 0
    for part in PARTS:
        for kind, conc in (("glycerol", "-80 glycerol"), ("miniprep", "miniprep")):
            r, c = divmod(slot, 9)
            # A1 carries both of J23100's tubes: the shared-well case.
            if part == PARTS[0] and kind == "miniprep":
                r, c = 0, 0
            else:
                slot += 1
            rows.append({
                "box": "promoter-box", "row": r, "col": c, "well": well(r, c),
                "construct": part, "label": f"{part} {kind}",
                "concentration": conc, "clone": "1", "host": "DH10B",
                "verified": "position+label" if r < 3 else "",
                "verified-on": "2026-12-15" if r < 3 else "",
            })

    # Two tubes in the box whose position nobody tracked.
    for part in ("BBa_J23119", "BBa_J23100"):
        rows.append({
            "box": "promoter-box", "row": "", "col": "", "well": "",
            "construct": part, "label": f"{part} backup", "concentration": "-80 glycerol",
            "clone": "2", "host": "DH10B", "verified": "", "verified-on": "",
        })

    with open(OUT, "w", newline="", encoding="utf-8") as f:
        f.write("# A SYNTHETIC freezer box, built by examples/promoter-box.BUILD.py.\n")
        f.write("# The part names are the public Anderson promoter family (see\n")
        f.write("# examples/anderson-promoters.fasta.LICENSE); the box is not anybody's.\n")
        f.write("# Two tubes at the end carry no well: in the box, position not tracked.\n")
        f.write("\n>box promoter-box 9x9\n\n")
        writer = csv.DictWriter(f, fieldnames=COLUMNS, delimiter="\t",
                                lineterminator="\n", extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)
    print(OUT)


if __name__ == "__main__":
    main()
