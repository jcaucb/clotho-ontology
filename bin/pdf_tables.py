#!/usr/bin/env python3
"""Pull the tables out of a PDF, as tab-separated text or one CSV per table.

A wrapper of pdfplumber (MIT), pinned by the execution block in sharables/pdf/tables.json;
the upstream code is installed by the runner, never copied here.

    pdf_tables.py <file.pdf> [--pages 1,3-4] [--csv <dir>]
"""
import argparse
import csv
import os
import sys


def page_numbers(spec, n):
    if not spec:
        return list(range(1, n + 1))
    out = []
    for part in spec.split(","):
        a, _, b = part.partition("-")
        out.extend(range(int(a), int(b or a) + 1))
    bad = [p for p in out if p < 1 or p > n]
    if bad:
        sys.exit(f"pdf_tables: page {bad[0]} is outside 1..{n}")
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pdf")
    ap.add_argument("--pages", help="e.g. 1,3-4 (1-based); default every page")
    ap.add_argument("--csv", metavar="DIR", help="write page<N>-table<M>.csv files here instead")
    a = ap.parse_args()
    import pdfplumber

    found = 0
    with pdfplumber.open(a.pdf) as pdf:
        for p in page_numbers(a.pages, len(pdf.pages)):
            for m, rows in enumerate(pdf.pages[p - 1].extract_tables(), 1):
                found += 1
                rows = [["" if c is None else " ".join(str(c).split()) for c in r] for r in rows]
                if a.csv:
                    os.makedirs(a.csv, exist_ok=True)
                    path = os.path.join(a.csv, f"page{p}-table{m}.csv")
                    with open(path, "w", newline="") as f:
                        csv.writer(f).writerows(rows)
                    print(path)
                else:
                    print(f"## page {p} table {m}")
                    for r in rows:
                        print("\t".join(r))
                    print()
    if not found:
        # "No table found" is an answer, distinct from a failure to read (which raises above).
        print("pdf_tables: no tables found on the pages read", file=sys.stderr)


if __name__ == "__main__":
    main()
