#!/usr/bin/env python3
"""Read a Word .docx as Markdown: headings, paragraphs, lists and tables, in document order.

A wrapper of python-docx (MIT), pinned by the execution block in sharables/docx/text.json;
the upstream code is installed by the runner, never copied here.

    docx_text.py <file.docx> [--csv <dir>]
"""
import argparse
import csv
import os
import sys


def cell_text(cell):
    return " ".join(cell.text.split())


def paragraph_line(p):
    text = p.text.strip()
    if not text:
        return None
    style = (p.style.name if p.style is not None else "") or ""
    if style == "Title":
        return "# " + text
    if style.startswith("Heading "):
        level = style.split()[-1]
        if level.isdigit():
            return "#" * min(int(level), 6) + " " + text
    if style.startswith("List Number"):
        return "1. " + text
    if style.startswith("List"):
        return "- " + text
    return text


def table_rows(table):
    return [[cell_text(c) for c in row.cells] for row in table.rows]


def markdown_table(rows):
    width = max(len(r) for r in rows)
    rows = [r + [""] * (width - len(r)) for r in rows]
    esc = lambda s: s.replace("|", "\\|")
    out = ["| " + " | ".join(esc(c) for c in rows[0]) + " |",
           "|" + "---|" * width]
    out += ["| " + " | ".join(esc(c) for c in r) + " |" for r in rows[1:]]
    return "\n".join(out)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("docx")
    ap.add_argument("--csv", metavar="DIR", help="also write table<N>.csv for each table here")
    a = ap.parse_args()
    import docx
    from docx.table import Table

    doc = docx.Document(a.docx)
    blocks, n = [], 0
    for item in doc.iter_inner_content():
        if isinstance(item, Table):
            rows = table_rows(item)
            if not rows:
                continue
            n += 1
            blocks.append(markdown_table(rows))
            if a.csv:
                os.makedirs(a.csv, exist_ok=True)
                path = os.path.join(a.csv, f"table{n}.csv")
                with open(path, "w", newline="") as f:
                    csv.writer(f).writerows(rows)
                print(path, file=sys.stderr)
        else:
            line = paragraph_line(item)
            if line:
                blocks.append(line)
    if not blocks:
        # An empty document is an answer, distinct from an unreadable file (which raises above).
        print("docx_text: the document has no text", file=sys.stderr)
        return
    print("\n\n".join(blocks))


if __name__ == "__main__":
    main()
