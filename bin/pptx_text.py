#!/usr/bin/env python3
"""Read a PowerPoint .pptx as Markdown: every slide's title, text, tables and speaker notes.

A wrapper of python-pptx (MIT), pinned by the execution block in sharables/pptx/text.json;
the upstream code is installed by the runner, never copied here.

    pptx_text.py <file.pptx> [--csv <dir>] [--no-notes] [--order position|xml]

Text is read in reading order by default — down the slide, then across — not in the order the
shapes happen to sit in the file. On a diagram slide the two differ completely, and the file's
own order returns scattered labels. A slide carrying a picture or a chart says so rather than
reading as empty, and the speaker notes are printed, because on a narrated deck that is where
the content is.
"""
import argparse
import csv
import os
import sys


def shape_sort_key(shape):
    """Reading order: down, then across. A shape with no position sorts last, keeping file order."""
    top = shape.top if shape.top is not None else 1 << 40
    left = shape.left if shape.left is not None else 1 << 40
    return (top, left)


def iter_shapes(shapes, order):
    """Yield shapes, descending into groups, in the chosen order."""
    items = list(shapes)
    if order == "position":
        items.sort(key=shape_sort_key)
    for shape in items:
        if shape.shape_type is not None and str(shape.shape_type).startswith("GROUP"):
            yield from iter_shapes(shape.shapes, order)
        else:
            yield shape


def text_lines(frame):
    out = []
    for p in frame.paragraphs:
        text = " ".join(p.text.split())
        if not text:
            continue
        level = getattr(p, "level", 0) or 0
        out.append(("  " * level + "- " + text) if level else text)
    return out


def table_rows(table):
    return [[" ".join(c.text.split()) for c in row.cells] for row in table.rows]


def markdown_table(rows):
    width = max(len(r) for r in rows)
    rows = [r + [""] * (width - len(r)) for r in rows]
    esc = lambda s: s.replace("|", "\\|")
    out = ["| " + " | ".join(esc(c) for c in rows[0]) + " |", "|" + "---|" * width]
    out += ["| " + " | ".join(esc(c) for c in r) + " |" for r in rows[1:]]
    return "\n".join(out)


def picture_note(shape):
    name = (shape.name or "").strip()
    alt = ""
    try:                                        # alt text lives in the shape's XML description
        alt = (shape._element._nvXxPr.cNvPr.get("descr") or "").strip()
    except Exception:
        alt = ""
    # "Google Shape;237;p39", "Picture 3", "image1.png" name nothing a reader wants; alt text does.
    auto = (not name or name.startswith("Google Shape") or name.split()[0].lower()
            in ("picture", "image", "content", "placeholder"))
    label = alt or ("" if auto else name)
    return f"_[picture: {label}]_" if label else "_[picture]_"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("pptx")
    ap.add_argument("--csv", metavar="DIR", help="also write slide<N>-table<M>.csv for each table")
    ap.add_argument("--no-notes", action="store_true", help="leave out the speaker notes")
    ap.add_argument("--order", choices=("position", "xml"), default="position",
                    help="position (default): reading order down then across; xml: file order")
    a = ap.parse_args()
    from pptx import Presentation

    if not os.path.exists(a.pptx):
        raise SystemExit(f"REFUSED: no such file: {a.pptx}")
    try:
        deck = Presentation(a.pptx)
    except Exception as e:
        # .ppt (the old binary format) and .docx both land here; say which it was.
        raise SystemExit(f"REFUSED: {a.pptx} is not a .pptx this can open ({e}). "
                         f"The old binary .ppt format and Word files are not .pptx; "
                         f"open a .ppt in PowerPoint and save it as .pptx.")
    slides = list(deck.slides)
    name = os.path.basename(a.pptx)
    print(f"# {name} — {len(slides)} slide(s)")
    tables_written = 0

    for n, slide in enumerate(slides, 1):
        title = ""
        try:
            if slide.shapes.title is not None:
                title = " ".join(slide.shapes.title.text.split())
        except Exception:
            title = ""
        layout = getattr(slide.slide_layout, "name", "") or ""
        head = f"\n## Slide {n}" + (f" — {title}" if title else "")
        print(head)
        if layout:
            print(f"*layout: {layout}*")

        body, m = [], 0
        for shape in iter_shapes(slide.shapes, a.order):
            if getattr(shape, "has_table", False):
                rows = table_rows(shape.table)
                if rows:
                    m += 1
                    body.append(markdown_table(rows))
                    if a.csv:
                        os.makedirs(a.csv, exist_ok=True)
                        path = os.path.join(a.csv, f"slide{n}-table{m}.csv")
                        with open(path, "w", newline="") as f:
                            csv.writer(f).writerows(rows)
                        tables_written += 1
                        print(path, file=sys.stderr)
                continue
            if getattr(shape, "has_chart", False):
                chart = shape.chart
                ctitle = ""
                try:
                    if chart.has_title:
                        ctitle = " ".join(chart.chart_title.text_frame.text.split())
                except Exception:
                    ctitle = ""
                body.append(f"_[chart: {ctitle or chart.chart_type}]_")
                continue
            if shape.shape_type is not None and str(shape.shape_type).startswith("PICTURE"):
                body.append(picture_note(shape))
                continue
            if shape.has_text_frame:
                lines = text_lines(shape.text_frame)
                if title and lines and lines[0] == title:
                    lines = lines[1:]               # the title is already the heading
                body.extend(lines)

        if body:
            print("\n".join(body))
        elif not title:
            # An empty slide is an answer, distinct from a file that would not open.
            print("*(no text on this slide)*")

        if not a.no_notes and slide.has_notes_slide:
            notes = " ".join(slide.notes_slide.notes_text_frame.text.split())
            if notes:
                print(f"\n**Notes:** {notes}")

    if a.csv and tables_written == 0:
        print("pptx_text: --csv was given but the deck holds no table", file=sys.stderr)


if __name__ == "__main__":
    main()
