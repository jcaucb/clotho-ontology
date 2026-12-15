#!/usr/bin/env python3
"""Draw a freezer box as the grid a person opens: every well labelled with the tube in it.

DIY on matplotlib (Matplotlib licence, PSF-based), pinned by the execution block in
sharables/inventory/box-map.json; the upstream code is installed by the runner, never copied
here.

    box_map.py <box.tsv|.csv> --out <file.png> [--find NAME]... [--label-from COLUMN]
               [--size ROWSxCOLS] [--title TEXT]

Two shapes are read. A BOX FILE, one row per tube, with a `well` column (A1, C7) or `row` and
`col` columns counting from zero, and any of `construct`, `label`, `side-label`, `clone`,
`host`, `concentration`, `verified`. Comment lines begin with `#`; a `>box NAME 9x9` line gives
the name and the geometry. Or a PLAIN TABLE: any CSV or TSV with a well column and a column of
names, named with --label-from.

A well that holds no tube is drawn empty, which is a fact about the box and not a gap in the
file. A tube whose well is blank is in the box with its position untracked: it is listed under
the grid and never silently placed. --find marks the wells of the tubes you are going to the
freezer for, and says which of them this box does not hold.
"""
import argparse
import csv
import os
import re
import string
import sys

CELL_COLUMNS = ["construct", "label", "side-label", "name", "sample", "id", "clone"]
GEOMETRY = re.compile(r"(\d+)\s*[xX]\s*(\d+)")


def read_table(path):
    """(comment lines, box name, geometry or None, header, rows) from a box file or a table."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        text = f.read()
    delim = "\t" if path.lower().endswith((".tsv", ".tab", ".txt")) else ","
    if delim == "," and text.count("\t") > text.count(","):
        delim = "\t"

    comments, body, name, size = [], [], None, None
    for line in text.splitlines():
        if line.startswith("#"):
            comments.append(line.lstrip("# ").rstrip())
            continue
        if line.startswith(">box"):
            parts = line.split()
            if len(parts) > 1:
                name = parts[1]
            found = GEOMETRY.search(line)
            if found:
                size = (int(found.group(1)), int(found.group(2)))
            continue
        if line.strip():
            body.append(line)

    rows = [[c.strip() for c in r] for r in csv.reader(body, delimiter=delim)]
    if not rows:
        sys.exit(f"{path}: no rows outside the comments")
    header = [c.lower() for c in rows[0]]
    return comments, name, size, header, rows[1:]


def well_name(r, c):
    letters = string.ascii_uppercase
    tag = letters[r] if r < 26 else letters[r // 26 - 1] + letters[r % 26]
    return f"{tag}{c + 1}"


def parse_well(text):
    """(row, col) counting from zero, or None when it does not name a well."""
    found = re.fullmatch(r"([A-Za-z]{1,2})\s*(\d{1,2})", text.strip())
    if not found:
        return None
    tag, number = found.group(1).upper(), int(found.group(2))
    if number < 1:
        return None
    row = 0
    for ch in tag:
        row = row * 26 + (ord(ch) - 64)
    return row - 1, number - 1


def tube_label(row, header, label_from):
    """What to write in the cell, and the longer description for the listing."""
    cells = dict(zip(header, row))
    if label_from:
        return cells.get(label_from, ""), cells.get(label_from, "")
    for column in CELL_COLUMNS:
        if cells.get(column):
            short = cells[column]
            extra = [cells[k] for k in ("clone", "concentration") if cells.get(k)]
            return short, short + (" (" + ", ".join(extra) + ")" if extra else "")
    return "", ""


def load(path, label_from):
    comments, name, size, header, rows = read_table(path)
    if label_from and label_from.lower() not in header:
        sys.exit(
            f"{path}: no column named {label_from!r}; the columns are "
            + ", ".join(h for h in header if h)
        )
    label_from = label_from.lower() if label_from else None

    placed, loose = {}, []
    for row in rows:
        if not any(c for c in row):
            continue
        cells = dict(zip(header, row))
        short, full = tube_label(row, header, label_from)
        if not short:
            continue
        spot = None
        if cells.get("well"):
            spot = parse_well(cells["well"])
        if spot is None and cells.get("row") and cells.get("col"):
            try:
                spot = (int(cells["row"]), int(cells["col"]))
            except ValueError:
                spot = None
        tube = {"short": short, "full": full, "verified": cells.get("verified", "")}
        if spot is None:
            loose.append(tube)
        else:
            placed.setdefault(spot, []).append(tube)
    return comments, name, size, placed, loose


def geometry(size, placed):
    if size:
        return size
    if not placed:
        return 9, 9
    rows = max(r for r, _ in placed) + 1
    cols = max(c for _, c in placed) + 1
    for shape in ((9, 9), (8, 12), (10, 10), (7, 7), (5, 5)):
        if rows <= shape[0] and cols <= shape[1]:
            return shape
    return rows, cols


def wrap(text, width=11, lines=3):
    out, line = [], ""
    for piece in re.split(r"([_\-\s])", text):
        if len(line) + len(piece) > width and line:
            out.append(line)
            line = ""
            if len(out) == lines:
                break
        line += piece
    if line and len(out) < lines:
        out.append(line)
    if not out:
        return text[:width]
    joined = "\n".join(s.strip() for s in out)
    if len("".join(out)) < len(text):
        joined += "…"
    return joined


def draw(path, title, rows, cols, placed, wanted, out):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import Rectangle

    fig, ax = plt.subplots(figsize=(1.15 * cols + 1.2, 1.0 * rows + 1.4))
    for r in range(rows):
        for c in range(cols):
            tubes = placed.get((r, c), [])
            hit = any(t["short"] in wanted for t in tubes)
            face = "#ffffff" if not tubes else ("#ffe9b8" if hit else "#eef3f8")
            edge = "#c8701a" if hit else "#9aa7b4"
            ax.add_patch(
                Rectangle(
                    (c, rows - 1 - r), 1, 1,
                    facecolor=face, edgecolor=edge,
                    linewidth=2.0 if hit else 0.8,
                )
            )
            if tubes:
                text = wrap(tubes[0]["short"])
                if len(tubes) > 1:
                    text += f"\n+{len(tubes) - 1}"
                ax.text(
                    c + 0.5, rows - 1 - r + 0.5, text,
                    ha="center", va="center", fontsize=6.4,
                    color="#1d2a36", linespacing=1.15,
                )

    for c in range(cols):
        ax.text(c + 0.5, rows + 0.12, str(c + 1), ha="center", va="bottom", fontsize=9)
    for r in range(rows):
        ax.text(-0.12, rows - 1 - r + 0.5, well_name(r, 0)[:-1], ha="right", va="center", fontsize=9)

    ax.set_xlim(-0.8, cols + 0.1)
    ax.set_ylim(-0.3, rows + 0.7)
    ax.set_aspect("equal")
    ax.axis("off")
    ax.set_title(title, fontsize=11, loc="left", pad=14)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def main():
    p = argparse.ArgumentParser(description="Draw a freezer box as its grid of labelled wells.")
    p.add_argument("table", help="the box file, or any CSV/TSV with a well column")
    p.add_argument("--out", required=True, help="PNG to write (overwritten)")
    p.add_argument("--find", action="append", default=[],
                   help="a tube to mark; repeatable. Matched on the label, case-insensitively")
    p.add_argument("--label-from", help="the column to write in each well")
    p.add_argument("--size", help="ROWSxCOLS, when the file does not say")
    p.add_argument("--title", help="title for the picture")
    args = p.parse_args()

    comments, name, size, placed, loose = load(args.table, args.label_from)
    if args.size:
        found = GEOMETRY.fullmatch(args.size.strip())
        if not found:
            sys.exit(f"--size {args.size!r} is not ROWSxCOLS, as in 9x9")
        size = (int(found.group(1)), int(found.group(2)))
    rows, cols = geometry(size, placed)

    off = [(spot, t) for spot, tubes in placed.items() for t in tubes
           if spot[0] >= rows or spot[1] >= cols]
    for spot, tube in off:
        placed[spot].remove(tube)
        loose.append(tube)
    placed = {k: v for k, v in placed.items() if v}

    name = name or os.path.splitext(os.path.basename(args.table))[0]
    title = args.title or name

    lowered = {w.lower() for w in args.find}
    wanted = {t["short"] for tubes in placed.values() for t in tubes
              if t["short"].lower() in lowered}
    wanted |= {t["short"] for t in loose if t["short"].lower() in lowered}

    count = sum(len(v) for v in placed.values())
    print(f"{name}: {rows}x{cols}, {count} tube(s) placed in {len(placed)} well(s), "
          f"{rows * cols - len(placed)} well(s) empty")
    if comments:
        print(f"the file carries {len(comments)} line(s) of note above the tubes; first: {comments[0]}")

    for spot in sorted(placed):
        tubes = placed[spot]
        mark = " <=" if any(t["short"] in wanted for t in tubes) else ""
        for i, tube in enumerate(tubes):
            seen = f" [verified: {tube['verified']}]" if tube["verified"] else ""
            lead = well_name(*spot) if i == 0 else " " * len(well_name(*spot))
            print(f"  {lead}  {tube['full']}{seen}{mark if i == 0 else ''}")
        if len(tubes) > 1:
            print(f"      ^ {len(tubes)} tubes share {well_name(*spot)}; "
                  "the file says so and the picture shows the first with a count")

    if loose:
        print(f"{len(loose)} tube(s) in this box with no well recorded, so not placed:")
        for tube in loose:
            mark = " <=" if tube["short"] in wanted else ""
            print(f"  {tube['full']}{mark}")
        if off:
            print(f"  ({len(off)} of them name a well outside {rows}x{cols}; "
                  "give --size if the box is bigger)")

    for name_wanted in args.find:
        if name_wanted.lower() not in {w.lower() for w in wanted}:
            print(f"NOT IN THIS BOX: {name_wanted}")

    draw(args.table, title, rows, cols, placed, wanted, args.out)
    print(args.out)


if __name__ == "__main__":
    main()
