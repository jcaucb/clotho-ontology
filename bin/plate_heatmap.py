#!/usr/bin/env python3
"""Draw plate-reader reads as the plate they came from: one heatmap per read, written as a PNG.

A wrapper of matplotlib (Matplotlib licence, PSF-based), pinned by the execution block in
sharables/plate/heatmap.json; the upstream code is installed by the runner, never copied here.

    plate_heatmap.py <file.csv|.tsv> --out <file.png> [--read N]... [--wells N] [--title TEXT]

Two shapes are read. A GRID, as a plate reader exports it: a header row of column numbers
(1..12, its first cell "<>" or blank) followed by rows lettered A, B, C...; a file may hold
several grids (OD600, then GFP), each named by the nearest line above it. Or LONG: a column
named Well (A1, B12...) and one column per read. A cell that is not a number ("OVER", "Sat")
is drawn grey, labelled, and named in the summary rather than dropped.
"""
import argparse
import csv
import math
import os
import re
import shutil
import string
import sys
import tempfile

PLATES = {6: (2, 3), 12: (3, 4), 24: (4, 6), 48: (6, 8), 96: (8, 12), 384: (16, 24)}


def read_rows(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        text = f.read()
    lines = text.splitlines()
    if path.lower().endswith((".tsv", ".tab", ".txt")):
        delim = "\t"
    else:
        sample = "\n".join(lines[:40])
        delim = max(",\t;", key=sample.count)
    return [[c.strip() for c in r] for r in csv.reader(lines, delimiter=delim)]


def number(cell):
    try:
        v = float(cell)
    except ValueError:
        return None
    return v if math.isfinite(v) else None


def column_header(row):
    """[1, 2, ..., n] when this row heads a grid, else None."""
    cells = row[1:]
    while cells and not cells[-1]:
        cells.pop()
    nums = [number(c) for c in cells]
    if len(nums) < 2 or None in nums or nums != list(range(1, len(nums) + 1)):
        return None
    return len(nums)


def grids(rows):
    """Every grid block: (label, {(row, col): cell})."""
    found, i = [], 0
    while i < len(rows):
        ncol = column_header(rows[i])
        if not ncol:
            i += 1
            continue
        label = next((c for r in reversed(rows[:i]) for c in r if c), "") if i else ""
        # The nearest non-blank line above, unless it is the previous grid's last row.
        above = [r for r in rows[:i] if any(r)]
        if above and re.fullmatch(r"[A-Z]{1,2}", above[-1][0] or ""):
            label = ""
        cells, k = {}, i + 1
        while k < len(rows) and rows[k] and rows[k][0] == string.ascii_uppercase[k - i - 1:k - i]:
            for c in range(ncol):
                cell = rows[k][c + 1] if c + 1 < len(rows[k]) else ""
                if cell:
                    cells[(k - i - 1, c)] = cell
            k += 1
        if k > i + 1:
            found.append((label or f"read {len(found) + 1}", cells))
        i = k
    return found


def long_reads(rows):
    """Reads from a table with a Well column: (label, {(row, col): cell}) per read column."""
    rows = [r for r in rows if any(r)]
    if not rows:
        return []
    head = [h.lower() for h in rows[0]]
    if "well" not in head:
        return []
    w = head.index("well")
    found = []
    for j, name in enumerate(rows[0]):
        if j == w:
            continue
        cells = {}
        for r in rows[1:]:
            m = re.fullmatch(r"([A-Pa-p])0*(\d{1,2})", r[w] if w < len(r) else "")
            if m and j < len(r) and r[j]:
                cells[(ord(m.group(1).upper()) - 65, int(m.group(2)) - 1)] = r[j]
        vals = [number(c) for c in cells.values()]
        if cells and sum(v is not None for v in vals) * 2 >= len(vals):
            found.append((name, cells))
    return found


def plate_shape(cells, wells=None):
    """A 96-well plate unless the reads need 384 or --wells names another size."""
    nr = max(r for r, _ in cells) + 1
    nc = max(c for _, c in cells) + 1
    for n in ([wells] if wells else [96, 384]):
        pr, pc = PLATES[n]
        if nr <= pr and nc <= pc:
            return n, pr, pc
    sys.exit(f"plate_heatmap: a read reaches row {string.ascii_uppercase[nr - 1]}, column {nc}, "
             f"which is past a {wells or 384}-well plate")


def well(r, c):
    return f"{string.ascii_uppercase[r]}{c + 1}"


def fmt(v):
    return f"{v:.0f}" if abs(v) >= 1000 else f"{v:.4g}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("table")
    ap.add_argument("--out", required=True, metavar="PNG", help="the PNG to write (overwritten)")
    ap.add_argument("--read", action="append", type=int, metavar="N",
                    help="draw only the Nth read (1-based); may be repeated; default: all")
    ap.add_argument("--wells", type=int, choices=sorted(PLATES),
                    help="the plate size; default 96, or 384 when the reads need it")
    ap.add_argument("--title")
    a = ap.parse_args()

    rows = read_rows(a.table)
    reads = grids(rows) or long_reads(rows)
    if not reads:
        sys.exit(f"plate_heatmap: {a.table} holds no plate: no header row of column numbers "
                 f"1..n followed by rows A, B, C..., and no Well column")
    if a.read:
        bad = [n for n in a.read if not 1 <= n <= len(reads)]
        if bad:
            sys.exit(f"plate_heatmap: no read {bad[0]}; the file holds {len(reads)}: "
                     + "; ".join(f"{k + 1} {lab}" for k, (lab, _) in enumerate(reads)))
        reads = [reads[n - 1] for n in a.read]

    # matplotlib keeps a font cache in its config folder; a throwaway one leaves nothing behind.
    cfg = tempfile.mkdtemp(prefix="plate-heatmap-")
    os.environ["MPLCONFIGDIR"] = cfg
    # Only matplotlib's own fonts: the macOS system-font scan (system_profiler) hangs on a
    # machine with no one logged in, and other fonts would make the PNG differ by machine.
    os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
    summary = []
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np

        shapes = [plate_shape(cells, a.wells) for _, cells in reads]
        pr_max = max(s[1] for s in shapes)
        pc_max = max(s[2] for s in shapes)
        cw = 0.55 if pc_max <= 12 else 0.32
        fig, axes = plt.subplots(len(reads), 1, squeeze=False, dpi=150,
                                 figsize=(pc_max * cw + 2.2, len(reads) * (pr_max * cw + 1.0) + 0.4))
        for ax, (label, cells), (wells, pr, pc) in zip(axes[:, 0], reads, shapes):
            grid = np.full((pr, pc), np.nan)
            text = {}
            for (r, c), cell in cells.items():
                v = number(cell)
                if v is None:
                    text[(r, c)] = cell
                else:
                    grid[r, c] = v
            ax.set_facecolor("#d9d9d9")
            im = ax.imshow(np.ma.masked_invalid(grid), cmap="viridis", aspect="equal")
            fig.colorbar(im, ax=ax, fraction=0.04, pad=0.02)
            ax.set_xticks(range(pc), [str(c + 1) for c in range(pc)], fontsize=7)
            ax.set_yticks(range(pr), list(string.ascii_uppercase[:pr]), fontsize=7)
            ax.tick_params(top=True, labeltop=True, bottom=False, labelbottom=False, length=0)
            ax.set_title(label, fontsize=9)
            got = [(grid[r, c], well(r, c)) for r in range(pr) for c in range(pc)
                   if not np.isnan(grid[r, c])]
            if pc <= 12:
                lo, hi = (min(got)[0], max(got)[0]) if got else (0, 1)
                for r in range(pr):
                    for c in range(pc):
                        if not np.isnan(grid[r, c]):
                            dark = hi == lo or (grid[r, c] - lo) / (hi - lo) < 0.6
                            ax.text(c, r, fmt(grid[r, c]), ha="center", va="center", fontsize=5,
                                    color="white" if dark else "black")
            for (r, c), cell in text.items():
                ax.text(c, r, cell[:5], ha="center", va="center", fontsize=5, color="#b00020")
            summary.append((label, wells, len(cells), got, text))
        if a.title:
            fig.suptitle(a.title)
        fig.tight_layout()
        fig.savefig(a.out, metadata={"Software": None})
        plt.close(fig)
    finally:
        shutil.rmtree(cfg, ignore_errors=True)

    print(a.out)
    for label, wells, n, got, text in summary:
        print(f"{label}: {wells}-well plate, {n} wells read")
        if got:
            lo, hi = min(got), max(got)
            mean = sum(v for v, _ in got) / len(got)
            print(f"  min {fmt(lo[0])} ({lo[1]}), max {fmt(hi[0])} ({hi[1]}), mean {fmt(mean)}")
        if text:
            print("  not a number: " + ", ".join(f"{well(r, c)} {cell!r}"
                                                 for (r, c), cell in sorted(text.items())))


if __name__ == "__main__":
    main()
