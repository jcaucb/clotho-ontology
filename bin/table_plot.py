#!/usr/bin/env python3
"""Draw a CSV or TSV table as a line, scatter or bar chart, written as a PNG.

A wrapper of matplotlib (Matplotlib licence, PSF-based), pinned by the execution block in
sharables/table/plot.json; the upstream code is installed by the runner, never copied here.

    table_plot.py <file.csv|.tsv> --out <file.png> [--x COL]... [--y COL]...
                  [--kind line|scatter|bar] [--title TEXT]

--x and --y name columns by their header and may be repeated: several --x columns are joined into
one label ("pLys22 A"), several --y columns are drawn as several series. Defaults: x is the first
column, y is every other column whose cells are all numbers (or blank).
"""
import argparse
import csv
import os
import shutil
import sys
import tempfile


def read_table(path):
    with open(path, newline="", encoding="utf-8-sig") as f:
        text = f.read()
    if path.lower().endswith((".tsv", ".tab")):
        delim = "\t"
    else:
        try:
            delim = csv.Sniffer().sniff(text.splitlines()[0], delimiters=",\t;").delimiter
        except (csv.Error, IndexError):
            delim = ","
    rows = [r for r in csv.reader(text.splitlines(), delimiter=delim) if any(c.strip() for c in r)]
    if len(rows) < 2:
        sys.exit(f"table_plot: {path} has a header and no rows, or nothing at all")
    head = [h.strip() for h in rows[0]]
    return head, [r + [""] * (len(head) - len(r)) for r in rows[1:]]


def number(cell):
    try:
        return float(cell)
    except ValueError:
        return None


def numeric(rows, i):
    cells = [r[i].strip() for r in rows if r[i].strip()]
    return bool(cells) and all(number(c) is not None for c in cells)


def column(head, name):
    if name not in head:
        sys.exit(f"table_plot: no column {name!r}; the columns are: {', '.join(head)}")
    return head.index(name)


def fmt(v):
    return f"{v:g}"


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("table")
    ap.add_argument("--out", required=True, metavar="PNG", help="the PNG to write (overwritten)")
    ap.add_argument("--x", action="append", metavar="COL", help="default: the first column")
    ap.add_argument("--y", action="append", metavar="COL", help="default: every numeric column")
    ap.add_argument("--kind", choices=["line", "scatter", "bar"])
    ap.add_argument("--title")
    a = ap.parse_args()

    head, rows = read_table(a.table)
    xs = [column(head, c) for c in (a.x or [head[0]])]
    ys = [column(head, c) for c in a.y] if a.y else \
        [i for i in range(len(head)) if i not in xs and numeric(rows, i)]
    if not ys:
        sys.exit("table_plot: no numeric column to draw; name one with --y")
    for i in ys:
        if not numeric(rows, i):
            sys.exit(f"table_plot: column {head[i]!r} holds text, not numbers")
    x_numeric = len(xs) == 1 and numeric(rows, xs[0])
    kind = a.kind or ("line" if x_numeric else "bar")
    if kind != "bar" and not x_numeric:
        sys.exit(f"table_plot: a {kind} chart needs a numeric x column; "
                 f"{' + '.join(head[i] for i in xs)} is text, so use --kind bar")

    # matplotlib keeps a font cache in its config folder; a throwaway one leaves nothing behind.
    cfg = tempfile.mkdtemp(prefix="table-plot-")
    os.environ["MPLCONFIGDIR"] = cfg
    # Only matplotlib's own fonts: the macOS system-font scan (system_profiler) hangs on a
    # machine with no one logged in, and other fonts would make the PNG differ by machine.
    os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        xlabel = " ".join(head[i] for i in xs)
        # A bar chart widens with its bars, so 48 labelled isolates stay readable.
        wide = 8 if kind != "bar" else min(30, max(8, 0.15 * len(rows) * (len(ys) + 1) + 2))
        fig, ax = plt.subplots(figsize=(wide, 5), dpi=150)
        summary = []
        if kind == "bar":
            labels = [" ".join(r[i].strip() for i in xs) for r in rows]
            width = 0.8 / len(ys)
            for k, i in enumerate(ys):
                vals = [number(r[i]) if r[i].strip() else float("nan") for r in rows]
                ax.bar([p + (k - (len(ys) - 1) / 2) * width for p in range(len(rows))],
                       vals, width, label=head[i])
                got = [v for v in vals if v == v]
                summary.append((head[i], len(got), got))
            turn = 90 if len(rows) > 12 else 45 if len(rows) > 6 else 0
            ax.set_xticks(range(len(rows)), labels, rotation=turn,
                          ha="right" if turn == 45 else "center")
            ax.set_xlim(-0.6, len(rows) - 0.4)
        else:
            for i in ys:
                pts = [(number(r[xs[0]]), number(r[i])) for r in rows
                       if r[xs[0]].strip() and r[i].strip()]
                draw = ax.plot if kind == "line" else ax.scatter
                draw([p[0] for p in pts], [p[1] for p in pts], label=head[i],
                     **({"marker": "o", "markersize": 3} if kind == "line" else {}))
                summary.append((head[i], len(pts), [p[1] for p in pts]))
        ax.set_xlabel(xlabel)
        if len(ys) == 1:
            ax.set_ylabel(head[ys[0]])
        else:
            ax.legend()
        if a.title:
            ax.set_title(a.title)
        fig.tight_layout()
        fig.savefig(a.out, metadata={"Software": None})
        plt.close(fig)
    finally:
        shutil.rmtree(cfg, ignore_errors=True)

    print(a.out)
    print(f"{kind}: x = {xlabel}, {len(rows)} rows")
    for name, n, vals in summary:
        span = f"{fmt(min(vals))}..{fmt(max(vals))}" if vals else "no values"
        print(f"  {name}: {n} points, {span}")


if __name__ == "__main__":
    main()
