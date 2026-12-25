#!/usr/bin/env python3
"""Design a plate layout before the plate is pipetted, and draw it.

    python3 bin/plate_design.py SAMPLES --out MAP.csv [--png MAP.png] [options]

SAMPLES is a CSV or TSV with a name column (name/id/sample/part), or a plain list one name per
line. Optional columns are read when they are there: role (sample/standard/blank/empty),
concentration, replicates, group.

It places samples, a standard series, blanks and empty wells on a 96- or 384-well plate,
randomised so that a gradient across the plate cannot be mistaken for an effect, and writes:

  * the MAP, a CSV of well, row, column, role, sample, concentration and replicate -- the file
    the reader's export is matched against afterwards, so what was in each well is recorded
    before the experiment rather than reconstructed after it;
  * a PICTURE of the plate to carry to the bench, if --png is given.

What it refuses to do quietly: a layout that does not fit is an error naming the overflow, not
a truncated plate.

No network, no credentials, nothing written outside what you name.
"""
import argparse
import csv
import os
import random
import sys

FORMATS = {96: (8, 12), 384: (16, 24), 24: (4, 6), 48: (6, 8), 6: (2, 3)}
ROLES = ("sample", "standard", "blank", "empty")
NAME_COLS = ("name", "id", "sample", "part", "identifier", "construct", "strain")


def die(msg):
    sys.stderr.write("error: %s\n" % msg)
    raise SystemExit(1)


def well_name(r, c):
    """A1-style name. Rows past Z are AA, AB ... which is what 1536 formats use."""
    letters = ""
    n = r
    while True:
        letters = chr(ord("A") + n % 26) + letters
        n = n // 26 - 1
        if n < 0:
            break
    return "%s%d" % (letters, c + 1)


def read_samples(path):
    """[(name, row-dict)] from a CSV/TSV with a name column, or a plain list of names."""
    if not os.path.exists(path):
        die("no such file: %s" % path)
    text = open(path, "r", errors="replace").read()
    lines = [l for l in text.splitlines() if l.strip() and not l.lstrip().startswith("#")]
    if not lines:
        die("%s holds no rows" % path)
    sep = "\t" if "\t" in lines[0] else ("," if "," in lines[0] else None)
    if sep is None:
        return [(l.strip(), {}) for l in lines]
    rows = list(csv.DictReader(lines, delimiter=sep))
    if not rows:
        die("%s holds a header and no rows" % path)
    header = [h.strip().lower() if h else "" for h in rows[0].keys()]
    namecol = next((h for h in NAME_COLS if h in header), None)
    if namecol is None:
        # A table without a name column is not a sample list; say what was looked for rather
        # than silently taking the first column, which would invent sample names from data.
        die("%s has no name column -- looked for %s among its columns (%s)"
            % (path, "/".join(NAME_COLS), ", ".join(h for h in header if h)))
    out = []
    for row in rows:
        clean = {(k.strip().lower() if k else ""): (v.strip() if isinstance(v, str) else v)
                 for k, v in row.items()}
        name = clean.get(namecol)
        if name:
            out.append((name, clean))
    if not out:
        die("%s holds no named rows" % path)
    return out


def items(samples, args):
    """Every well's content, before any of them has a well: [(role, name, conc, replicate)]."""
    out = []
    for conc in args.standards:
        for k in range(args.standard_replicates):
            out.append(("standard", "STD %s" % conc, conc, k + 1))
    for _ in range(args.blanks):
        out.append(("blank", "BLANK", "", len([x for x in out if x[0] == "blank"]) + 1))
    for name, row in samples:
        role = (row.get("role") or "sample").lower()
        if role not in ROLES:
            die("%s has role %r, which is not one of %s" % (name, role, "/".join(ROLES)))
        try:
            n = int(row.get("replicates") or args.replicates)
        except ValueError:
            die("%s has replicates %r, which is not a whole number" % (name, row["replicates"]))
        for k in range(n):
            out.append((role, name, row.get("concentration", ""), k + 1))
    return out


def neighbours(idx, cols, n):
    """The wells touching this one, in the plate's grid (not diagonally)."""
    r, c = divmod(idx, cols)
    for dr, dc in ((-1, 0), (1, 0), (0, -1), (0, 1)):
        rr, cc = r + dr, c + dc
        if 0 <= rr < n // cols and 0 <= cc < cols:
            yield rr * cols + cc


def adjacency(placed, cols, n):
    """How many touching pairs hold the same sample. The number a randomisation is judged on:
    replicates side by side share whatever is local to that corner of the plate."""
    bad = 0
    for i, it in enumerate(placed):
        if it is None or it[0] == "empty":
            continue
        for j in neighbours(i, cols, n):
            if j > i and placed[j] is not None and placed[j][1] == it[1]:
                bad += 1
    return bad


def shared_prefix(grid):
    """The prefix every sample name starts with, when stripping it still leaves each of them a
    name. Found on the real promoter family: twenty wells all labelled 'BBa_J231...' is twenty
    wells with no label at all, because the part that was cut is the part that differs."""
    names = sorted({g[1] for g in grid if g and g[0] == "sample"})
    if len(names) < 2:
        return ""
    pre = os.path.commonprefix(names)
    while pre and any(len(n) - len(pre) < 1 for n in names):
        pre = pre[:-1]
    return pre if len(pre) >= 3 else ""


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("samples", help="CSV/TSV with a name column, or one name per line")
    ap.add_argument("--out", required=True, help="the map to write (CSV)")
    ap.add_argument("--png", help="also draw the plate to this path")
    ap.add_argument("--format", type=int, default=96, choices=sorted(FORMATS),
                    help="wells on the plate (default 96)")
    ap.add_argument("--replicates", type=int, default=3,
                    help="wells per sample, unless the table says otherwise (default 3)")
    ap.add_argument("--standards", default="",
                    help="comma-separated concentrations of a standard series, in whatever "
                         "units you work in; empty for none")
    ap.add_argument("--standard-replicates", type=int, default=2,
                    help="wells per standard concentration (default 2)")
    ap.add_argument("--blanks", type=int, default=4, help="blank wells (default 4)")
    ap.add_argument("--edge-free", action="store_true",
                    help="leave the outer ring empty: the wells that evaporate fastest")
    ap.add_argument("--order", choices=("random", "given"), default="random",
                    help="random (default) scatters everything; given fills in the order read, "
                         "which is what a plate laid out by hand looks like")
    ap.add_argument("--by", choices=("row", "column"), default="row",
                    help="fill across rows (default) or down columns")
    ap.add_argument("--seed", type=int, default=1,
                    help="the randomisation's seed, so a layout is reproducible (default 1)")
    ap.add_argument("--tries", type=int, default=200,
                    help="randomisations to try, keeping the one with fewest touching "
                         "replicates (default 200)")
    args = ap.parse_args()

    rows, cols = FORMATS[args.format]
    args.standards = [s.strip() for s in args.standards.split(",") if s.strip()]
    for n, what in ((args.replicates, "--replicates"), (args.standard_replicates,
                    "--standard-replicates")):
        if n < 1:
            die("%s must be at least 1" % what)
    if args.blanks < 0:
        die("--blanks cannot be negative")

    samples = read_samples(args.samples)
    content = items(samples, args)

    order = [(r, c) for r in range(rows) for c in range(cols)]
    if args.by == "column":
        order = [(r, c) for c in range(cols) for r in range(rows)]
    usable = [(r, c) for r, c in order
              if not (args.edge_free and (r in (0, rows - 1) or c in (0, cols - 1)))]
    if len(content) > len(usable):
        die("%d well(s) of content do not fit: a %d-well plate%s has %d usable well(s), %d "
            "short. Fewer replicates, fewer standards, a 384-well plate, or two plates."
            % (len(content), args.format, " with its edge left free" if args.edge_free else "",
               len(usable), len(content) - len(usable)))

    rng = random.Random(args.seed)
    if args.order == "random":
        best, best_bad = None, None
        for _ in range(max(1, args.tries)):
            shuffled = content[:]
            rng.shuffle(shuffled)
            grid = [None] * (rows * cols)
            for it, (r, c) in zip(shuffled, usable):
                grid[r * cols + c] = it
            bad = adjacency(grid, cols, rows * cols)
            if best_bad is None or bad < best_bad:
                best, best_bad = grid, bad
            if bad == 0:
                break
        grid, touching = best, best_bad
    else:
        grid = [None] * (rows * cols)
        for it, (r, c) in zip(content, usable):
            grid[r * cols + c] = it
        touching = adjacency(grid, cols, rows * cols)

    with open(args.out, "w", newline="") as f:
        w = csv.writer(f)
        w.writerow(["well", "row", "column", "role", "sample", "concentration", "replicate"])
        for i in range(rows * cols):
            r, c = divmod(i, cols)
            it = grid[i]
            if it is None:
                w.writerow([well_name(r, c), chr(ord("A") + r) if r < 26 else r + 1, c + 1,
                            "empty", "", "", ""])
            else:
                role, name, conc, rep = it
                w.writerow([well_name(r, c), chr(ord("A") + r) if r < 26 else r + 1, c + 1,
                            role, name, conc, rep])

    counts = {}
    for it in grid:
        counts[it[0] if it else "empty"] = counts.get(it[0] if it else "empty", 0) + 1
    print("%d-well plate, %d rows by %d columns; %d sample(s) at %d replicate(s)%s"
          % (args.format, rows, cols, len(samples), args.replicates,
             ", %d standard(s) at %d" % (len(args.standards), args.standard_replicates)
             if args.standards else ", no standards"))
    print("  " + ", ".join("%s %d" % (k, counts[k]) for k in ROLES if counts.get(k)))
    if args.standards:
        print("  standard series: %s" % ", ".join(args.standards))
    print("  filled %s, %s%s, seed %d"
          % ("across rows" if args.by == "row" else "down columns",
             "randomised" if args.order == "random" else "in the order read",
             ", edge left free" if args.edge_free else "", args.seed))
    if touching:
        print("  %d touching pair(s) of wells hold the same sample -- the randomisation could "
              "not do better in %d tries; raise --tries or free the edge" % (touching, args.tries))
    else:
        print("  no two touching wells hold the same sample")
    if not args.edge_free and counts.get("empty", 0) >= 2 * (rows + cols) - 4:
        print("  the outer ring is in use and there were wells to spare: --edge-free keeps "
              "what evaporates fastest out of the experiment")
    pre = shared_prefix(grid)
    if pre:
        print("  the picture's labels drop the prefix every sample name shares, %r" % pre)
    print(args.out)

    if args.png:
        draw(grid, rows, cols, args, pre)
        print(args.png)


def draw(grid, rows, cols, args, prefix=""):
    import matplotlib
    matplotlib.use("Agg")
    matplotlib.rcParams["font.family"] = "DejaVu Sans"     # bundled; the system scan hangs
    import matplotlib.pyplot as plt
    from matplotlib.patches import Circle

    colour = {"sample": "#f0943c", "standard": "#9fc0e8", "blank": "#2f6fab", "empty": "#e8e8e8"}
    fig, ax = plt.subplots(figsize=(1.0 * cols + 2.2, 0.85 * rows + 2.0))
    for i in range(rows * cols):
        r, c = divmod(i, cols)
        it = grid[i]
        role = it[0] if it else "empty"
        ax.add_patch(Circle((c, -r), 0.44, facecolor=colour[role], edgecolor="#808080",
                            linewidth=0.6, zorder=2))
        if it:
            short = it[1][len(prefix):] if it[0] == "sample" and prefix else it[1]
            label = short if len(short) <= 9 else short[:8] + "…"
            ax.text(c, -r, "%s\n%s" % (label, it[3]), ha="center", va="center",
                    fontsize=5.5, zorder=3)
    ax.set_xlim(-0.8, cols - 0.2)
    ax.set_ylim(-rows + 0.2, 0.8)
    ax.set_xticks(range(cols))
    ax.set_xticklabels([str(c + 1) for c in range(cols)])     # wells are 1-based: A1, not A0
    ax.set_yticks([-r for r in range(rows)])
    ax.set_yticklabels([well_name(r, 0)[:-1] for r in range(rows)])
    ax.xaxis.set_ticks_position("top")
    for s in ax.spines.values():
        s.set_visible(False)
    ax.tick_params(length=0)
    ax.set_aspect("equal")
    ax.set_title("%s -- %d-well layout, seed %d"
                 % (os.path.basename(args.samples), args.format, args.seed), pad=24)
    seen = [k for k in ROLES if any((g[0] if g else "empty") == k for g in grid)]
    ax.legend(handles=[plt.Line2D([], [], marker="o", linestyle="", markersize=9,
                                  markerfacecolor=colour[k], markeredgecolor="#808080", label=k)
                       for k in seen],
              loc="lower center", bbox_to_anchor=(0.5, -0.12), ncol=len(seen), frameon=False)
    fig.tight_layout()
    fig.savefig(args.png, dpi=150, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
