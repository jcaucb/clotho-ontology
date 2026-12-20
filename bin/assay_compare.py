#!/usr/bin/env python3
"""Measured groups compared against a control, with the difference, its interval, and the points.

A WRAPPER, written 2026-12-20. The effect sizes, the bootstrap BCa confidence intervals, the
permutation test and the estimation plot are DABEST (Ho, Tumkaya, Aryal, Choi & Claridge-Chang,
"Moving beyond P values: data analysis with estimation graphics", Nature Methods 16, 565-566
(2019); https://github.com/ACCLAB/DABEST-python, Apache-2.0), pinned by the execution block in
sharables/assay/compare.json. No upstream code is copied.

    assay_compare.py <table.csv|.tsv> --out <file.png> [--control NAME] [--group COL]
                     [--value COL] [--effect mean|median|hedges|cohens] [--paired --id COL]
                     [--order A,B,C] [--value-label TEXT] [--title TEXT]

One row per reading. A group (a plasmid, a strain, a condition, a treatment) is compared with
one control group: every other group is measured against it, which is the comparison a bench
experiment is actually built to make.

Columns are found by name (group/sample/strain/plasmid/construct/condition/treatment/name,
value/response/signal/od/fluorescence/reading/measurement/count) unless given on the command
line.
"""
import argparse
import csv
import math
import os
import sys

os.environ.setdefault("SKIP_NUMBA_COMPILE", "1")  # the precompile banner is not our output

GROUP = ("group", "sample", "strain", "plasmid", "construct", "condition", "treatment",
         "genotype", "variant", "name", "label", "id")
VALUE = ("value", "response", "signal", "absorbance", "abs", "od", "od600", "fluorescence",
         "reading", "measurement", "activity", "rate", "count", "y")
CONTROL_NAMES = ("control", "negative control", "wt", "wild type", "wild-type", "parent",
                 "untreated", "vector", "empty vector", "mock", "blank", "reference")

EFFECTS = {"mean": ("mean_diff", "mean difference"),
           "median": ("median_diff", "median difference"),
           "hedges": ("hedges_g", "Hedges' g"),
           "cohens": ("cohens_d", "Cohen's d")}

MIN_N = 3  # below this there is nothing to resample: an interval would be decoration


def pick(header, given, names, what):
    low = [h.strip().lower() for h in header]
    if given:
        if given in header:
            return header.index(given)
        sys.exit(f"assay_compare: no column '{given}' (columns: {', '.join(header)})")
    for n in names:
        if n in low:
            return low.index(n)
    for i, h in enumerate(low):
        for n in names:
            if n in h.split() or h.startswith(n + " ") or h.startswith(n + "("):
                return i
    sys.exit(f"assay_compare: no {what} column found among {', '.join(header)}; "
             f"name it with --{what}")


def read_table(path, args):
    with open(path, newline="", encoding="utf-8-sig") as fh:
        head = fh.read(4096)
        fh.seek(0)
        delim = "\t" if head.count("\t") > head.count(",") else ","
        rows = list(csv.reader(fh, delimiter=delim))
    rows = [r for r in rows if any(c.strip() for c in r)]
    if len(rows) < 2:
        sys.exit(f"assay_compare: {path} has no rows under its header")
    header = [c.strip() for c in rows[0]]
    gi = pick(header, args.group, GROUP, "group")
    vi = pick(header, args.value, VALUE, "value")
    ii = pick(header, args.id, ("id", "isolate", "colony", "pick", "replicate", "well",
                                "subject", "clone"), "id") if args.paired else None
    out, dropped = [], 0
    for r in rows[1:]:
        if len(r) <= max(gi, vi):
            dropped += 1
            continue
        g = r[gi].strip()
        try:
            v = float(r[vi].strip())
        except ValueError:
            dropped += 1
            continue
        if not g or not math.isfinite(v):
            dropped += 1
            continue
        out.append((g, v, r[ii].strip() if ii is not None and len(r) > ii else ""))
    return header[gi], header[vi], out, dropped


def choose_control(groups, given):
    if given:
        if given not in groups:
            sys.exit(f"assay_compare: no group '{given}' (groups: {', '.join(groups)})")
        return given, "named with --control"
    for g in groups:
        if g.strip().lower() in CONTROL_NAMES:
            return g, "chosen because its name says so"
    return groups[0], "the first group in the file; name another with --control"


def holm(pvals):
    """Holm-Bonferroni, step-down. Returns adjusted p in the input order."""
    order = sorted(range(len(pvals)), key=lambda i: pvals[i])
    adj, running = [0.0] * len(pvals), 0.0
    for rank, i in enumerate(order):
        running = max(running, (len(pvals) - rank) * pvals[i])
        adj[i] = min(1.0, running)
    return adj


def sig(x, digits=3):
    if x == 0 or not math.isfinite(x):
        return f"{x:g}"
    return f"{round(x, max(0, digits - 1 - int(math.floor(math.log10(abs(x)))))):g}"


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("table")
    p.add_argument("--out", required=True, help="PNG to write (overwritten)")
    p.add_argument("--control", help="the group every other is compared with")
    p.add_argument("--group", help="column holding the group name")
    p.add_argument("--value", help="column holding the measurement")
    p.add_argument("--id", help="column identifying the subject, for --paired")
    p.add_argument("--paired", action="store_true",
                   help="each subject measured in every group (before/after, same colony)")
    p.add_argument("--effect", choices=sorted(EFFECTS), default="mean")
    p.add_argument("--order", help="comma-separated group order; others are dropped")
    p.add_argument("--value-label", help="y axis label")
    p.add_argument("--title")
    args = p.parse_args()

    if args.paired and not args.id:
        sys.exit("assay_compare: --paired needs --id naming the column that identifies the "
                 "subject measured in both groups")

    gcol, vcol, rows, dropped = read_table(args.table, args)
    if not rows:
        sys.exit(f"assay_compare: no readable rows in {args.table}")

    seen = []
    for g, _, _ in rows:
        if g not in seen:
            seen.append(g)
    if args.order:
        want = [g.strip() for g in args.order.split(",") if g.strip()]
        missing = [g for g in want if g not in seen]
        if missing:
            sys.exit(f"assay_compare: --order names group(s) not in the table: "
                     f"{', '.join(missing)}")
        seen = want
        rows = [r for r in rows if r[0] in want]

    control, why = choose_control(seen, args.control)
    counts = {g: sum(1 for r in rows if r[0] == g) for g in seen}

    print(f"{len(rows)} readings, {len(seen)} group(s), columns {gcol}, {vcol}; "
          f"control group \"{control}\" ({why})")
    if dropped:
        print(f"{dropped} row(s) left out: value not a number, or the row was short")

    thin = [g for g in seen if counts[g] < MIN_N]
    for g in thin:
        print(f"  LEFT OUT: {g} has {counts[g]} reading(s); under {MIN_N} there is nothing to "
              f"resample, so an interval would be decoration")
    if control in thin:
        sys.exit(f"assay_compare: the control group \"{control}\" has {counts[control]} "
                 f"reading(s), too few to compare anything with")
    tests = [g for g in seen if g != control and g not in thin]
    if not tests:
        sys.exit("assay_compare: no group left to compare with the control")

    import matplotlib
    matplotlib.use("Agg")
    import pandas as pd
    import dabest

    df = pd.DataFrame([{gcol: g, vcol: v, "subject": s} for g, v, s in rows
                       if g == control or g in tests])
    loaded = dabest.load(df, idx=tuple([control] + tests), x=gcol, y=vcol,
                         paired="baseline" if args.paired else None,
                         id_col="subject" if args.paired else None)
    attr, effect_name = EFFECTS[args.effect]
    result = getattr(loaded, attr)
    table = result.results

    print(f"effect size: {effect_name}, with a bias-corrected and accelerated bootstrap 95% "
          f"interval from 5000 resamples (seed 12345)")
    print(f"test: two-sided permutation test, 5000 reshuffles, Holm-corrected across "
          f"{len(tests)} comparison(s)"
          + ("; PAIRED, each subject compared with itself" if args.paired else ""))

    # 5000 reshuffles cannot resolve a p below 1/5000; a reported 0 means "none of them",
    # which is a floor, not a zero, and is printed as one.
    floor = 1.0 / 5000
    praw = [float(table["pvalue_permutation"][i]) for i in range(len(table))]
    padj = holm([max(p, floor) for p in praw])
    def pstr(p, adjusted=None):
        v = adjusted if adjusted is not None else p
        return ("<" if p == 0 else "") + f"{max(v, floor) if p == 0 else v:.4g}"
    flags = []
    for i in range(len(table)):
        g = str(table["test"][i])
        d, lo, hi = (float(table["difference"][i]), float(table["bca_low"][i]),
                     float(table["bca_high"][i]))
        print(f"{g} vs {control}: {effect_name} {sig(d)} (95% CI {sig(lo)} to {sig(hi)}), "
              f"n {counts[g]} vs {counts[control]}; permutation p {pstr(praw[i])}, "
              f"Holm-adjusted {pstr(praw[i], padj[i])}")
        if lo <= 0 <= hi:
            flags.append(f"  INTERVAL SPANS ZERO: {g} and {control} are not told apart by this "
                         f"experiment; that is not a demonstration that they are the same")
        if min(counts[g], counts[control]) < 5:
            flags.append(f"  FEW READINGS: {g} has {counts[g]} and {control} {counts[control]}; "
                         f"the smallest permutation p reachable here is limited by how few ways "
                         f"the readings can be reshuffled")
    for line in flags:
        print(line)

    # Every reading has to be ON the picture: dabest drops swarm points that will not fit the
    # column, so the figure is widened with the group count and the marker kept small.
    fig = result.plot(raw_marker_size=3,
                      fig_size=(max(6.0, 2.0 * (len(tests) + 1)), 6.0),
                      raw_label=args.value_label or vcol,
                      contrast_label=f"{effect_name} from {control}",
                      float_contrast=len(tests) == 1)
    fig.suptitle(args.title or f"{vcol} by {gcol}, against {control}", y=1.02)
    out = os.path.abspath(args.out)
    fig.savefig(out, dpi=140, bbox_inches="tight")
    print(out)


if __name__ == "__main__":
    main()
