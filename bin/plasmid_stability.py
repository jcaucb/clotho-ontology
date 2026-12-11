#!/usr/bin/env python3
"""A plasmid's loss rate per generation, inferred from colony counts, with an interval.

Built 2026-12-11. DIY on NumPy, SciPy and matplotlib, pinned by the execution block in
sharables/plasmid/stability.json. Inspired by StabilityToolkit (Rudolph et al.), which does
maximum-likelihood inference on stability assays but is R, and by the textbook estimator
p = 1 - (retained/total)^(1/generations), which this starts from and then puts an interval on.
No upstream code is copied; nothing here is installed from either.

    plasmid_stability.py <counts.csv> --out <file.png> [--generations N] [--root <name>]
                         [--level 0.95]

The table is one row per plate or pick, with columns for the construct's name, how many colonies
carried the plasmid and how many had lost it (or a total), and the generations of unselected
growth those colonies came through. Column names are matched loosely: name/construct/mutant_id/
plasmid/strain; retained/retained_count/carrying/blue/fluorescent; lost/lost_count/white; and
total/total_count/colonies; generations/gens/doublings.

The model is the one the assay implies and nothing more: each division loses the plasmid with
probability p, independently, so the chance a colony still carries it after n generations is
(1-p)^n. Replicates of one construct are pooled by likelihood, the interval is the profile
likelihood one (not a normal approximation, which fails at the zero-loss end this assay keeps
producing), and a construct where nothing was lost gets an UPPER BOUND, not a rate of zero.
"""
import argparse
import csv
import math
import os
import sys

ALIASES = {
    "name": ["name", "construct", "mutant_id", "plasmid", "strain", "sample", "id"],
    "retained": ["retained", "retained_count", "carrying", "plus", "blue", "fluorescent", "red"],
    "lost": ["lost", "lost_count", "white", "minus", "cured"],
    "total": ["total", "total_count", "colonies", "n", "counted"],
    "generations": ["generations", "generation", "gens", "doublings", "n_generations"],
}


def column(header, kind):
    low = {h.strip().lower(): h for h in header}
    for a in ALIASES[kind]:
        if a in low:
            return low[a]
    return None


def read(path, generations):
    """-> {name: [(retained, total, generations)]}, in the order the names first appear."""
    with open(path, newline="", errors="replace") as fh:
        rows = list(csv.DictReader(fh))
    if not rows:
        raise SystemExit(f"{path}: no rows")
    header = list(rows[0].keys())
    cname = column(header, "name")
    cret = column(header, "retained")
    clost = column(header, "lost")
    ctot = column(header, "total")
    cgen = column(header, "generations")
    if cname is None or cret is None or (clost is None and ctot is None):
        raise SystemExit(
            f"{path}: need a name column, a retained column and either lost or total; "
            f"found {header}. Names are matched loosely (see --help).")
    if cgen is None and generations is None:
        raise SystemExit(
            f"{path}: no generations column, so say how many generations of unselected growth "
            "the colonies came through with --generations. A 1:1000 dilution grown back to "
            "saturation is about 10.")

    out = {}
    for i, row in enumerate(rows, start=2):
        try:
            ret = int(float(row[cret]))
            tot = (int(float(row[ctot])) if ctot and row.get(ctot) not in (None, "")
                   else ret + int(float(row[clost])))
            gen = float(row[cgen]) if cgen and row.get(cgen) not in (None, "") else generations
        except (TypeError, ValueError):
            print(f"line {i}: SKIPPED, a count or generation is not a number", file=sys.stderr)
            continue
        if tot <= 0 or ret < 0 or ret > tot:
            print(f"line {i}: SKIPPED, {ret} of {tot} is not a count", file=sys.stderr)
            continue
        if gen is None or gen <= 0:
            print(f"line {i}: SKIPPED, generations must be positive", file=sys.stderr)
            continue
        out.setdefault(row[cname].strip(), []).append((ret, tot, gen))
    if not out:
        raise SystemExit(f"{path}: no usable rows")
    return out


def loglik(p, picks):
    """Sum of binomial log-likelihoods for loss probability p per generation."""
    if p <= 0:
        p = 1e-12
    if p >= 1:
        p = 1 - 1e-12
    total = 0.0
    for ret, tot, gen in picks:
        r = (1 - p) ** gen                      # chance one colony still carries it
        r = min(max(r, 1e-300), 1 - 1e-15)
        total += ret * math.log(r) + (tot - ret) * math.log(1 - r)
    return total


def fit(picks, level):
    """-> (p-hat, low, high, 'bound' when nothing was lost). Profile likelihood interval."""
    from scipy.optimize import minimize_scalar
    from scipy.stats import chi2

    lost = sum(tot - ret for ret, tot, _ in picks)
    if lost == 0:
        best = 0.0
    else:
        r = minimize_scalar(lambda p: -loglik(p, picks), bounds=(1e-9, 1 - 1e-9),
                            method="bounded", options={"xatol": 1e-10})
        best = float(r.x)
    cut = loglik(best, picks) - chi2.ppf(level, 1) / 2.0

    def edge(lo, hi):
        for _ in range(200):
            mid = (lo + hi) / 2
            if loglik(mid, picks) > cut:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    low = 0.0 if best <= 0 or loglik(1e-12, picks) > cut else edge(best, 1e-12)
    high = edge(best, 1 - 1e-12) if loglik(1 - 1e-12, picks) <= cut else 1.0
    return best, low, high, lost == 0


def draw(fits, root, level, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    names = list(fits)
    fig, ax = plt.subplots(figsize=(8, 0.6 * len(names) + 2.0))
    for y, name in enumerate(names):
        p, lo, hi, bound, picks = fits[name]
        colour = "#c00000" if name == root else "#2e75b6"
        ax.plot([lo, hi], [y, y], color=colour, linewidth=2.0, solid_capstyle="butt")
        if bound:
            ax.plot([hi], [y], marker="<", color=colour, markersize=7)
        else:
            ax.plot([p], [y], marker="o", color=colour, markersize=6)
    if root in fits:
        rp = fits[root][0]
        ax.axvline(rp, color="#c00000", linewidth=0.8, linestyle=":")
    ax.set_yticks(range(len(names)))
    ax.set_yticklabels([f"{n} ({sum(t for _, t, _ in fits[n][4])} colonies)" for n in names],
                       fontsize=9)
    ax.invert_yaxis()
    ax.set_xscale("symlog", linthresh=1e-4)
    ax.set_xlim(left=0)
    ax.set_xlabel("loss probability per generation")
    ax.set_title(f"Plasmid loss rate with {int(level * 100)}% profile-likelihood intervals"
                 + (f"; dotted line is {root}" if root in fits else ""), fontsize=10, loc="left")
    ax.grid(axis="x", color="#dddddd", linewidth=0.6)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("counts")
    ap.add_argument("--out", required=True)
    ap.add_argument("--generations", type=float,
                    help="generations of unselected growth, when the table does not say")
    ap.add_argument("--root", help="the construct everything else is compared against")
    ap.add_argument("--level", type=float, default=0.95)
    args = ap.parse_args()

    picks_by_name = read(args.counts, args.generations)
    if args.root and args.root not in picks_by_name:
        raise SystemExit(f"--root {args.root} is not a construct in this table: "
                         + ", ".join(picks_by_name))

    fits = {}
    for name, picks in picks_by_name.items():
        p, lo, hi, bound = fit(picks, args.level)
        fits[name] = (p, lo, hi, bound, picks)

    gens = sorted({g for picks in picks_by_name.values() for _, _, g in picks})
    print(f"loss probability per generation, {int(args.level * 100)}% profile-likelihood "
          f"intervals; {len(fits)} construct(s), "
          + ("%g generations" % gens[0] if len(gens) == 1
             else f"generations {min(gens):g}-{max(gens):g}"))
    for name, (p, lo, hi, bound, picks) in fits.items():
        colonies = sum(t for _, t, _ in picks)
        kept = sum(r for r, _, _ in picks)
        head = f"{name}: {kept}/{colonies} colonies kept it over {len(picks)} pick(s)"
        if bound:
            print(f"{head}; nothing lost, so a rate of 0 is not a measurement: "
                  f"loss < {hi:.4g} per generation at {int(args.level * 100)}%")
        else:
            print(f"{head}; loss {p:.4g} per generation ({lo:.4g} to {hi:.4g})")
        if colonies < 50:
            print(f"    {colonies} colonies is a thin count: the interval is wide and the "
                  "ranking below it is weak")
    if args.root:
        rp, rlo, rhi, rbound, _ = fits[args.root]
        print(f"against {args.root}:")
        for name, (p, lo, hi, bound, _) in fits.items():
            if name == args.root:
                continue
            if lo > rhi:
                print(f"    {name}: loses it FASTER (intervals do not overlap)")
            elif hi < rlo:
                print(f"    {name}: loses it SLOWER (intervals do not overlap)")
            else:
                print(f"    {name}: not told apart from {args.root} by these counts "
                      "(intervals overlap)")

    draw(fits, args.root, args.level, args.out)
    print(args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
