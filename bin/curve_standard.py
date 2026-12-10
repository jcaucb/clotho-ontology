#!/usr/bin/env python3
"""A standard curve fitted to an assay's known standards, and the unknowns read off it.

Built 2026-12-10, DIY on numpy (BSD-3-Clause), SciPy (BSD-3-Clause) and matplotlib (PSF-based),
pinned by the execution block in sharables/assay/standard-curve.json. Inspired by bio-curve-fit
(Ganymede Bio, MIT), whose limit of detection from the replicate spread of the lowest standard
is the one taken here; it was not wrapped, because it fits only four- and five-parameter
logistics, where a teaching lab's Bradford, BCA, reducing-sugar and OD-to-cells curves are read
on a line, and it brings pandas and scikit-learn for one curve_fit call. No code is copied.

    curve_standard.py <table.csv|.tsv> --out <file.png> [--model linear|4pl] [--range auto|all]
                      [--upto <conc>] [--weight auto|none|relative] [--units <label>] [--name COL] [--conc COL] [--signal COL]

One row per well (replicates are repeated rows). A row whose concentration is a number is a
standard; a row with the concentration empty is an unknown, grouped by its name. Columns are
found by name (sample/name/well, conc/concentration/known, signal/absorbance/od/fluorescence/
value) unless given.

--range auto (the default) fits the standards from the lowest concentration up to where the mean
signal stops moving in the direction it started (an assay that saturates or turns back), and
lists the levels it left out; --range all fits every standard.
"""
import argparse
import csv
import math
import os
import sys
import tempfile

NAME = ("sample", "name", "well", "id", "label")
CONC = ("conc", "concentration", "known", "standard", "x")
SIGNAL = ("signal", "absorbance", "abs", "od", "fluorescence", "value", "reading", "y")


def pick(header, given, names, what):
    low = [h.strip().lower() for h in header]
    if given:
        if given in header:
            return header.index(given)
        sys.exit(f"curve_standard: no column '{given}' (columns: {', '.join(header)})")
    for n in names:
        for i, h in enumerate(low):
            if h == n or h.startswith(n + " ") or h.startswith(n + "("):
                return i
    sys.exit(f"curve_standard: no {what} column found (columns: {', '.join(header)}); "
             f"name it with --{what}")


def num(s):
    s = (s or "").strip()
    if not s:
        return None
    try:
        return float(s)
    except ValueError:
        return "bad"


def read(path, a):
    if not os.path.isfile(path):
        sys.exit(f"curve_standard: no such file: {path}")
    text = open(path, newline="", encoding="utf-8-sig").read()
    delim = "\t" if text.split("\n")[0].count("\t") > text.split("\n")[0].count(",") else ","
    rows = [r for r in csv.reader(text.splitlines(), delimiter=delim) if any(c.strip() for c in r)]
    if len(rows) < 2:
        sys.exit(f"curve_standard: {path} holds no rows under a header")
    head, body = rows[0], rows[1:]
    ni, ci, si = (pick(head, a.name, NAME, "name"), pick(head, a.conc, CONC, "conc"),
                  pick(head, a.signal, SIGNAL, "signal"))
    std, unk = {}, {}
    for k, r in enumerate(body, 2):
        r = r + [""] * (len(head) - len(r))
        c, s = num(r[ci]), num(r[si])
        if s is None:
            continue                                  # an empty well
        if c == "bad" or s == "bad":
            sys.exit(f"curve_standard: line {k}: not a number in '{r[ci]}' or '{r[si]}'")
        if c is None:
            unk.setdefault(r[ni].strip() or f"line {k}", []).append(s)
        else:
            std.setdefault(c, []).append(s)
    if len(std) < 2:
        sys.exit(f"curve_standard: {len(std)} standard concentration(s); a curve needs at least 2")
    return head[ci], head[si], std, unk


def mean_sd(v):
    m = sum(v) / len(v)
    sd = math.sqrt(sum((x - m) ** 2 for x in v) / (len(v) - 1)) if len(v) > 1 else 0.0
    return m, sd


def choose_range(levels, how):
    """-> (used levels, [(level, reason)] left out). levels: [(conc, mean, sd, n)] by conc."""
    if how == "all" or len(levels) < 3:
        return levels, []
    d0 = 1 if levels[1][1] > levels[0][1] else -1
    used = levels[:2]
    for i in range(2, len(levels)):
        step = (levels[i][1] - levels[i - 1][1]) * d0
        if step <= 0:
            why = "the signal turns back" if step < 0 else "the signal stops changing"
            return used, [(lv, f"{why} after {fmt(levels[i - 1][0])}") for lv in levels[i:]]
        used.append(levels[i])
    return used, []


def fmt(x):
    x = round(x, 9)
    if x == 0:
        return "0"
    return f"{x:.4g}"


def fit(model, xs, ys, weighted):
    import numpy as np
    x, y = np.array(xs, float), np.array(ys, float)
    # relative weighting: each well's residual counted as a fraction of its signal, so a
    # dilution series over decades is fitted at every level and not only at its top
    sigma = np.maximum(np.abs(y), 1e-9 * max(np.abs(y).max(), 1e-12)) if weighted else None
    if model == "linear":
        m, b = np.polyfit(x, y, 1, w=None if sigma is None else 1 / sigma)
        f = lambda c: m * np.asarray(c, float) + b           # noqa: E731
        inv = lambda s: (np.asarray(s, float) - b) / m        # noqa: E731
        desc = f"signal = {m:.5g} * conc + {b:.5g}"
        k = 2
    else:
        from scipy.optimize import curve_fit

        def four(c, A, B, C, D):
            c = np.maximum(np.asarray(c, float), 0)
            return D + (A - D) / (1 + (c / C) ** B)
        pos = x[x > 0]
        p0 = [y[np.argmin(x)], 1.0, float(np.median(pos)) if len(pos) else 1.0, y[np.argmax(x)]]
        try:
            (A, B, C, D), _ = curve_fit(four, x, y, p0=p0, maxfev=20000, sigma=sigma,
                                        bounds=([-np.inf, 0.05, 1e-12, -np.inf],
                                                [np.inf, 20, np.inf, np.inf]))
        except RuntimeError as e:
            sys.exit(f"curve_standard: the 4PL fit did not converge ({e}); try --model linear")
        f = lambda c: four(c, A, B, C, D)                     # noqa: E731

        def inv(s):
            s = np.asarray(s, float)
            with np.errstate(all="ignore"):
                r = (A - D) / (s - D) - 1
                return np.where(r > 0, C * r ** (1 / B), np.nan)
        desc = f"4PL: bottom A={A:.5g}, slope B={B:.4g}, midpoint C={C:.5g}, top D={D:.5g}"
        k = 4
    pred = f(x)
    ss_res = float(((y - pred) ** 2).sum())
    ss_tot = float(((y - y.mean()) ** 2).sum())
    r2 = 1 - ss_res / ss_tot if ss_tot else float("nan")
    return f, inv, desc, r2, k


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("table")
    p.add_argument("--out", required=True)
    p.add_argument("--model", choices=("linear", "4pl"), default="linear")
    p.add_argument("--range", choices=("auto", "all"), default="auto", dest="how")
    p.add_argument("--weight", choices=("auto", "none", "relative"), default="auto",
                   help="auto: relative (1/signal) when the nonzero standards span more than 10-fold")
    p.add_argument("--upto", type=float, help="fit only standards at or below this concentration")
    p.add_argument("--units", default="")
    p.add_argument("--name")
    p.add_argument("--conc")
    p.add_argument("--signal")
    a = p.parse_args(argv)

    conc_col, sig_col, std, unk = read(a.table, a)
    u = f" {a.units}" if a.units else ""
    levels = [(c, *mean_sd(v), len(v)) for c, v in sorted(std.items())]
    used, dropped = choose_range(levels, a.how)
    if a.upto is not None:
        dropped = [(lv, f"above --upto {fmt(a.upto)}") for lv in used if lv[0] > a.upto] + dropped
        used = [lv for lv in used if lv[0] <= a.upto]
    n_wells = sum(len(v) for v in std.values())
    print(f"{len(levels)} standard level(s), {n_wells} well(s); {len(unk)} unknown(s); "
          f"concentration from '{conc_col}', signal from '{sig_col}'")
    for c, m, sd, n in levels:
        cv = f", CV {100 * sd / abs(m):.0f}%" if n > 1 and m else ""
        print(f"    standard {fmt(c)}{u}: mean {m:.4g}, SD {sd:.2g} (n={n}{cv})")
    rising = used[-1][1] > used[0][1]
    print(f"signal {'rises' if rising else 'falls'} with concentration over "
          f"{fmt(used[0][0])}-{fmt(used[-1][0])}{u}")
    for lv, why in dropped:
        print(f"    left out {fmt(lv[0])}{u}: {why}"
              + ("" if why.startswith("above --upto") else " (--range all fits it)"))
    if len(used) < 2:
        sys.exit("curve_standard: fewer than 2 standard levels left to fit")
    xs = [c for c, *_ in used for _ in std[c]]
    ys = [s for c, *_ in used for s in std[c]]
    if a.model == "4pl" and len(used) < 5:
        sys.exit(f"curve_standard: a 4PL needs at least 5 standard levels; {len(used)} in range")
    pos = [c for c, *_ in used if c > 0]
    weighted = {"none": False, "relative": True}.get(a.weight, len(pos) > 1 and max(pos) / min(pos) > 10)
    f, inv, desc, r2, k = fit(a.model, xs, ys, weighted)
    wtxt = "weighted 1/signal" if weighted else "unweighted"
    print(f"fit ({a.model}, {wtxt}, {len(used)} levels, {len(xs)} wells): {desc}; R^2 {r2:.4f}")
    if len(used) == 2:
        print("    a line through 2 levels: whether the assay is linear between them cannot be seen")
    elif len(used) == k:
        print(f"    {k} parameters through {k} levels: the curve passes through every mean and R^2 says nothing")
    span = abs(used[-1][1] - used[0][1]) or 1.0
    misfit = []
    for c, m, sd, n in used:
        back = float(inv(m))
        err = ""
        if c != 0 and math.isfinite(back):
            err = f" ({100 * (back - c) / c:+.0f}%)"
        # a level misfits when its mean sits further from the curve than its replicates' noise
        # explains (3 standard errors, never less than 5% of its mean or 0.5% of the span)
        noise = max(3 * sd / math.sqrt(n) if n > 1 else 0.0, 0.05 * abs(m), 0.005 * span)
        off = abs(float(f(c)) - m)
        if off > noise:
            misfit.append(fmt(c))
            err += f"  misfit: its mean is {off:.3g} from the curve, noise {noise:.2g}"
        print(f"    standard {fmt(c)}{u} reads back as {fmt(back)}{err}")
    if misfit:
        print(f"    POOR FIT at {', '.join(misfit)}{u}: the {a.model} model does not pass through these "
              "standards within their noise, so the unknowns below are rough"
              + ("; fit the lower standards only (--upto <conc>) or, with 5 levels or more, --model 4pl"
                 if a.model == "linear" else ""))

    # limit of detection: the lowest standard's mean plus (or minus) 3 SD of its replicates
    c0, m0, sd0, n0 = used[0]
    lod = None
    if n0 > 1 and sd0 > 0:
        # 3 SD of the lowest standard's replicates beyond the curve's value there, read back
        lod_sig = float(f(c0)) + (3 * sd0 if rising else -3 * sd0)
        lod = float(inv(lod_sig))
        if not math.isfinite(lod):
            lod = None
            print(f"limit of detection: not estimated (3 SD above the {fmt(c0)}{u} standard is off the curve)")
        else:
            print(f"limit of detection: {fmt(lod)}{u} (signal {lod_sig:.4g}: the curve at {fmt(c0)}{u} "
                  f"{'+' if rising else '-'} 3 SD of that standard's {n0} replicates)")
            if len(used) > 1 and used[1][3] > 1 and used[1][2] > 3 * sd0:
                print(f"    optimistic: the next standard ({fmt(used[1][0])}{u}) scatters with SD "
                      f"{used[1][2]:.2g}, over 3 times the {fmt(c0)}{u} standard's {sd0:.2g}, so "
                      "the noise near the floor is larger than this limit assumes")
    else:
        print(f"limit of detection: not estimated (the {fmt(c0)}{u} standard has no replicates)")

    lo_s, hi_s = sorted((used[0][1], used[-1][1]))
    read_back = []
    for name, v in unk.items():
        m, sd = mean_sd(v)
        c = float(inv(m))
        flags = []
        if math.isnan(c):
            flags.append("off the curve: no concentration gives this signal")
        else:
            if m < lo_s or m > hi_s:
                flags.append("outside the standards' signal range: extrapolated")
            if lod is not None and (c < lod):
                flags.append("below the limit of detection")
            if c < used[0][0]:
                flags.append("below the lowest standard")
        if any("turns back" in why or "stops changing" in why for _, why in dropped):
            turn = [used[-1][1]] + [lv[1] for lv, _ in dropped]
            if min(turn) <= m <= max(turn):
                flags.append(f"the same signal is read above {fmt(used[-1][0])}{u}, where the "
                             "standards turn back: dilute and re-read to tell which")
        rep = f" ± {sd:.2g}" if len(v) > 1 else ""
        cs = "n/a" if math.isnan(c) else f"{fmt(c)}{u}"
        print(f"unknown {name}: signal {m:.4g}{rep} (n={len(v)}) -> {cs}"
              + (f"  [{'; '.join(flags)}]" if flags else ""))
        read_back.append((name, m, c, bool(flags)))
    draw(a.out, levels, used, dropped, std, f, read_back, lod, a.units, conc_col, sig_col, a.model)
    print(a.out)


def draw(out, levels, used, dropped, std, f, read_back, lod, units, conc_col, sig_col, model):
    os.environ["MPLCONFIGDIR"] = tempfile.mkdtemp(prefix="curve-standard-")
    # the macOS system-font scan hangs with nobody logged in; bundled fonts only
    os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    fig, ax = plt.subplots(figsize=(7, 4.6))
    used_c = {c for c, *_ in used}
    for c, m, sd, n in levels:
        inside = c in used_c
        col = "#1f4e9a" if inside else "#999999"
        ax.scatter([c] * len(std[c]), std[c], s=14, color=col, alpha=0.5, zorder=3)
        ax.errorbar([c], [m], yerr=[sd], fmt="o", ms=7, color=col,
                    mfc=col if inside else "white", capsize=3, zorder=4)
    x0, x1 = used[0][0], used[-1][0]
    pos = [c for c, *_ in levels if c > 0]
    logs = len(pos) > 1 and max(pos) / min(pos) > 10
    if logs:
        # a dilution series over decades: symmetric-log axes keep the zero standard and the
        # bottom of the curve in view
        xx = np.concatenate([[x0], np.geomspace(max(x0, min(pos)), x1, 300)])
    else:
        xx = np.linspace(x0, x1, 200)
    ax.plot(xx, f(xx), color="#1f4e9a", lw=1.6, zorder=2, label=f"fit ({model})")
    if dropped:
        ax.axvspan(x1, max(c for c, *_ in levels) * 1.05, color="#eeeeee", zorder=0,
                   label="left out of the fit")
    if lod is not None and np.isfinite(lod):
        ax.axvline(lod, color="#b07000", ls=":", lw=1, label="limit of detection")
    first = True
    for name, m, c, flagged in read_back:
        if not np.isfinite(c):
            ax.axhline(m, color="#c0392b", ls=":", lw=0.8)
            continue
        ax.scatter([c], [m], marker="X" if flagged else "D", s=46, color="#c0392b", zorder=5,
                   label="unknowns" if first else None)
        ax.annotate(name, (c, m), textcoords="offset points", xytext=(5, 4), fontsize=7,
                    color="#c0392b")
        first = False
    pos = [c for c, *_ in levels if c > 0]
    logs = len(pos) > 1 and max(pos) / min(pos) > 10
    y0 = 0.0 if logs else ax.get_ylim()[0]
    for name, m, c, flagged in read_back:
        if np.isfinite(c):
            ax.plot([c, c], [y0, m], color="#c0392b", ls=":", lw=0.8, zorder=1)
    ax.set_ylim(bottom=y0)
    if logs:
        sig = [abs(m) for c, m, *_ in levels if c > 0 and m]
        ax.set_xscale("symlog", linthresh=min(pos))
        ax.set_yscale("symlog", linthresh=min(sig) if sig else 1)
        ax.set_xlim(left=0)
        ax.set_ylim(bottom=0)
    ax.set_xlabel(conc_col + (f" ({units})" if units and units not in conc_col else ""), fontsize=9)
    ax.set_ylabel(sig_col, fontsize=9)
    ax.tick_params(labelsize=8)
    ax.legend(fontsize=7, frameon=False)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
