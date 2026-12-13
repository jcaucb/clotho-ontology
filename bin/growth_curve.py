#!/usr/bin/env python3
"""A growth curve fitted: lag, maximum specific growth rate, doubling time and carrying capacity.

Built 2026-12-13. DIY on NumPy, SciPy and matplotlib, pinned by the execution block in
sharables/assay/growth.json. Inspired by growthcurves (biosustain, GPL-3.0, so not wrapped and
nothing copied), whose two families of estimate this keeps side by side, and by Zwietering et al.
1990 (Appl Environ Microbiol 56:1875), whose reparameterised Gompertz model is the parametric fit.
croissance (Apache-2.0) was tried and not used: on a 12-point curve it read the whole bend into
stationary phase as one growth phase and reported a fifth of the true rate.

    growth_curve.py <run.csv> --out <file.png> [--time COLUMN] [--time-unit min|h|s]
                    [--blank COLUMN | --blank-od OD] [--window HOURS] [--floor OD]

The table is a plate reader's kinetic export laid flat: one time column, then one column per
well or flask. Wells are grouped into strains by name: 'parent rep1', 'parent_r2', 'parent #3'
and three columns all headed 'parent' are one strain with three replicates. Columns whose name
contains 'blank' are the blank, averaged at each time point and subtracted from every other well.

Two estimates per well, printed side by side so a bad fit is visible rather than implied:
  window   the steepest straight stretch of ln(OD) over --window hours (default one e-fold, 1/mu, at least 1 h), by least
           squares; mu_max is its slope, the lag is where that tangent crosses the inoculum
           (the classical tangent construction), and nothing about the curve's shape is assumed.
  Gompertz the modified Gompertz model of Zwietering et al. fitted to ln(OD) over the reads above
           the floor; its mu, lag and asymptote are parameters, with standard errors.
When they disagree by more than a quarter the line says so. The window is taken only over reads
at least 4 times the floor: among many short windows of noisy low reads the steepest is a noise
spike, which on a slow strain read mu_max at twice its true value before this rule. Carrying capacity is the highest
3-read running mean; a well still growing at its last read gets a LOWER BOUND, not a K.
"""
import argparse
import csv
import math
import os
import re
import sys
import tempfile

REP = re.compile(r"^(.*?)[\s_\-]*(?:rep(?:licate)?|r|#)\s*\d+$", re.I)
WINDOW_FLOOR = 4
TIME_NAMES = ["time", "t", "hours", "hour", "h", "min", "minutes", "time (min)", "time (h)",
              "time (s)", "seconds", "s", "cycle time"]


def strain_of(col):
    m = REP.match(col.strip())
    return (m.group(1) if m else col).strip()


def number(cell):
    try:
        return float(cell)
    except (TypeError, ValueError):
        return None


def read(path, time_col):
    with open(path, newline="", errors="replace") as fh:
        sample = fh.read(4096)
        fh.seek(0)
        delim = "\t" if sample.count("\t") > sample.count(",") else ","
        rows = list(csv.reader(fh, delimiter=delim))
    rows = [r for r in rows if any(c.strip() for c in r)]
    if len(rows) < 2:
        raise SystemExit(f"{path}: no rows")
    header = [h.strip() for h in rows[0]]
    if time_col is None:
        low = [h.lower() for h in header]
        hits = [i for i, h in enumerate(low) if h in TIME_NAMES or h.startswith("time")]
        ti = hits[0] if hits else 0
    elif time_col in header:
        ti = header.index(time_col)
    else:
        raise SystemExit(f"--time {time_col!r} is not a column; columns are: " + ", ".join(header))
    times, wells = [], {i: [] for i in range(len(header)) if i != ti}
    for n, r in enumerate(rows[1:], start=2):
        t = number(r[ti] if ti < len(r) else None)
        if t is None:
            print(f"line {n}: SKIPPED, time {r[ti] if ti < len(r) else ''!r} is not a number",
                  file=sys.stderr)
            continue
        times.append(t)
        for i in wells:
            cell = r[i].strip() if i < len(r) else ""
            v = number(cell)
            if v is None and cell not in ("", "OVER", "-", "NA"):
                raise SystemExit(f"{path} line {n}: column {header[i]!r} holds {cell!r}, "
                                 "not a number (blank, OVER, - and NA are read as missing)")
            wells[i].append(v)
    return header[ti], times, [(header[i], v) for i, v in wells.items()]


def time_factor(name, unit):
    """-> hours per unit of the time column."""
    if unit is None:
        low = name.lower()
        unit = ("min" if "min" in low else "s" if re.search(r"\b(s|sec|seconds)\b", low)
                else "h" if re.search(r"\b(h|hr|hours?)\b", low) else None)
        if unit is None:
            raise SystemExit(f"the time column {name!r} does not say its unit; give --time-unit "
                             "min, h or s")
    return {"min": 1 / 60, "h": 1.0, "s": 1 / 3600}[unit], unit


def window_fit(t, ly, width):
    """Steepest least-squares line through `width` consecutive points -> (mu, se, a, i0, i1)."""
    import numpy as np
    best = None
    for i in range(len(t) - width + 1):
        tt, yy = t[i:i + width], ly[i:i + width]
        if tt[-1] - tt[0] <= 0:
            continue
        b, a = np.polyfit(tt, yy, 1)
        resid = yy - (a + b * tt)
        sxx = ((tt - tt.mean()) ** 2).sum()
        se = math.sqrt((resid ** 2).sum() / max(width - 2, 1) / sxx) if sxx > 0 else float("inf")
        if best is None or b > best[0]:
            best = (b, se, a, i, i + width - 1)
    return best


def gompertz(t, ly0, A, mu, lag):
    import numpy as np
    return ly0 + A * np.exp(-np.exp(mu * math.e / A * (lag - t) + 1))


def fit_well(t, y, y0, floor, width_h, dt):
    """One well -> dict of estimates and flags."""
    import numpy as np
    from scipy.optimize import curve_fit

    out = {"flags": []}
    keep = y > floor
    tk, yk = t[keep], y[keep]
    out["used"] = int(keep.sum())
    if len(tk) < 5:
        out["flags"].append(f"only {len(tk)} reads above the floor: no fit")
        return out
    k_run = max(np.convolve(y, np.ones(3) / 3, mode="valid")) if len(y) >= 3 else y.max()
    out["K"] = float(k_run)
    fold = k_run / y0 if y0 > 0 else float("inf")
    if fold < 4:
        out["flags"].append(f"no growth: highest OD is {fold:.2g} times the inoculum")
        out["nogrowth"] = True
        return out
    ly = np.log(yk)
    # the steepest stretch of reads near the noise is a noise spike, so the window is taken
    # only over reads at least WINDOW_FLOOR times the floor; the Gompertz fit uses every read
    hi = yk >= WINDOW_FLOOR * floor
    tw, lw = tk[hi], ly[hi]
    if len(tw) < 3:
        out["flags"].append(f"only {len(tw)} reads above {WINDOW_FLOOR:g}x the floor: "
                            "the window is taken over reads near the noise")
        tw, lw = tk, ly

    def window(hours):
        width = min(max(3, int(round(hours / dt)) + 1), len(tw))
        return window_fit(tw, lw, width)

    pilot = window(width_h or 1.0)
    try:
        p0 = [math.log(y0), max(ly.max() - math.log(y0), 0.5), pilot[0],
              max(0.0, (math.log(y0) - pilot[2]) / pilot[0]) if pilot[0] > 0 else 0.0]
        p, cov = curve_fit(gompertz, tk, ly, p0=p0, maxfev=20000)
        perr = np.sqrt(np.diag(cov))
        pred = gompertz(tk, *p)
        r2 = 1 - ((ly - pred) ** 2).sum() / ((ly - ly.mean()) ** 2).sum()
        out.update(g=p, gerr=perr, r2=float(r2))
        if p[3] < 0:
            out["flags"].append(f"Gompertz puts the lag at {p[3]:.2f} h, before the first read: "
                                "these reads show no lag phase, and its mu is fitted to a curve "
                                "whose start it never saw")
    except (RuntimeError, ValueError) as e:
        out["flags"].append(f"Gompertz did not converge ({e.__class__.__name__}); window only")
    # by default the window spans one e-fold at the Gompertz rate (never under an hour): a
    # fixed hour is ten reads' worth of rise for a fast strain and noise for a slow one
    hours = width_h or (max(1.0, 1 / out["g"][2]) if "g" in out and out["g"][2] > 0 else 1.0)
    mu, se, a, i0, i1 = window(hours)
    out.update(mu_w=mu, se_w=se, win=(float(tw[i0]), float(tw[i1])), win_h=hours)
    out["lag_w"] = max(0.0, (math.log(y0) - a) / mu) if y0 > 0 and mu > 0 else None
    if "g" in out and abs(out["g"][2] - mu) > 0.25 * mu:
        out["flags"].append(f"window and Gompertz disagree on mu ({mu:.3g} vs "
                            f"{out['g'][2]:.3g}/h): look at the plot before quoting either")
    # still growing at the end: the last window's specific rate against mu_max
    tail = t >= t[-1] - hours
    if tail.sum() >= 2 and (y[tail] > floor).all():
        b = np.polyfit(t[tail], np.log(y[tail]), 1)[0]
        if b > 0.25 * mu:
            out["growing"] = True
            out["flags"].append(f"still growing at the last read ({b:.2f}/h, "
                                f"{b / mu:.0%} of mu_max): K is a lower bound")
    return out


def fmt_dbl(mu):
    d = math.log(2) / mu * 60
    return f"{d:.0f} min" if d < 120 else f"{d / 60:.2g} h"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("run")
    ap.add_argument("--out", required=True)
    ap.add_argument("--time", help="the time column's header (default: the column named time, "
                    "else the first)")
    ap.add_argument("--time-unit", choices=["min", "h", "s"])
    ap.add_argument("--blank", action="append", help="a blank well's column (repeatable); "
                    "default every column whose name contains 'blank'")
    ap.add_argument("--blank-od", type=float, help="subtract this OD instead of blank wells")
    ap.add_argument("--window", type=float,
                    help="hours over which the steepest stretch is taken (default: one e-fold "
                    "at the Gompertz rate, 1/mu, and never under 1 h)")
    ap.add_argument("--floor", type=float, help="OD above the blank below which a read is not "
                    "used on the log scale (default 3 SD of the blank wells, at least 0.005)")
    a = ap.parse_args()

    import numpy as np

    tname, times, wells = read(a.run, a.time)
    per_h, unit = time_factor(tname, a.time_unit)
    t = np.array(times) * per_h
    order = np.argsort(t)
    t = t[order]
    blanks = [(n, v) for n, v in wells
              if (a.blank and n in a.blank) or (not a.blank and "blank" in n.lower())]
    if a.blank:
        missing = set(a.blank) - {n for n, _ in blanks}
        if missing:
            raise SystemExit("--blank names no column: " + ", ".join(sorted(missing)))
    samples = [(n, v) for n, v in wells if (n, v) not in blanks]

    if a.blank_od is not None:
        blank = np.full(len(t), a.blank_od)
        bsd = 0.0
        bline = f"blank: {a.blank_od:g} OD subtracted (given)"
    elif blanks:
        B = np.array([[np.nan if x is None else x for x in v] for _, v in blanks], float)[:, order]
        per_t = np.nanmean(B, axis=0)
        bsd = float(np.nanstd(B - per_t, ddof=1)) if B.size > 1 else 0.0
        # a flat blank is subtracted as its run-wide mean, which adds less noise than three
        # wells' mean at each read; a blank that drifts is subtracted read by read
        third = max(1, len(per_t) // 3)
        drift = float(np.nanmean(per_t[-third:]) - np.nanmean(per_t[:third]))
        se = bsd / math.sqrt(max(1, B.shape[0] * third))
        names = ", ".join(n for n, _ in blanks)
        if abs(drift) > 3 * se * math.sqrt(2):
            blank = per_t
            how = f"drifts {drift:+.4f} OD over the run, so subtracted at each time point"
        else:
            blank = np.full(len(t), float(np.nanmean(B)))
            how = f"flat (drift {drift:+.4f}), so its run-wide mean is subtracted"
        bline = (f"blank: {len(blanks)} well(s) ({names}), mean {np.nanmean(B):.4f} OD, "
                 f"SD {bsd:.4f}; {how}")
    else:
        blank = np.zeros(len(t))
        bsd = 0.0
        bline = ("blank: NONE found and none given, so nothing is subtracted: mu_max and the lag "
                 "are underestimated by however much OD the plate and medium add")
    floor = a.floor if a.floor is not None else max(0.005, 3 * bsd)

    groups = {}
    for n, v in samples:
        groups.setdefault(strain_of(n), []).append((n, np.array([np.nan if x is None else x
                                                                   for x in v], float)[order]))
    dt = float(np.median(np.diff(t)))
    print(f"{len(samples)} well(s) in {len(groups)} strain(s), {len(t)} reads over "
          f"{t[0]:g}-{t[-1]:g} h, every {dt * 60:.0f} min (time from {tname!r}, in {unit})")
    print(bline)
    print(f"floor: reads under {floor:.4f} OD above the blank are not used on the log scale")

    results = {}
    for strain, ws in groups.items():
        Y = np.array([v - blank for _, v in ws])
        # the inoculum is the reads of the first 20 minutes, which on a 30-minute run is the
        # first read alone: a later read of a strain with no lag has already grown
        early = t <= t[0] + 1 / 3
        first = Y[:, early][~np.isnan(Y[:, early])]
        y0 = float(first.mean()) if first.size else float("nan")
        print(f"{strain}: {len(ws)} well(s); inoculum {y0:.4f} OD above the blank "
              f"(mean of {int(early.sum())} read(s) in the first 20 min of every well)"
              + ("  [below the floor: the lag rests on an average of reads near the noise]"
                 if y0 < floor else ""))
        fits = []
        for (name, _), y in zip(ws, Y):
            ok = ~np.isnan(y)
            f = fit_well(t[ok], y[ok], y0, floor, a.window, dt)
            fits.append((name, f))
            if "mu_w" not in f:
                print(f"    {name}: " + "; ".join(f["flags"]))
                continue
            line = (f"    {name}: window mu {f['mu_w']:.3f}/h (doubling {fmt_dbl(f['mu_w'])}) "
                    f"steepest {f['win_h']:.2g} h at {f['win'][0]:g}-{f['win'][1]:g} h, lag "
                    + (f"{f['lag_w']:.2f} h" if f["lag_w"] is not None else "n/a"))
            if "g" in f:
                ly0, A, mu, lag = f["g"]
                line += (f"; Gompertz mu {mu:.3f} +/- {f['gerr'][2]:.3f}/h, lag {lag:.2f} "
                         f"+/- {f['gerr'][3]:.2f} h, R^2 {f['r2']:.4f}")
            line += (f"; K {'>= ' if f.get('growing') else ''}{f['K']:.3f} OD")
            print(line)
            for fl in f["flags"]:
                print(f"        {fl}")
        results[strain] = (y0, fits, Y)
        good = [f for _, f in fits if "mu_w" in f]
        if len(good) >= 2:
            mus = np.array([f["mu_w"] for f in good])
            lags = np.array([f["lag_w"] for f in good if f["lag_w"] is not None])
            ks = np.array([f["K"] for f in good])
            growing = any(f.get("growing") for f in good)
            print(f"    => {strain}: mu_max {mus.mean():.3f} +/- {mus.std(ddof=1):.3f}/h "
                  f"(doubling {fmt_dbl(mus.mean())}), lag "
                  + (f"{lags.mean():.2f} +/- {lags.std(ddof=1):.2f} h" if lags.size >= 2
                     else "n/a")
                  + f", K {'>= ' if growing else ''}{ks.mean():.3f} +/- {ks.std(ddof=1):.3f} OD"
                  f" (mean +/- SD over {len(good)} wells, window estimates)")

    draw(a.out, t, results, floor, a.window)
    print(a.out)
    return 0


def draw(out, t, results, floor, width_h):
    os.environ["MPLCONFIGDIR"] = tempfile.mkdtemp(prefix="growth-curve-")
    # the macOS system-font scan hangs with nobody logged in; bundled fonts only
    os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    colours = ["#1f4e9a", "#c00000", "#2e8b57", "#d17a00", "#7b3fa0", "#008b8b", "#8b4513"]
    fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 4.8))
    tt = np.linspace(t[0], t[-1], 400)
    for k, (strain, (y0, fits, Y)) in enumerate(results.items()):
        c = colours[k % len(colours)]
        good = [f for _, f in fits if "mu_w" in f]
        label = strain
        if good:
            mu = np.mean([f["mu_w"] for f in good])
            label += f"  (mu {mu:.2f}/h, doubling {fmt_dbl(mu)})"
        for j, ((name, f), y) in enumerate(zip(fits, Y)):
            ax.plot(t, np.where(y > floor, y, np.nan), "o", ms=2.5, color=c, alpha=0.55,
                    label=label if j == 0 else None)
            if "g" in f:
                ax.plot(tt, np.exp(gompertz(tt, *f["g"])), "-", lw=0.9, color=c, alpha=0.8)
            if "mu_w" in f:
                w0, w1 = f["win"]
                ws = np.linspace(w0, w1, 10)
                ax.plot(ws, np.exp(f["mu_w"] * ws + (math.log(y0) - f["mu_w"] * (f["lag_w"] or 0))
                                   if f["lag_w"] is not None else np.nan),
                        "-", lw=3, color=c, alpha=0.35)
            # local specific growth rate between successive reads, over the reads the window
            # may use: below that it is noise an order of magnitude larger than the rate
            ok = y >= WINDOW_FLOOR * floor
            if ok.sum() > 2:
                tk, lk = t[ok], np.log(y[ok])
                rate = np.diff(lk) / np.diff(tk)
                mid = (tk[1:] + tk[:-1]) / 2
                sm = np.convolve(rate, np.ones(3) / 3, mode="same")
                ax2.plot(mid, sm, "-", lw=0.9, color=c, alpha=0.7,
                         label=strain if j == 0 else None)
        for f in good:
            ax2.hlines(f["mu_w"], *f["win"], color=c, lw=3, alpha=0.35)
    ax.axhline(floor, color="#999999", lw=0.6, ls=":")
    ax.set_yscale("log")
    ax.set_xlabel("time (h)")
    ax.set_ylabel("OD above the blank (log)")
    ax.set_title("Reads (dots), Gompertz fits (lines), steepest window (thick)",
                 fontsize=10, loc="left")
    ax.legend(fontsize=8, loc="upper left")
    ax.grid(color="#eeeeee", lw=0.6)
    ax2.axhline(0, color="#999999", lw=0.6)
    ax2.set_xlabel("time (h)")
    ax2.set_ylabel("specific growth rate d ln(OD)/dt (1/h)")
    ax2.set_title("Growth rate along the run; thick bar is the steepest window's mu_max",
                  fontsize=10, loc="left")
    ax2.legend(fontsize=8)
    ax2.grid(color="#eeeeee", lw=0.6)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    sys.exit(main())
