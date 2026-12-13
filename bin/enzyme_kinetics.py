#!/usr/bin/env python3
"""Enzyme kinetics: initial rates out of progress curves, then Vmax and Km from the rates.

Built 2026-12-13. DIY on NumPy, SciPy and matplotlib, pinned by the execution block in
sharables/assay/kinetics.json. Inspired by ICEKAT (Olp, Kurtz and Bhatt 2020), a web tool whose
idea taken here is that an initial rate is the slope over the stretch that is still straight,
chosen from the data and shown, not assumed; and by enzyme-fit 0.1.0 (MIT), whose choice between
Michaelis-Menten and substrate inhibition (Haldane) by AIC is kept. No code is copied from either.

    enzyme_kinetics.py <progress.csv> --out <file.png> [--signal-per-conc X] [--direction up|down]

The table is long: one row per read, with a time column, a signal column (absorbance,
fluorescence) and either a substrate-concentration column or a condition-name column; rows that
share a condition and a time are replicates. Columns are found by name (substrate/conc/[S];
time/min/t; signal/absorbance/A405/od/fluorescence/value; condition/sample/name).

Step 1, per condition: replicate means at each time, then the longest stretch from the first read
that is still straight (a quadratic over it has no significant bend) and, when --signal-per-conc
says how much product a signal is, has used no more than a tenth of the substrate. The rate is that stretch's least-squares slope over every replicate read, with its standard
error. It is reported as unresolved when it is under twice its error, and as a LOWER BOUND when
the reaction had mostly finished by the second read.
Step 2, when there are at least four substrate levels with resolved rates: Michaelis-Menten fitted
by weighted least squares, and Haldane (substrate inhibition) beside it from five levels, the
better chosen by AIC; Km outside the substrates tested is said to be outside them.
"""
import argparse
import csv
import math
import os
import re
import sys
import tempfile

ALIASES = {
    "substrate": ["substrate", "conc", "concentration", "[s]", "s", "substrate conc"],
    "time": ["time", "t", "min", "minutes", "seconds", "s", "hours", "h"],
    "signal": ["signal", "absorbance", "abs", "od", "fluorescence", "value", "reading", "rfu"],
    "condition": ["condition", "sample", "name", "group"],
}


def find(header, kind, taken=()):
    for h in header:
        if h in taken:
            continue
        low = re.sub(r"\s*\(.*\)\s*$", "", h.strip().lower())
        if low in ALIASES[kind]:
            return h
        if kind == "signal" and re.fullmatch(r"(a|od|abs)\s*\d{3}", low):
            return h
    return None


def unit_of(header):
    m = re.search(r"\(([^)]*)\)", header)
    return m.group(1).strip() if m else ""


def read(path):
    with open(path, newline="", errors="replace") as fh:
        sample = fh.read(4096)
        fh.seek(0)
        rows = list(csv.DictReader(fh, delimiter="\t" if sample.count("\t") > sample.count(",")
                                   else ","))
    if not rows:
        raise SystemExit(f"{path}: no rows")
    header = list(rows[0])
    ct = find(header, "time")
    cy = find(header, "signal", (ct,))
    cs = find(header, "substrate", (ct, cy))
    cc = find(header, "condition", (ct, cy, cs))
    if ct is None or cy is None or (cs is None and cc is None):
        raise SystemExit(f"{path}: needs a time column, a signal column and a substrate or "
                         f"condition column; found {header}")
    data = {}
    for n, r in enumerate(rows, start=2):
        try:
            t = float(r[ct])
            y = float(r[cy])
        except (TypeError, ValueError):
            print(f"line {n}: SKIPPED, time or signal is not a number", file=sys.stderr)
            continue
        if cs is not None and r.get(cs, "").strip() != "":
            try:
                key = float(r[cs])
            except ValueError:
                raise SystemExit(f"line {n}: substrate {r[cs]!r} is not a number")
        elif cc is not None:
            key = r[cc].strip()
        else:
            raise SystemExit(f"line {n}: no substrate and no condition")
        data.setdefault(key, []).append((t, y))
    return data, (ct, cy, cs, cc)


def initial_rate(reads, sigma, direction, max_change=None):
    """reads [(t, y)] of one condition -> dict."""
    import numpy as np
    times = sorted({t for t, _ in reads})
    by_t = {t: [y for tt, y in reads if tt == t] for t in times}
    means = np.array([np.mean(by_t[t]) for t in times])
    reps = np.array([len(by_t[t]) for t in times])
    T = np.array(times)
    out = {"times": T, "means": means, "reads": reads}
    if len(T) < 2:
        out["flag"] = "one time point: no rate"
        return out
    sign = direction or (1 if means[-1] >= means[0] else -1)
    out["sign"] = sign

    def fit(k):
        tt = np.array([t for t, _ in reads if t <= T[k - 1]])
        yy = np.array([y for t, y in reads if t <= T[k - 1]])
        if len(set(tt)) < 2:
            return None
        b, a = np.polyfit(tt, yy, 1)
        res = yy - (a + b * tt)
        sxx = ((tt - tt.mean()) ** 2).sum()
        dof = len(tt) - 2
        s = math.sqrt((res ** 2).sum() / dof) if dof > 0 else sigma
        s = max(s, sigma) if dof < 4 else s
        return b, a, s / math.sqrt(sxx)

    def curved(k):
        """True when a quadratic over the first k time points bends beyond 2 SE."""
        tt = np.array([t for t, _ in reads if t <= T[k - 1]])
        yy = np.array([y for t, y in reads if t <= T[k - 1]])
        if len(tt) < 4 or len(set(tt)) < 3:
            return False
        X = np.vstack([tt ** 2, tt, np.ones_like(tt)]).T
        coef, rss, *_ = np.linalg.lstsq(X, yy, rcond=None)
        dof = len(tt) - 3
        s2 = (rss[0] / dof) if (len(rss) and dof > 0) else sigma ** 2
        cov = s2 * np.linalg.inv(X.T @ X)
        return abs(coef[0]) > 2 * math.sqrt(cov[0, 0])

    # the longest stretch from the first read that is still straight (its quadratic term not
    # significant) and, when the substrate and the conversion are known, that has used no more
    # than a tenth of the substrate: past that the rate is no longer the initial rate
    total0 = sign * (means[-1] - means[0])
    first0 = sign * (means[1] - means[0])
    # a reaction mostly over by the second read has no straight stretch to find: a line through
    # a step is flat and would be reported as no rate at all
    done = len(T) > 2 and total0 > 3 * sigma and first0 >= 0.8 * total0
    k = 2 if done else len(T)
    while k > 2 and (curved(k) or (max_change is not None
                                   and sign * (means[k - 1] - means[0]) > max_change)):
        k -= 1
    b, a, se = fit(k)
    out.update(k=k, slope=b, intercept=a, se=se, rate=sign * b, window=(T[0], T[k - 1]))
    total = sign * (means[-1] - means[0])
    first = sign * (means[1] - means[0])
    if k == 2 and max_change is not None and total > max_change and len(T) > 2:
        out.setdefault("extra", []).append(
            "a tenth of the substrate was used before the third read: the rate is taken over "
            "the first two time points only; read earlier or use more substrate")
    if direction is not None and sign * b < 0:
        out.setdefault("extra", []).append(
            f"the signal moved the OTHER way from --direction over the stretch ({means[0]:.3g} to "
            f"{means[k - 1]:.3g}), so the rate is negative: this is not product forming as the "
            "assay reads it")
    if total0 != 0 and sigma > 0.25 * abs(total0):
        out.setdefault("extra", []).append(
            f"replicates scatter with SD {sigma:.3g}, {sigma / abs(total0):.0%} of the whole change "
            f"({abs(total0):.3g}): any rate here rests on wells that disagree; look at them")
    if abs(b) < 2 * se and not done:
        out["flag"] = (f"unresolved: the slope {b:.3g} is under twice its error {se:.2g}, so no "
                       "rate is read")
        out["unresolved"] = True
    elif done:
        out["flag"] = (f"LOWER BOUND: {first / total:.0%} of the whole change had happened by the "
                       f"second read ({T[1]:g}), so the reaction was mostly over before a slope "
                       "could be taken; read earlier")
        out["bound"] = True
    # the signal turning back by more than the noise
    d = np.diff(means) * sign
    back = [(T[i], T[i + 1]) for i in range(len(d)) if d[i] < -3 * sigma * math.sqrt(2 / reps[i])]
    if back:
        out.setdefault("extra", []).append(
            "the signal turns back between " + ", ".join(f"{x:g}-{y:g}" for x, y in back)
            + " by more than 3 SE (drift, or a second process)")
    return out


def mm(s, vmax, km):
    return vmax * s / (km + s)


def haldane(s, vmax, km, ki):
    return vmax * s / (km + s + s * s / ki)


def fit_models(S, V, E):
    import numpy as np
    from scipy.optimize import curve_fit
    res = {}
    p0 = [V.max() * 1.2, np.median(S)]
    for name, f, p, lo in (("Michaelis-Menten", mm, p0, [0, 0]),
                           ("Haldane", haldane, p0 + [S.max() * 5], [0, 0, 0])):
        if len(S) < len(p) + 2:
            continue
        try:
            popt, cov = curve_fit(f, S, V, p0=p, sigma=E, absolute_sigma=False,
                                  bounds=(lo, np.inf), maxfev=20000)
        except (RuntimeError, ValueError):
            continue
        rss = (((V - f(S, *popt)) / E) ** 2).sum()
        n = len(S)
        aic = n * math.log(rss / n) + 2 * len(popt) + (2 * len(popt) * (len(popt) + 1)
                                                        / max(n - len(popt) - 1, 1))
        res[name] = (f, popt, np.sqrt(np.diag(cov)), aic)
    return res


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("progress")
    ap.add_argument("--out", required=True)
    ap.add_argument("--signal-per-conc", type=float,
                    help="signal per unit of product concentration (a standard curve's slope, "
                    "or extinction x path), so rates come out as concentration per time; "
                    "negative for a signal that falls as product forms")
    ap.add_argument("--direction", choices=["up", "down"],
                    help="which way the signal moves as product forms (default: read from each "
                    "condition's first and last reads)")
    a = ap.parse_args()

    import numpy as np
    data, (ct, cy, cs, cc) = read(a.progress)
    tunit = unit_of(ct) or ct
    sunit = unit_of(cs) if cs else ""
    direction = {"up": 1, "down": -1}.get(a.direction)
    if a.signal_per_conc is not None and direction is None:
        direction = 1 if a.signal_per_conc > 0 else -1
    # the replicate noise, pooled over every condition and time
    devs, dof = 0.0, 0
    for reads in data.values():
        for t in {t for t, _ in reads}:
            ys = [y for tt, y in reads if tt == t]
            if len(ys) > 1:
                m = sum(ys) / len(ys)
                devs += sum((y - m) ** 2 for y in ys)
                dof += len(ys) - 1
    sigma = math.sqrt(devs / dof) if dof else None
    keys = sorted(data, key=lambda k: (isinstance(k, str), k))
    print(f"{len(keys)} condition(s), {sum(len(v) for v in data.values())} reads; time from "
          f"{ct!r}, signal from {cy!r}" + (f", substrate from {cs!r}" if cs else ""))
    if sigma is None:
        sigma = 0.0
        print("replicate noise: NONE, no time point is read twice, so no rate gets an honest "
              "error and 'unresolved' cannot be judged; run replicates")
    else:
        print(f"replicate noise: SD {sigma:.3g} pooled over {dof} degrees of freedom")
    conv = abs(a.signal_per_conc) if a.signal_per_conc else 1.0
    runit = (f"{sunit or 'conc'}/{tunit}" if a.signal_per_conc else f"signal/{tunit}")

    rates = {}
    for key in keys:
        cap = (0.10 * key * conv if a.signal_per_conc and isinstance(key, float) and key > 0
               else None)
        r = initial_rate(data[key], sigma or 1e-12, direction, cap)
        rates[key] = r
        label = f"{key:g} {sunit}".strip() if isinstance(key, float) else key
        if "rate" not in r:
            print(f"{label}: {r['flag']}")
            continue
        v, e = r["rate"] / conv, r["se"] / conv
        line = (f"{label}: initial rate {v:.4g} +/- {e:.2g} {runit} over {r['window'][0]:g}-"
                f"{r['window'][1]:g} {tunit} ({r['k']} of {len(r['times'])} time points straight)")
        if a.signal_per_conc and isinstance(key, float) and key > 0:
            used = (r["sign"] * (r["means"][r["k"] - 1] - r["means"][0])) / conv / key
            line += f", {used:.0%} of the substrate used by then"
        print(line)
        for fl in ([r["flag"]] if "flag" in r else []) + r.get("extra", []):
            print(f"    {fl}")

    usable = [k for k in keys if isinstance(k, float) and "rate" in rates[k]
              and not rates[k].get("unresolved")]
    fits = {}
    if len(usable) >= 4:
        S = np.array(usable)
        V = np.array([rates[k]["rate"] for k in usable]) / conv
        E = np.array([max(rates[k]["se"], 1e-12) for k in usable]) / conv
        fits = fit_models(S, V, E)
        if fits:
            best = min(fits, key=lambda n: fits[n][3])
            for name, (f, p, pe, aic) in fits.items():
                tag = "  <= chosen by AIC" if name == best and len(fits) > 1 else ""
                print(f"{name}: Vmax {p[0]:.4g} +/- {pe[0]:.2g} {runit}, Km {p[1]:.4g} +/- "
                      f"{pe[1]:.2g} {sunit}"
                      + ((f", Ki {p[2]:.4g} +/- {pe[2]:.2g} {sunit}" if p[2] < 100 * S.max()
                          else f", Ki unbounded (no inhibition within {S.max():g} {sunit})")
                         if len(p) > 2 else "")
                      + f" (AICc {aic:.1f}, {len(S)} levels){tag}")
            km = fits[best][1][1]
            if km > S.max():
                print(f"    Km is above the highest substrate tested ({S.max():g} {sunit}): the "
                      "curve never bends, so Vmax and Km are not separately determined, only "
                      "Vmax/Km; test higher substrate")
            elif km < S.min():
                print(f"    Km is below the lowest substrate tested ({S.min():g} {sunit}): every "
                      "level is near saturation; test lower substrate")
            if best == "Haldane" and len(fits) > 1:
                print("    substrate inhibition fits better: the rate falls at the highest levels")
        else:
            print("Michaelis-Menten: the fit did not converge")
    elif cs:
        print(f"Michaelis-Menten: not fitted, {len(usable)} substrate level(s) with a resolved "
              "rate and at least 4 are needed")

    draw(a.out, rates, keys, fits, conv, runit, tunit, sunit, cy)
    print(a.out)
    return 0


def draw(out, rates, keys, fits, conv, runit, tunit, sunit, ylab):
    os.environ["MPLCONFIGDIR"] = tempfile.mkdtemp(prefix="enzyme-kinetics-")
    # the macOS system-font scan hangs with nobody logged in; bundled fonts only
    os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    two = bool(fits)
    fig, axes = plt.subplots(1, 2 if two else 1, figsize=(12 if two else 7, 4.6))
    ax = axes[0] if two else axes
    cmap = plt.get_cmap("viridis")
    for i, key in enumerate(keys):
        r = rates[key]
        c = cmap(i / max(1, len(keys) - 1))
        label = f"{key:g} {sunit}".strip() if isinstance(key, float) else key
        tt = [t for t, _ in r["reads"]]
        yy = [y for _, y in r["reads"]]
        ax.plot(tt, yy, "o", ms=3, color=c, alpha=0.5)
        ax.plot(r["times"], r["means"], "-", lw=0.8, color=c, alpha=0.7, label=label)
        if "slope" in r:
            w0, w1 = r["window"]
            xs = np.array([w0, w1])
            ax.plot(xs, r["intercept"] + r["slope"] * xs, "-", lw=3, color=c,
                    alpha=0.9 if not r.get("unresolved") else 0.25)
    ax.set_xlabel(f"time ({tunit})")
    ax.set_ylabel(ylab)
    ax.set_title("Progress curves; thick line is the straight stretch the rate is taken over",
                 fontsize=10, loc="left")
    ax.legend(fontsize=7, ncol=2)
    ax.grid(color="#eeeeee", lw=0.6)
    if two:
        ax2 = axes[1]
        S = [k for k in keys if isinstance(k, float) and "rate" in rates[k]]
        V = [rates[k]["rate"] / conv for k in S]
        E = [rates[k]["se"] / conv for k in S]
        ax2.errorbar(S, V, yerr=E, fmt="o", color="#1f4e9a", capsize=3, label="initial rates")
        xs = np.linspace(0, max(S) * 1.05, 300)
        best = min(fits, key=lambda n: fits[n][3])
        for name, (f, p, _, _) in fits.items():
            ax2.plot(xs, f(xs, *p), "-" if name == best else "--", lw=1.4 if name == best else 0.9,
                     color="#c00000" if name == best else "#888888",
                     label=f"{name}: Vmax {p[0]:.3g}, Km {p[1]:.3g}")
        ax2.set_xlabel(f"substrate ({sunit})" if sunit else "substrate")
        ax2.set_ylabel(f"initial rate ({runit})")
        ax2.set_title("Initial rate against substrate", fontsize=10, loc="left")
        ax2.legend(fontsize=8)
        ax2.grid(color="#eeeeee", lw=0.6)
        ax2.set_xlim(left=0)
        ax2.set_ylim(bottom=0)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    sys.exit(main())
