#!/usr/bin/env python3
"""A dose-response series fitted to a Hill curve, with its midpoint, and drawn.

A WRAPPER, written 2026-12-16. The fitting and the curve drawing are bindcurve
(Jan Choutka, MIT, https://github.com/choutkaj/bindcurve), pinned by the execution block in
sharables/assay/dose-response.json. No upstream code is copied.

    dose_response.py <table.csv|.tsv> --out <file.png> [--units nM] [--reference COMPOUND]
                     [--compound COL] [--conc COL] [--response COL] [--experiment COL]
                     [--response-label TEXT] [--title TEXT]

One row per reading. A compound (or strain, or condition) is one dose-response curve: its rows
are the concentrations tested and the response at each. Repeated rows at one concentration are
replicates; an --experiment column separates independent runs, which is what makes a confidence
interval on the midpoint possible at all.

Columns are found by name (compound/sample/name/strain/condition, conc/concentration/dose/x,
response/signal/absorbance/od/fluorescence/value/y, experiment/run/replicate-set/day) unless
given on the command line.
"""
import argparse
import csv
import math
import os
import sys

COMPOUND = ("compound", "sample", "name", "strain", "condition", "treatment", "id", "label")
CONC = ("conc", "concentration", "dose", "x")
RESPONSE = ("response", "signal", "absorbance", "abs", "od", "fluorescence", "value",
            "reading", "activity", "y")
EXPERIMENT = ("experiment", "run", "day", "biological replicate", "rep set", "replicate-set")


def pick(header, given, names, what, required=True):
    low = [h.strip().lower() for h in header]
    if given:
        if given in header:
            return header.index(given)
        sys.exit(f"dose_response: no column '{given}' (columns: {', '.join(header)})")
    for n in names:
        for i, h in enumerate(low):
            if h == n or h.startswith(n + " ") or h.startswith(n + "(") or h.startswith(n + "_"):
                return i
    if not required:
        return None
    sys.exit(f"dose_response: no {what} column found (columns: {', '.join(header)}); "
             f"name it with --{what}")


def num(s):
    s = (s or "").strip()
    if not s:
        return None
    try:
        return float(s)
    except ValueError:
        return "bad"


def read_table(path, a):
    if not os.path.isfile(path):
        sys.exit(f"dose_response: no such file: {path}")
    delim = "\t" if path.lower().endswith((".tsv", ".tab", ".txt")) else ","
    with open(path, newline="", encoding="utf-8-sig") as fh:
        rows = list(csv.reader(fh, delimiter=delim))
    rows = [r for r in rows if any((c or "").strip() for c in r)]
    if len(rows) < 2:
        sys.exit(f"dose_response: {path} has no rows under its header")
    header = rows[0]
    ci = pick(header, a.compound, COMPOUND, "compound")
    xi = pick(header, a.conc, CONC, "conc")
    yi = pick(header, a.response, RESPONSE, "response")
    ei = pick(header, a.experiment, EXPERIMENT, "experiment", required=False)

    out, dropped_zero, bad = [], 0, 0
    for r in rows[1:]:
        if max(ci, xi, yi) >= len(r):
            bad += 1
            continue
        x, y = num(r[xi]), num(r[yi])
        if x is None or y is None or x == "bad" or y == "bad":
            bad += 1
            continue
        if x <= 0:
            dropped_zero += 1
            continue
        rec = {"compound_id": (r[ci] or "").strip() or "(unnamed)",
               "concentration": x, "response": y}
        if ei is not None and ei < len(r) and (r[ei] or "").strip():
            rec["experiment_id"] = (r[ei] or "").strip()
        out.append(rec)
    if not out:
        sys.exit(f"dose_response: no usable rows in {path} "
                 f"({dropped_zero} at zero or negative concentration, {bad} unreadable)")
    used = [header[ci], header[xi], header[yi]] + ([header[ei]] if ei is not None else [])
    return out, used, dropped_zero, bad


def fmt(v, digits=3):
    if v is None or (isinstance(v, float) and (math.isnan(v) or math.isinf(v))):
        return "n/a"
    if v == 0:
        return "0"
    a = abs(v)
    if a >= 1e5 or a < 1e-3:
        return f"{v:.{digits}g}"
    return f"{v:.{digits}g}"


def main():
    p = argparse.ArgumentParser(add_help=True, description=__doc__,
                                formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("table")
    p.add_argument("--out", required=True, help="PNG to write (overwritten)")
    p.add_argument("--units", default="", help="concentration units, for the axis and the report")
    p.add_argument("--reference", default=None,
                   help="compound every other midpoint is reported as a fold shift from")
    p.add_argument("--compound"), p.add_argument("--conc"), p.add_argument("--response")
    p.add_argument("--experiment")
    p.add_argument("--response-label", default="response")
    p.add_argument("--title", default=None)
    a = p.parse_args()

    recs, used, dropped_zero, bad = read_table(a.table, a)

    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import bindcurve as bc

    frame = pd.DataFrame(recs)
    data = bc.DoseResponseData(frame)
    summary = data.summary()
    unit = f" {a.units}" if a.units else ""
    print(f"{len(frame)} readings, {len(data.compounds)} curve(s), columns "
          f"{', '.join(used)}" + (f"; {dropped_zero} row(s) at zero or negative concentration "
                                  f"left out (a log axis cannot carry them)" if dropped_zero else "")
          + (f"; {bad} unreadable row(s) left out" if bad else ""))

    results = bc.fit(data, "ic50", errors="collect")
    per_exp = results.experiments()
    per_cmp = results.summary()

    tested = {r["compound_id"]: (r["concentration_min"], r["concentration_max"])
              for _, r in summary.iterrows()}
    mids, drawable = {}, []
    for _, row in per_cmp.iterrows():
        cid = row["compound_id"]
        n_ok, n_bad = int(row.get("N_fit", 0)), int(row.get("N_failed", 0))
        if n_ok == 0:
            why = ""
            fails = per_exp[(per_exp["compound_id"] == cid) & (~per_exp["success"])]
            if len(fails):
                why = f": {str(fails.iloc[0]['message']).strip()}"
            print(f"{cid}: FIT FAILED on {n_bad} experiment(s){why}")
            continue
        drawable.append(cid)
        mid = float(row["IC50"])
        mids[cid] = mid
        lo = row.get("IC50_CI95_lower", float("nan"))
        hi = row.get("IC50_CI95_upper", float("nan"))
        hill = float(row["hill_slope"])
        rows_e = per_exp[(per_exp["compound_id"] == cid) & (per_exp["success"])]
        r2 = float(rows_e["r_squared"].mean())
        if n_ok == 1:
            err = float(rows_e.iloc[0].get("IC50_stderr", float("nan")))
            interval = f"+/- {fmt(err)}{unit} (standard error; one experiment, so no interval)"
        elif isinstance(lo, float) and not math.isnan(lo):
            interval = f"95% CI {fmt(lo)}-{fmt(hi)}{unit} from {n_ok} experiments"
        else:
            interval = f"no interval ({n_ok} experiments)"
        line = (f"{cid}: midpoint {fmt(mid)}{unit}, {interval}; Hill slope {fmt(hill)}; "
                f"R^2 {r2:.4f}")
        if n_bad:
            line += f"; {n_bad} experiment(s) failed to fit"
        print(line)
        warned = [str(w).strip() for w in rows_e["warnings"].tolist()
                  if isinstance(w, str) and w.strip()]
        if math.isnan(r2):
            print(f"{cid}: NO TRANSITION - the fit explains no variance (the response does not "
                  f"move with dose); its midpoint is an artefact, not a potency")
        elif warned:
            print(f"{cid}: FLAGGED by the fitter - {warned[0]}")
        tmin, tmax = tested[cid]
        if mid < tmin or mid > tmax:
            print(f"{cid}: EXTRAPOLATED - the midpoint lies outside the concentrations tested "
                  f"({fmt(tmin)}-{fmt(tmax)}{unit}); test wider before believing it")
        if abs(hill) < 0.3:
            print(f"{cid}: SHALLOW - a Hill slope of {fmt(hill)} is barely a transition; the "
                  f"midpoint of a flat curve is not a potency")

    if a.reference is not None:
        if a.reference not in mids:
            print(f"reference '{a.reference}' has no fitted midpoint; no fold shifts reported")
        else:
            ref = mids[a.reference]
            for cid in drawable:
                if cid == a.reference:
                    continue
                fold = mids[cid] / ref
                way = "weaker" if fold > 1 else "stronger"
                print(f"{cid} vs {a.reference}: {fmt(fold)}-fold {way} "
                      f"({fmt(mids[cid])} vs {fmt(ref)}{unit})")

    if not drawable:
        sys.exit("dose_response: nothing fitted, so nothing drawn")

    fig, ax = plt.subplots(figsize=(6.0, 4.2))
    if len(drawable) == 1:
        bc.plot_fits(results, compounds=drawable, ax=ax)
    else:
        bc.plot_compounds(results, compounds=drawable, ax=ax)
    ax.set_xlabel(f"concentration ({a.units})" if a.units else "concentration")
    ax.set_ylabel(a.response_label)
    ax.set_title(a.title or os.path.basename(a.table))
    handles, labels = ax.get_legend_handles_labels()
    if labels:
        ax.legend(fontsize=8)
    fig.tight_layout()
    out = os.path.abspath(a.out)
    os.makedirs(os.path.dirname(out) or ".", exist_ok=True)
    fig.savefig(out, dpi=150)
    plt.close(fig)
    print(out)


if __name__ == "__main__":
    main()
