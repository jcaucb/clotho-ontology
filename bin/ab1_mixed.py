#!/usr/bin/env python3
"""Say whether a Sanger read (.ab1) is clean, mixed (two or more templates) or too weak to judge.

Built 2026-12-03 on the idea in TraceTrack (Merck) and sangeranalyseR: call a position mixed when
the second-highest of the four dye traces under its peak is a large fraction of the highest. No
code is taken from either. The .ab1 is read with Biopython's Bio.SeqIO.AbiIO (BSD-3-Clause, by
the file's dual licence), pinned by the execution block in sharables/ab1/mixed.json.

    ab1_mixed.py <read.ab1 | folder>... [--ratio R] [--windows]

The read is judged in windows of 50 called bases, after the first 50 (dye blobs and the primer
end, noisy in every read). A window is STRONG while its median peak is at least 40% of the
read's best window, so the ordinary fade at a read's end is never called mixed. A strong window
is MIXED when at least 30% of its positions carry a second peak of at least --ratio (default
0.33) of the first. Windows starting past base 900 are printed by --windows but never decide a
verdict: capillary resolution fades there in every long read, and peaks run together. Verdicts:

    CLEAN               no two strong mixed windows in a row
    MIXED               at least half the strong windows mixed: more than one template
    MIXED FROM base N   clean strong windows, then mixed ones while the signal is still strong:
                        two templates that agree up to about N (an indel, or two plasmids
                        sharing the primer's end)
    WEAK                fewer than two strong windows: not judged
"""
import argparse
import os
import statistics
import sys

WINDOW, SKIP, STRONG, MIXED_SHARE, LATE = 50, 50, 0.40, 0.30, 900


def peaks(path):
    """(primary height, second/primary) under every called base."""
    from Bio import SeqIO
    raw = SeqIO.read(path, "abi").annotations["abif_raw"]
    order = raw["FWO_1"]
    order = order.decode() if isinstance(order, bytes) else order
    traces = [raw[f"DATA{9 + i}"] for i in range(4)]
    out = []
    for x in raw["PLOC2"]:
        h = sorted((t[x] if x < len(t) else 0 for t in traces), reverse=True)
        out.append((h[0], h[1] / h[0] if h[0] > 0 else 1.0))
    if len(order) != 4 or not out:
        raise ValueError("no four-dye trace and peak locations (FWO_1, DATA9-12, PLOC2)")
    return out


def judge(rows, ratio):
    wins = []
    for start in range(SKIP, len(rows), WINDOW):
        w = rows[start:start + WINDOW]
        if len(w) < WINDOW // 2:
            break
        share = sum(r >= ratio for _, r in w) / len(w)
        wins.append({"from": start + 1, "to": start + len(w),
                     "median": statistics.median(p for p, _ in w), "share": share})
    best = max((w["median"] for w in wins), default=0)
    for w in wins:
        w["strong"] = best > 0 and w["median"] >= STRONG * best
        w["mixed"] = w["strong"] and w["share"] >= MIXED_SHARE
    strong = [w for w in wins if w["strong"] and w["from"] <= LATE]
    mixed = [w for w in strong if w["mixed"]]
    if len(strong) < 2:
        return "WEAK", f"{len(strong)} strong window(s) of {WINDOW} bases; not judged", wins
    run = next((i for i in range(len(strong) - 1)
                if strong[i]["mixed"] and strong[i + 1]["mixed"]), None)
    pct = lambda ws: f"{round(100 * sum(w['share'] for w in ws) / len(ws))}%"
    if len(mixed) * 2 >= len(strong):
        return "MIXED", (f"{len(mixed)} of {len(strong)} strong windows mixed; second peaks >= "
                         f"the ratio at {pct(mixed)} of their positions: more than one template"), wins
    if run is None:
        return "CLEAN", (f"strong signal, judged over bases {strong[0]['from']}-{strong[-1]['to']}; "
                         f"second peaks >= the ratio at {pct(strong)} of positions"), wins
    n = strong[run]["from"] - 1
    early = sum(w["mixed"] for w in strong[:run])
    return f"MIXED FROM base {n}", (f"clean over bases {strong[0]['from']}-{n}"
                                    + (f" but for {early} mixed window(s)" if early else "")
                                    + f", then second peaks >= the ratio at "
                                    f"{pct(strong[run:])} of positions while the signal is "
                                    f"still strong"), wins


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("reads", nargs="+", help=".ab1 files, or folders holding them")
    ap.add_argument("--ratio", type=float, default=0.33,
                    help="second peak / first peak that marks a position (default 0.33)")
    ap.add_argument("--windows", action="store_true", help="also print every window")
    a = ap.parse_args()

    paths = []
    for p in a.reads:
        if os.path.isdir(p):
            paths += sorted(os.path.join(p, f) for f in os.listdir(p)
                            if f.lower().endswith((".ab1", ".abi")))
        else:
            paths.append(p)
    if not paths:
        sys.exit("ab1_mixed: no .ab1 files in " + ", ".join(a.reads))
    failed = 0
    for p in paths:
        name = os.path.basename(p)
        try:
            rows = peaks(p)
        except Exception as e:  # one unreadable file is named, not fatal to the rest
            print(f"{name}: COULD NOT READ: {e}")
            failed += 1
            continue
        verdict, why, wins = judge(rows, a.ratio)
        print(f"{name}: {verdict} ({len(rows)} bases called): {why}")
        if a.windows:
            for w in wins:
                tag = "mixed" if w["mixed"] else "strong" if w["strong"] else "weak"
                print(f"  {w['from']:>5}-{w['to']:<5} peak {w['median']:>6.0f}  "
                      f"second>=ratio {round(100 * w['share']):>3}%  {tag}")
    sys.exit(1 if failed else 0)


if __name__ == "__main__":
    main()
