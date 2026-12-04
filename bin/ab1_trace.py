#!/usr/bin/env python3
"""Draw a Sanger read (.ab1) as its chromatogram: the four dye traces under the called bases.

Built 2026-12-04, DIY inspired by SangerTraces (MIT; rows wrapped at a fixed number of bases,
quality bars behind the peaks, a colour-blind palette). No code is taken from it. The .ab1 is
read with Biopython's Bio.SeqIO.AbiIO (BSD-3-Clause, by the file's dual licence) and drawn with
matplotlib (PSF-based), both pinned by the execution block in sharables/ab1/trace.json.

    ab1_trace.py <read.ab1> --out <file.png> [--start N] [--end M] [--per-row K] [--ratio R]

What it adds to a plain trace plot is the reason a read is bad, shown where it happens: every
called base whose second-highest dye peak is at least --ratio of the highest (default 0.33,
ab1.mixed's rule) gets a tick above it, and each 50-base window ab1.mixed calls mixed is shaded.
The title carries ab1.mixed's verdict, computed by its own code (bin/ab1_mixed.py), so this
picture and that verdict cannot disagree.
"""
import argparse
import os
import shutil
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ab1_mixed  # noqa: E402  the verdict and its windows, one definition

# Okabe-Ito colours on the usual dye convention (A green, C blue, G black, T red)
COLOURS = {"A": "#009E73", "C": "#0072B2", "G": "#000000", "T": "#D55E00"}


def load(path):
    from Bio import SeqIO
    rec = SeqIO.read(path, "abi")
    raw = rec.annotations["abif_raw"]
    order = raw["FWO_1"]
    order = order.decode() if isinstance(order, bytes) else order
    traces = {b: list(raw[f"DATA{9 + i}"]) for i, b in enumerate(order)}
    locs = list(raw["PLOC2"])
    bases = str(rec.seq)
    qual = rec.letter_annotations.get("phred_quality", [0] * len(bases))
    if len(order) != 4 or not locs or len(locs) != len(bases):
        raise ValueError("no four-dye trace with one peak location per called base")
    return traces, locs, bases, qual


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("read", help="one .ab1 file")
    ap.add_argument("--out", required=True, help="PNG to write (overwritten)")
    ap.add_argument("--start", dest="first", type=int, default=1, help="first base drawn (1-based)")
    ap.add_argument("--end", dest="last", type=int, help="last base drawn (default: the read's end)")
    ap.add_argument("--per-row", type=int, default=100, help="bases per row (default 100)")
    ap.add_argument("--ratio", type=float, default=0.33,
                    help="second peak / first peak that marks a base (default 0.33)")
    a = ap.parse_args()

    try:
        traces, locs, bases, qual = load(a.read)
        rows = ab1_mixed.peaks(a.read)
    except Exception as e:
        sys.exit(f"ab1_trace: COULD NOT READ {a.read}: {e}")
    n = len(bases)
    last = n if a.last is None else a.last
    if not (1 <= a.first <= last <= n) or a.per_row < 10:
        sys.exit(f"ab1_trace: bases {a.first}-{last} are not inside 1-{n}, "
                 f"or --per-row is below 10")
    verdict, why, wins = ab1_mixed.judge(rows, a.ratio)
    marked = [i for i in range(a.first - 1, last) if rows[i][1] >= a.ratio]

    cfg = tempfile.mkdtemp(prefix="ab1-trace-")
    os.environ["MPLCONFIGDIR"] = cfg
    # the macOS system-font scan hangs with nobody logged in; bundled fonts only
    os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        starts = list(range(a.first - 1, last, a.per_row))
        if len(starts) > 1 and last - starts[-1] <= a.per_row // 5:
            starts.pop()  # a short tail joins the row before it rather than standing alone
        fig, axes = plt.subplots(len(starts), 1, figsize=(16, 2.6 * len(starts)), squeeze=False)
        top = max(max(t[locs[i]] for t in traces.values()) for i in range(a.first - 1, last))
        for ax, s in zip(axes[:, 0], starts):
            e = last if s == starts[-1] else s + a.per_row  # bases s..e-1, 0-based
            lo = locs[s] - (locs[s + 1] - locs[s]) // 2 if s + 1 < n else locs[s] - 5
            hi = locs[e - 1] + (locs[e - 1] - locs[e - 2]) // 2 if e >= 2 else locs[e - 1] + 5
            lo, hi = max(lo, 0), hi
            ax.set_xlim(lo, hi)
            ax.set_ylim(-0.30 * top, 1.12 * top)
            q = ax.twinx()
            q.bar([locs[i] for i in range(s, e)], [qual[i] for i in range(s, e)],
                  width=(hi - lo) / max(e - s, 1) * 0.5, color="#dfe5f5", zorder=0)
            q.set_ylim(-0.30 * 90 / 1.12, 90)  # bars stay in the lower part of the row
            q.set_yticks([0, 20, 40])
            q.tick_params(labelsize=7, colors="#7f8fbf")
            ax.set_zorder(q.get_zorder() + 1)
            ax.patch.set_visible(False)
            for w in wins:
                if w["mixed"] and w["to"] > s and w["from"] <= e:
                    ws, we = max(w["from"] - 1, s), min(w["to"], e) - 1
                    left = (locs[ws - 1] + locs[ws]) / 2 if ws > 0 else locs[ws] - 5
                    right = (locs[we] + locs[we + 1]) / 2 if we + 1 < n else locs[we] + 5
                    ax.axvspan(left, right, color="#E69F00", alpha=0.15, lw=0)
            for b, t in traces.items():
                ax.plot(range(lo, hi + 1), t[lo:hi + 1], color=COLOURS.get(b, "grey"), lw=0.9)
            for i in range(s, e):
                c = COLOURS.get(bases[i], "#888888")
                ax.text(locs[i], -0.12 * top, bases[i], ha="center", va="center",
                        fontsize=7, family="monospace", color=c, fontweight="bold")
                if rows[i][1] >= a.ratio:
                    ax.plot(locs[i], 1.06 * top, marker="v", ms=3.5, color="#E69F00")
            ticks = [i for i in range(s, e) if (i + 1) % 10 == 0]
            ax.set_xticks([locs[i] for i in ticks], [str(i + 1) for i in ticks], fontsize=7)
            ax.set_yticks([])
            for side in ("top", "right", "left"):
                ax.spines[side].set_visible(False)
                q.spines[side].set_visible(False)
        handles = [plt.Line2D([], [], color=c, lw=2, label=b) for b, c in COLOURS.items()]
        handles += [plt.Line2D([], [], color="#E69F00", marker="v", lw=0, label=f"second peak >= {a.ratio:g}"),
                    plt.Rectangle((0, 0), 1, 1, color="#E69F00", alpha=0.15, label="window called mixed"),
                    plt.Rectangle((0, 0), 1, 1, color="#dfe5f5", label="quality (Phred, right axis)")]
        axes[0, 0].legend(handles=handles, loc="lower left", bbox_to_anchor=(0, 1.02),
                          ncol=7, fontsize=8, frameon=False)
        fig.suptitle(f"{os.path.basename(a.read)}: {verdict}, bases {a.first}-{last} of {n}",
                     x=0.01, ha="left", fontsize=11)
        fig.tight_layout()
        fig.savefig(a.out, dpi=110, metadata={"Software": None})
        plt.close(fig)
    finally:
        shutil.rmtree(cfg, ignore_errors=True)

    print(a.out)
    print(f"{os.path.basename(a.read)}: {verdict} ({n} bases called): {why}")
    print(f"drawn: bases {a.first}-{last}, {len(starts)} row(s) of about {a.per_row} bases; "
          f"{len(marked)} base(s) with a second peak >= {a.ratio:g}")


if __name__ == "__main__":
    main()
