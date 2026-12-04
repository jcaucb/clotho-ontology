#!/usr/bin/env python3
"""Draw an LC-MS run as chromatograms: the total-ion chromatogram, and one extracted-ion
chromatogram (EIC) per m/z asked for, with the apex and area of each; optionally the spectrum
at a retention time.

Built 2026-12-04, DIY: no package reads ProteoWizard msconvert's TEXT output (pyteomics,
pymzml and pyOpenMS read mzML), and that is the form the lab's and the course's runs are kept
in. The EIC convention (an m/z with a window in ppm, the most intense peak inside it per scan)
is the one those tools use; no code is taken from them. Drawn with matplotlib (PSF-based),
pinned by the execution block in sharables/lcms/chromatogram.json.

    lcms_chrom.py <run.txt | run.txt.gz> --out <file.png> [--mz M]... [--ppm P]
                  [--polarity negative|positive] [--at MINUTES]

The text format is msconvert's indented outline of mzML: one `spectrum:` block per scan with
`cvParam: ms level, N`, `cvParam: scan start time, T, minute`, `cvParam: negative scan`, and
two `binary: [n] v1 v2 ...` lines, the m/z array then the intensity array. Only MS1 scans are
drawn; MS2 scans are counted and named.
"""
import argparse
import gzip
import os
import shutil
import sys
import tempfile


def scans(path):
    """Yield one dict per spectrum: level, minutes, polarity, mz list, intensity list."""
    opener = gzip.open if path.endswith(".gz") else open
    cur, want = None, None
    with opener(path, "rt", encoding="utf-8", errors="replace") as f:
        for line in f:
            s = line.strip()
            if s == "spectrum:":
                if cur is not None:
                    yield cur
                cur, want = {"level": None, "t": None, "pol": None, "mz": None, "i": None}, None
            elif s == "chromatogram:":
                break  # the spectrum list is over; the stored chromatograms are not read
            elif cur is None:
                continue
            elif s.startswith("cvParam: ms level,"):
                cur["level"] = int(s.split(",")[1])
            elif s.startswith("cvParam: scan start time,"):
                _, v, unit = (x.strip() for x in s.split(",", 2))
                cur["t"] = float(v) / (60.0 if unit.startswith("second") else 1.0)
            elif s in ("cvParam: negative scan", "cvParam: positive scan"):
                cur["pol"] = s.split()[1]
            elif s.startswith("cvParam: m/z array"):
                want = "mz"
            elif s.startswith("cvParam: intensity array"):
                want = "i"
            elif s.startswith("binary:") and want:
                parts = s.split()
                cur[want] = [float(x) for x in parts[2:]]
                if len(cur[want]) != int(parts[1].strip("[]")):
                    raise ValueError(f"scan at {cur['t']} min: array says {parts[1]} values, "
                                     f"holds {len(cur[want])}")
                want = None
    if cur is not None:
        yield cur


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("run", help="msconvert text output (.txt or .txt.gz)")
    ap.add_argument("--out", required=True, help="PNG to write (overwritten)")
    ap.add_argument("--mz", type=float, action="append", default=[],
                    help="an m/z to extract (repeatable), e.g. 150.0561")
    ap.add_argument("--ppm", type=float, default=20.0, help="EIC window, +/- ppm (default 20)")
    ap.add_argument("--polarity", choices=["negative", "positive"],
                    help="keep only scans of this polarity (needed when a run holds both)")
    ap.add_argument("--at", type=float, help="also draw the MS1 spectrum nearest this time (min)")
    a = ap.parse_args()

    ms1, other, pols = [], {}, {}
    try:
        for sc in scans(a.run):
            if sc["t"] is None or sc["mz"] is None or sc["i"] is None or sc["level"] is None:
                continue
            if sc["level"] != 1:
                other[sc["level"]] = other.get(sc["level"], 0) + 1
                continue
            pols[sc["pol"]] = pols.get(sc["pol"], 0) + 1
            if a.polarity and sc["pol"] != a.polarity:
                continue
            ms1.append(sc)
    except (OSError, ValueError, UnicodeError) as e:
        sys.exit(f"lcms_chrom: COULD NOT READ {a.run}: {e}")
    if not ms1:
        sys.exit(f"lcms_chrom: no MS1 scans in {a.run}"
                 + (f" of {a.polarity} polarity (found {pols})" if a.polarity else
                    "; is it msconvert's text output?"))
    if len(pols) > 1 and not a.polarity:
        sys.exit(f"lcms_chrom: {a.run} holds both polarities ({pols}); name one with --polarity")

    t = [sc["t"] for sc in ms1]
    tic = [sum(sc["i"]) for sc in ms1]
    eics = []
    for m in a.mz:
        lo, hi = m * (1 - a.ppm / 1e6), m * (1 + a.ppm / 1e6)
        ys = [max((y for x, y in zip(sc["mz"], sc["i"]) if lo <= x <= hi), default=0.0)
              for sc in ms1]
        k = max(range(len(ys)), key=ys.__getitem__)
        # the apex peak only, above the trace's baseline (its median): the run of scans around
        # the apex standing at >= 5% of the apex's height above it, so a noisy or raised
        # baseline is not counted as area
        base = sorted(ys)[len(ys) // 2]
        cut = base + 0.05 * (ys[k] - base)
        lo_j, hi_j = k, k
        while lo_j > 0 and ys[lo_j - 1] > cut:
            lo_j -= 1
        while hi_j < len(ys) - 1 and ys[hi_j + 1] > cut:
            hi_j += 1
        area = sum((t[j + 1] - t[j]) * (ys[j] + ys[j + 1] - 2 * base) / 2
                   for j in range(lo_j, hi_j))
        eics.append((m, ys, k, area, (t[lo_j], t[hi_j]), base))
    near = min(range(len(ms1)), key=lambda j: abs(t[j] - a.at)) if a.at is not None else None

    cfg = tempfile.mkdtemp(prefix="lcms-chrom-")
    os.environ["MPLCONFIGDIR"] = cfg
    # the macOS system-font scan hangs with nobody logged in; bundled fonts only
    os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        n = 1 + len(eics) + (near is not None)
        fig, axes = plt.subplots(n, 1, figsize=(11, 2.4 * n), squeeze=False)
        axes = axes[:, 0]
        axes[0].plot(t, tic, color="#444444", lw=0.8)
        axes[0].set_title("total ion chromatogram (sum of each MS1 scan)", fontsize=9, loc="left")
        for ax, (m, ys, k, area, span, base) in zip(axes[1:], eics):
            ax.plot(t, ys, color="#0072B2", lw=0.9)
            ax.plot(t[k], ys[k], "v", color="#D55E00", ms=6)
            if ys[k] > 0:
                ax.axvspan(*span, color="#D55E00", alpha=0.12, lw=0)
            ax.annotate(f"apex {t[k]:.2f} min", (t[k], ys[k]), xytext=(6, -2),
                        textcoords="offset points", fontsize=8, color="#D55E00")
            ax.set_title(f"EIC m/z {m:.4f} ± {a.ppm:g} ppm", fontsize=9, loc="left")
        for ax in axes[:1 + len(eics)]:
            ax.set_xlim(t[0], t[-1])
            ax.set_ylabel("intensity", fontsize=8)
            ax.tick_params(labelsize=8)
            if near is not None:
                ax.axvline(t[near], color="#E69F00", lw=0.8, ls="--")
        axes[len(eics)].set_xlabel("retention time (min)", fontsize=8)
        if near is not None:
            sc, ax = ms1[near], axes[-1]
            ax.vlines(sc["mz"], 0, sc["i"], color="#444444", lw=0.7)
            ax.set_title(f"MS1 spectrum at {t[near]:.3f} min", fontsize=9, loc="left")
            ax.set_xlabel("m/z", fontsize=8)
            ax.tick_params(labelsize=8)
            for x, y in sorted(zip(sc["mz"], sc["i"]), key=lambda p: -p[1])[:5]:
                ax.annotate(f"{x:.4f}", (x, y), fontsize=7, ha="center", va="bottom")
        fig.suptitle(os.path.basename(a.run), x=0.01, ha="left", fontsize=11)
        fig.tight_layout()
        fig.savefig(a.out, dpi=110, metadata={"Software": None})
        plt.close(fig)
    finally:
        shutil.rmtree(cfg, ignore_errors=True)

    pol = next(iter(pols)) if len(pols) == 1 else a.polarity
    print(a.out)
    print(f"{os.path.basename(a.run)}: {len(ms1)} MS1 scans ({pol}), {t[0]:.2f}-{t[-1]:.2f} min"
          + "".join(f"; {c} MS{lv} scans not drawn" for lv, c in sorted(other.items())))
    j = max(range(len(tic)), key=tic.__getitem__)
    print(f"  TIC max {tic[j]:.4g} at {t[j]:.2f} min")
    for m, ys, k, area, span, base in eics:
        if ys[k] <= 0:
            print(f"  m/z {m:.4f} ± {a.ppm:g} ppm: no peak in any scan")
        else:
            print(f"  m/z {m:.4f} ± {a.ppm:g} ppm: apex {ys[k]:.4g} at {t[k]:.2f} min, "
                  f"peak {span[0]:.2f}-{span[1]:.2f} min, area {area:.4g} above baseline "
                  f"{base:.4g} (intensity x min); "
                  f"signal in "
                  f"{sum(y > 0 for y in ys)} of {len(ys)} scans")
    if near is not None:
        sc = ms1[near]
        top = sorted(zip(sc["mz"], sc["i"]), key=lambda p: -p[1])[:5]
        print(f"  spectrum at {t[near]:.3f} min: {len(sc['mz'])} peaks; top "
              + ", ".join(f"{x:.4f} ({y:.3g})" for x, y in top))


if __name__ == "__main__":
    main()
