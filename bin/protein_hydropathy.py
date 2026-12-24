#!/usr/bin/env python3
"""A protein's hydropathy along its sequence, with its candidate membrane-spanning stretches.

Built 2026-12-09, DIY on Biopython (BSD-3-Clause, by its dual licence) and matplotlib
(PSF-based), pinned by the execution block in sharables/protein/hydropathy.json. Inspired by
TMHMM and its Python ports (pyTMHMM, tmhmm.py), which were not wrapped: their code is MIT but
the model they run is TMHMM 2.0's, which DTU licenses for academic use only, and pyTMHMM no
longer builds on Python 3.12. This is the method a course teaches instead, and one whose every
call can be checked by hand: the Kyte-Doolittle scale averaged over a 19-residue window, a
stretch whose window average reaches 1.6 called a candidate transmembrane helix (Kyte and
Doolittle, J Mol Biol 157:105-132, 1982), and the positive-inside rule (von Heijne, 1986) for
which side the N-terminus is on.

    protein_hydropathy.py <file> [<file> ...] --out <file.png> [--window 19] [--threshold 1.6]
                          [--weak 1.0]

A file is a protein FASTA (several records), plain sequence, or a PDB file (each chain's
modelled residues, read by Biopython). Several proteins are drawn stacked on one scale.
"""
import argparse
import os
import sys
import tempfile

AA = set("ACDEFGHIKLMNPQRSTVWY")


def read(path):
    """-> [(name, sequence)]; [] when the file holds no protein."""
    import warnings
    from Bio import SeqIO
    with open(path, "r", errors="replace") as fh:
        text = fh.read()
    if path.lower().endswith((".pdb", ".ent")) or text.startswith(("HEADER", "REMARK", "ATOM")):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            recs = list(SeqIO.parse(path, "pdb-atom"))
        return [(r.id, str(r.seq).upper().replace("X", "")) for r in recs if len(r.seq)]
    if text.lstrip().startswith(">"):
        out = []
        for r in SeqIO.parse(path, "fasta"):
            from dna_search import short_name          # sp|P06808|HOLIN_BPT4, one definition
            out.append((short_name(r.id), str(r.seq).upper().rstrip("*")))
        return out
    seq = "".join(text.split()).upper().rstrip("*")
    return [(os.path.basename(path), seq)] if seq else []


def profile(seq, window):
    """Kyte-Doolittle window averages. -> list of (centre residue, 1-based; value)."""
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
    from Bio.SeqUtils.ProtParamData import kd
    vals = ProteinAnalysis(seq).protein_scale(kd, window, 1.0)
    half = window // 2
    return [(i + half + 1, v) for i, v in enumerate(vals)]


def segments(prof, seq, window, threshold):
    """Runs of window centres at or above threshold. -> [(start, end, peak)], 1-based.

    A run is the residues whose own window reaches the threshold; one shorter than the window is
    widened evenly to the window's length, which is a helix's span across a membrane (19 residues
    by default). Widening every run by half a window each side instead made T4 holin T's span
    25-55 against its annotated 35-49.
    """
    n = len(seq)
    runs, cur = [], None
    for pos, v in prof:
        if v >= threshold:
            cur = [pos, pos, v] if cur is None else [cur[0], pos, max(cur[2], v)]
        elif cur:
            runs.append(cur)
            cur = None
    if cur:
        runs.append(cur)
    out = []
    for a, b, peak in runs:
        short = window - (b - a + 1)
        if short > 0:
            a, b = a - short // 2, b + short - short // 2
            if a < 1:
                a, b = 1, min(n, b + 1 - a)
            if b > n:
                a, b = max(1, a - (b - n)), n
        if out and a <= out[-1][1]:                 # overlapping spans: one stretch
            out[-1] = (out[-1][0], max(b, out[-1][1]), max(out[-1][2], peak))
        else:
            out.append((a, b, peak))
    return out


def positive_inside(seq, segs, flank=15):
    """Topology by the positive-inside rule, on the 15 residues flanking each span.

    -> ('in' or 'out' for the N-terminus, K+R on the N-terminus's side, K+R on the other side).
    Only the flanks count: a whole loop would let a large periplasmic domain's lysines outvote
    the short cytoplasmic tail, which is how T4 holin T first came out N-out against its
    annotation (N-in, a type II signal anchor).
    """
    sides = [0, 0]
    for k, (s, e, _) in enumerate(segs):
        before = seq[max(0, s - 1 - flank):s - 1]
        after = seq[e:e + flank]
        sides[k % 2] += sum(c in "KR" for c in before)
        sides[(k + 1) % 2] += sum(c in "KR" for c in after)
    nside, other = sides
    return ("in", nside, other) if nside >= other else ("out", nside, other)


def gravy(seq):
    from Bio.SeqUtils.ProtParam import ProteinAnalysis
    return ProteinAnalysis(seq).gravy()


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("files", nargs="+")
    ap.add_argument("--out", required=True, help="the PNG to write (overwritten)")
    ap.add_argument("--window", type=int, default=19, help="residues averaged (odd); default 19")
    ap.add_argument("--threshold", type=float, default=1.6,
                    help="window average that calls a membrane span; default 1.6")
    ap.add_argument("--weak", type=float, default=1.0,
                    help="window average listed as a weaker hydrophobic stretch; default 1.0")
    a = ap.parse_args()
    if a.window < 3 or a.window % 2 == 0:
        sys.exit(f"protein_hydropathy: --window must be odd and at least 3; got {a.window}")

    proteins = []
    for path in a.files:
        if not os.path.isfile(path):
            sys.exit(f"protein_hydropathy: COULD NOT READ {path}: no such file")
        got = read(path)
        if not got:
            sys.exit(f"protein_hydropathy: COULD NOT READ {path}: no protein sequence in it")
        for name, seq in got:
            if not seq:
                sys.exit(f"protein_hydropathy: COULD NOT READ {name} in {path}: an empty record")
            # A, C, G and T are amino acids too, so DNA would score as a protein without this
            if len(seq) >= 10 and sum(c in "ACGTN" for c in seq) >= 0.9 * len(seq):
                sys.exit(f"protein_hydropathy: {name} in {path} reads as DNA (at least 90% "
                         f"A, C, G, T), not protein; translate it first")
            bad = sorted(set(seq) - AA)
            if bad:
                sys.exit(f"protein_hydropathy: {name} in {path} has {''.join(bad)!r}, which are "
                         f"not amino acids; is it DNA, or does it carry ambiguity codes?")
            proteins.append((name, seq))

    print(f"Kyte-Doolittle, {a.window}-residue window, membrane span at >= {a.threshold}")
    drawn = []
    for name, seq in proteins:
        if len(seq) < a.window:
            print(f"{name}: {len(seq)} aa, shorter than the window; not scored")
            drawn.append((name, seq, [], [], []))
            continue
        prof = profile(seq, a.window)
        segs = segments(prof, seq, a.window, a.threshold)
        weak = [w for w in segments(prof, seq, a.window, a.weak)
                if not any(w[0] <= e and s <= w[1] for s, e, _ in segs)]
        top = max(prof, key=lambda t: t[1])
        print(f"{name}: {len(seq)} aa, GRAVY {gravy(seq):.3f}, peak {top[1]:.2f} at residue "
              f"{top[0]}; {len(segs)} candidate membrane span(s)")
        for s, e, peak in segs:
            print(f"    span  {s}-{e}  peak {peak:.2f}  {seq[s - 1:e]}")
        for s, e, peak in weak:
            print(f"    weak  {s}-{e}  peak {peak:.2f}  {seq[s - 1:e]}")
        if segs:
            side, kn, ko = positive_inside(seq, segs)
            print(f"    positive-inside: N-terminus {side} (K+R within 15 of the spans: "
                  f"{kn} on the N-terminus's side, {ko} on the other)"
                  + ("; a tie, so a guess" if kn == ko else ""))
            if segs[0][0] <= 30:
                print(f"    first span starts at residue {segs[0][0]}: it may be a signal peptide "
                      f"or signal anchor rather than a helix that stays; this method cannot tell")
        drawn.append((name, seq, prof, segs, weak))

    draw(a.out, drawn, a.threshold, a.weak)
    print(a.out)


def draw(out, drawn, threshold, weak_at):
    os.environ["MPLCONFIGDIR"] = tempfile.mkdtemp(prefix="protein-hydropathy-")
    # the macOS system-font scan hangs with nobody logged in; bundled fonts only
    os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    longest = max(len(d[1]) for d in drawn)
    fig, axes = plt.subplots(len(drawn), 1, figsize=(9, 1.9 * len(drawn) + 0.6),
                             sharex=True, squeeze=False)
    for ax, (name, seq, prof, segs, weak) in zip(axes[:, 0], drawn):
        for s, e, _ in weak:
            ax.axvspan(s - 0.5, e + 0.5, color="#dddddd", lw=0)
            ax.text((s + e) / 2, 3.6, f"{s}-{e}?", ha="center", va="top", fontsize=7,
                    color="#777777")
        for s, e, _ in segs:
            ax.axvspan(s - 0.5, e + 0.5, color="#f2cc7f", alpha=0.6, lw=0)
            ax.text((s + e) / 2, 3.6, f"{s}-{e}", ha="center", va="top", fontsize=7)
        if prof:
            ax.plot([p for p, _ in prof], [v for _, v in prof], color="#1f4e79", lw=1.2)
        ax.axhline(threshold, color="#D55E00", lw=0.8, ls="--")
        ax.axhline(weak_at, color="#bbbbbb", lw=0.6, ls=":")
        ax.axhline(0, color="#999999", lw=0.5)
        ax.axvspan(len(seq) + 0.5, longest + 0.5, color="#eeeeee", lw=0)
        ax.set_xlim(0.5, longest + 0.5)
        ax.set_ylim(-4, 4)
        ax.set_ylabel("hydropathy", fontsize=8)
        ax.set_title(f"{name}  ({len(seq)} aa)", fontsize=9, loc="left")
        ax.tick_params(labelsize=7)
    axes[-1, 0].set_xlabel("residue (window centre)", fontsize=8)
    fig.tight_layout()
    fig.savefig(out, dpi=150)


if __name__ == "__main__":
    main()
