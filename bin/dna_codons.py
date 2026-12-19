#!/usr/bin/env python3
"""A coding sequence's codon usage scored against its expression host, and drawn along the gene.

Wrapped 2026-12-11: the codon adaptation index and the relative adaptiveness weights behind it
are computed by cai2 (Sharp and Li 1987's formulation; MIT), the host's codon usage comes from
python-codon-tables (the Kazusa tables, CC0), and the sequences are read by Biopython
(BSD-3-Clause, by its dual licence). All pinned by the execution block in
sharables/dna/codons.json. No upstream code is copied.

    dna_codons.py <file> [<file> ...] --out <file.png> [--host e_coli_316407]
                  [--reference <fasta>] [--rare 0.2] [--window 15] [--list-hosts]

A file is a nucleotide FASTA of whole coding sequences, a GenBank/ApE file (every CDS feature
with a gene or locus_tag name), or one bare sequence. Each must be a whole number of codons,
start with a bacterial start codon and end with a stop; anything else is named and skipped,
because a frame that is off by one makes every number below meaningless.

The host's weights come from --reference (a FASTA of that host's own highly expressed genes,
which is what CAI was defined on) when given, else from --host, a whole-genome usage table.
Those are not the same question and the output says which one it answered.
"""
import argparse
import os
import sys

STARTS = {"ATG", "GTG", "TTG"}
STOPS = {"TAA", "TAG", "TGA"}


def codons(seq):
    return [seq[i:i + 3] for i in range(0, len(seq) - 2, 3)]


def read(path):
    """-> ([(name, sequence)], [(name, why it was skipped)])."""
    import warnings
    from Bio import SeqIO
    with open(path, "r", errors="replace") as fh:
        text = fh.read()
    recs = []
    head = text.lstrip()[:1000]
    if "LOCUS " in head.split("\n")[0] or head.startswith(("LOCUS", "ORIGIN")):
        # Through _genbank, not bare SeqIO: ApE's LOCUS line makes Biopython refuse the record
        # outright, so the CDSs of 190 of this group's 919 maps could not be scored at all.
        from _genbank import parse_genbank
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            for rec in parse_genbank(path):
                for feat in rec.features:
                    if feat.type != "CDS":
                        continue
                    q = feat.qualifiers
                    name = (q.get("gene") or q.get("locus_tag") or [""])[0]
                    # An unnamed CDS, or several sharing a name such as /product="unknown",
                    # must still be told apart: say where on the record it is.
                    where = f"{int(feat.location.start) + 1}..{int(feat.location.end)}"
                    if not name or name.lower() in ("unknown", "hypothetical protein"):
                        name = f"CDS {where}"
                    elif any(n == name for n, _, _ in recs):
                        name = f"{name} ({where})"
                    if "<" in str(feat.location) or ">" in str(feat.location):
                        recs.append((name, None, "the CDS is partial in this record"))
                        continue
                    recs.append((name, str(feat.extract(rec.seq)).upper(), None))
    elif head.startswith(">"):
        for rec in SeqIO.parse(path, "fasta"):
            recs.append((rec.id, str(rec.seq).upper(), None))
    else:
        seq = "".join(text.split()).upper()
        if seq:
            recs.append((os.path.basename(path), seq, None))

    good, skipped = [], []
    for name, seq, why in recs:
        if why:
            skipped.append((name, why))
        elif set(seq) - set("ACGT"):
            bad = "".join(sorted(set(seq) - set("ACGT")))
            skipped.append((name, f"it holds bases other than ACGT ({bad})"))
        elif len(seq) % 3:
            skipped.append((name, f"{len(seq)} bases is not a whole number of codons"))
        elif seq[:3] not in STARTS:
            skipped.append((name, f"it begins {seq[:3]}, which is not a start codon"))
        elif seq[-3:] not in STOPS:
            skipped.append((name, f"it ends {seq[-3:]}, which is not a stop codon"))
        elif [c for c in codons(seq)[:-1] if c in STOPS]:
            at = [i + 1 for i, c in enumerate(codons(seq)[:-1]) if c in STOPS][0]
            skipped.append((name, f"there is a stop codon at codon {at}, inside the gene"))
        else:
            good.append((name, seq))
    return good, skipped


def weights_from_table(table):
    """Kazusa per-amino-acid frequencies -> relative adaptiveness (w = f / f_max in the family)."""
    w = {}
    for aa, fam in table.items():
        if aa == "*":                       # stop codons carry no adaptiveness
            continue
        top = max(fam.values())
        for codon, f in fam.items():
            w[codon] = (f / top) if top else 0.0
    return w


def weights_from_reference(path):
    """-> (weights, how many genes they rest on). Raises if the file holds no usable CDS."""
    import cai2
    good, skipped = read(path)
    if not good:
        raise SystemExit(f"{path}: no usable coding sequence to learn a host's weights from"
                         + "".join(f"\n    {n}: {w}" for n, w in skipped))
    return cai2.relative_adaptiveness([s for _, s in good], genetic_code=11), len(good)


def runs(flags, gap=0):
    """Runs of True in flags -> [(start, end)], 0-based inclusive."""
    out, start = [], None
    for i, f in enumerate(flags):
        if f and start is None:
            start = i
        elif not f and start is not None:
            out.append((start, i - 1))
            start = None
    if start is not None:
        out.append((start, len(flags) - 1))
    return out


def smooth(values, window):
    half = window // 2
    out = []
    for i in range(len(values)):
        lo, hi = max(0, i - half), min(len(values), i + half + 1)
        out.append(sum(values[lo:hi]) / (hi - lo))
    return out


def draw(tracks, window, rare, out, source):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    n = len(tracks)
    fig, axes = plt.subplots(n, 1, figsize=(11, 1.9 * n + 1.1), squeeze=False)
    for ax, (name, w, cai) in zip([a[0] for a in axes], tracks):
        x = range(1, len(w) + 1)
        ax.fill_between(x, 0, smooth(w, window), color="#4878a8", alpha=0.55, linewidth=0)
        ax.plot(x, smooth(w, window), color="#1f4e79", linewidth=1.0)
        for lo, hi in runs([v < rare for v in w]):
            ax.axvspan(lo + 0.5, hi + 1.5, color="#c0392b",
                       alpha=0.85 if hi > lo else 0.45, linewidth=0)
        ax.axhline(rare, color="#777777", linewidth=0.7, linestyle=":")
        ax.set_xlim(1, len(w))
        ax.set_ylim(0, 1.02)
        ax.set_ylabel("w", rotation=0, labelpad=12, va="center")
        ax.set_title(f"{name}   {len(w)} codons   CAI {cai:.3f}", fontsize=9, loc="left")
        ax.tick_params(labelsize=8)
    axes[-1][0].set_xlabel("codon")
    fig.suptitle(f"Codon adaptation against {source}; window {window} codons, "
                 f"rare at w < {rare}", fontsize=9)
    fig.tight_layout(rect=(0, 0, 1, 0.97))
    fig.savefig(out, dpi=150)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("files", nargs="*")
    ap.add_argument("--host", default="e_coli_316407",
                    help="a python-codon-tables organism name; --list-hosts prints them")
    ap.add_argument("--reference", help="FASTA of the host's own highly expressed genes")
    ap.add_argument("--rare", type=float, default=0.2, help="w below this is a rare codon")
    ap.add_argument("--window", type=int, default=15, help="codons averaged in the drawing")
    ap.add_argument("--out", help="PNG to write (required unless --list-hosts)")
    ap.add_argument("--list-hosts", action="store_true")
    args = ap.parse_args()

    import python_codon_tables as pct
    if args.list_hosts:
        for name in sorted(pct.available_codon_tables_names):
            print(name)
        return 0
    if not args.files or not args.out:
        ap.error("give at least one file and --out")

    if args.reference:
        w, ngenes = weights_from_reference(args.reference)
        source = (f"{os.path.basename(args.reference)}, {ngenes} reference gene(s) "
                  "(a highly expressed set, as CAI is defined)")
    else:
        names = set(pct.available_codon_tables_names)
        if args.host not in names:
            print(f"no codon usage table named {args.host}; --list-hosts prints all "
                  f"{len(names)} of them", file=sys.stderr)
            return 2
        w = weights_from_table(pct.get_codons_table(args.host))
        source = (f"{args.host}, whole-genome codon usage (Kazusa), NOT a highly "
                  "expressed reference set")

    import cai2
    print(f"codon adaptation against {source}")
    print(f"rare: w < {args.rare}; drawn as a {args.window}-codon running mean")

    tracks, any_scored = [], False
    for path in args.files:
        good, skipped = read(path)
        for name, why in skipped:
            print(f"{name}: SKIPPED, {why}")
        for name, seq in good:
            body = codons(seq)[:-1]                     # the stop carries no weight
            per = [w.get(c, 0.0) for c in body]
            cai = cai2.CAI(seq[:-3], weights=w, genetic_code=11)
            rare_at = [i + 1 for i, v in enumerate(per) if v < args.rare]
            clusters = [(a + 1, b + 1) for a, b in runs([v < args.rare for v in per]) if b > a]
            worst = sorted(range(len(per)), key=lambda i: per[i])[:3]
            print(f"{name}: {len(body)} codons, CAI {cai:.3f}, "
                  f"{len(rare_at)} rare ({100.0 * len(rare_at) / len(body):.1f}%)")
            for a, b in clusters:
                run_codons = " ".join(body[a - 1:b])
                print(f"    rare run codons {a}-{b}: {run_codons}")
            lowest = ", ".join(f"codon {i + 1} {body[i]} w {per[i]:.3f}" for i in sorted(worst))
            print(f"    lowest: {lowest}")
            if not clusters:
                print("    no two rare codons in a row")
            tracks.append((name, per, cai))
            any_scored = True

    if not any_scored:
        print("nothing to score", file=sys.stderr)
        return 1
    draw(tracks, args.window, args.rare, args.out, source.split(",")[0])
    print(args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
