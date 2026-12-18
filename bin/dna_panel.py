#!/usr/bin/env python3
"""Restriction sites surveyed across a SET of DNA maps at once.

Wrapped 2026-12-18. The cut sites are found by Biopython's Bio.Restriction (BSD-3-Clause by
Biopython's dual licence): RestrictionBatch over a Seq, with linear/circular honoured, which is
the part that must be right and is somebody else's well-tested work. No upstream code is copied.
What is added here is the question actually asked when planning a cloning, which Bio.Restriction
answers for one sequence at a time: across a whole folder of maps, which enzyme cuts every one
exactly once (so it linearises them all), which cuts none of them, and which is unique in some
maps but not others -- the last being the answer that a map-by-map inspection gets wrong, because
the map where the site is NOT unique is the one nobody checks.

    dna_panel.py <map-or-directory> [more ...] [--enzyme EcoRI ...] [--panel workhorse|common]
                 [--sites] [--only unique|absent|all] [--out grid.png]

A map is GenBank (.gb, .gbk, ApE .ape/.seq), FASTA holding one record, or plain sequence.
Topology comes from each map's own LOCUS line (read through _genbank, so ApE's non-standard
LOCUS does not refuse the record), else --circular/--linear, else circular.
"""
import argparse
import os
import sys
import warnings

MAP_EXT = (".gb", ".gbk", ".ape", ".seq", ".fasta", ".fa", ".fna")

# A workhorse panel: the enzymes this kind of lab actually reaches for. Kept short on purpose --
# a survey is read by eye, and Biopython's whole commercial set is ~600 rows nobody reads.
WORKHORSE = [
    "AatII", "AflII", "AgeI", "ApaI", "AscI", "AvrII", "BamHI", "BglII", "BsaI", "BsmBI",
    "BsrGI", "ClaI", "EcoRI", "EcoRV", "HindIII", "KpnI", "MfeI", "NcoI", "NdeI", "NheI",
    "NotI", "NsiI", "PacI", "PciI", "PmeI", "PstI", "PvuII", "SacI", "SalI", "SbfI",
    "SmaI", "SpeI", "SphI", "StuI", "XbaI", "XhoI", "XmaI",
]


def map_files(paths):
    """Expand directories to the map files inside them; keep named files as given."""
    out = []
    for p in paths:
        if os.path.isdir(p):
            found = sorted(f for f in os.listdir(p) if f.lower().endswith(MAP_EXT))
            if not found:
                sys.exit(f"dna_panel: {p} holds no map files ({', '.join(MAP_EXT)})")
            out += [os.path.join(p, f) for f in found]
        elif os.path.isfile(p):
            out.append(p)
        else:
            sys.exit(f"dna_panel: no such file or directory: {p}")
    if not out:
        sys.exit("dna_panel: no maps given")
    return out


def read_map(path, topology):
    """Return (name, Seq, circular). Refuses loudly; a map that cannot be read is NAMED."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from Bio import SeqIO
    from Bio.Seq import Seq
    import _genbank

    text = open(path, errors="replace").read()
    if text.startswith("LOCUS"):
        rec, circ = _genbank.read_genbank(path)
        name, seq = rec.name, rec.seq
    elif text.lstrip().startswith(">"):
        recs = list(SeqIO.parse(path, "fasta"))
        if len(recs) != 1:
            raise ValueError(f"holds {len(recs)} FASTA records; a map is one")
        name, seq, circ = recs[0].id, recs[0].seq, True
    else:
        name = os.path.splitext(os.path.basename(path))[0]
        seq, circ = Seq("".join(text.split())), True
    if topology is not None:
        circ = topology == "circular"
    s = str(seq).upper()
    if not s or set(s) - set("ACGTNRYKMSWBDHV"):
        bad = "".join(sorted(set(s) - set("ACGTNRYKMSWBDHV")))[:10]
        raise ValueError("is not a DNA sequence" + (f" (letters {bad})" if bad else " (empty)"))
    return name, Seq(s), circ


def enzyme_batch(names, panel):
    from Bio import Restriction
    if names:
        chosen = []
        for n in names:
            e = getattr(Restriction, n, None)
            if e is None or not hasattr(e, "search"):
                sys.exit(f"dna_panel: unknown enzyme {n!r} (REBASE names are case-sensitive: EcoRI, not ecori)")
            chosen.append(e)
        return chosen
    if panel == "common":
        # Biopython's commercially-available set, cut down to 6+ base recognition sites, which
        # are the ones that give a usable number of fragments on a plasmid.
        return sorted((e for e in Restriction.CommOnly if e.size >= 6), key=lambda e: str(e))
    return [getattr(Restriction, n) for n in WORKHORSE if hasattr(Restriction, n)]


def main():
    ap = argparse.ArgumentParser(description="survey restriction sites across a set of DNA maps")
    ap.add_argument("paths", nargs="+", help="map files, or directories holding them")
    ap.add_argument("--enzyme", action="append", default=[], help="name one enzyme (repeatable)")
    ap.add_argument("--panel", choices=["workhorse", "common"], default="workhorse")
    ap.add_argument("--sites", action="store_true", help="print each enzyme's cut positions per map")
    ap.add_argument("--only", choices=["all", "unique", "absent", "informative"], default="informative",
                    help="which rows to print (default informative: drop enzymes cutting no map)")
    ap.add_argument("--circular", dest="topology", action="store_const", const="circular")
    ap.add_argument("--linear", dest="topology", action="store_const", const="linear")
    ap.add_argument("--out", help="write the survey as a PNG grid")
    a = ap.parse_args()

    warnings.filterwarnings("ignore")
    files = map_files(a.paths)

    maps, unreadable = [], []
    for p in files:
        try:
            maps.append((p,) + read_map(p, a.topology))
        except Exception as e:
            unreadable.append((p, str(e).strip().splitlines()[0] if str(e).strip() else type(e).__name__))

    # Label every column by its FILE, not by the LOCUS name. ApE writes 'New_DNA' into the LOCUS
    # line of every map drawn from its default template, so a real folder of 23 maps came back
    # with four columns called New_DNA and two called pAC899 -- and the whole question here is
    # WHICH of these maps, which an ambiguous column cannot answer. The record's name is kept
    # and printed beside the file when the two differ, since that is what the map calls itself.
    maps = [(p, os.path.splitext(os.path.basename(p))[0], nm, seq, circ)
            for p, nm, seq, circ in maps]
    seen = {}
    for i, (p, stem, nm, seq, circ) in enumerate(maps):
        if stem in seen:
            seen[stem] += 1
            maps[i] = (p, f"{stem}#{seen[stem]}", nm, seq, circ)
        else:
            seen[stem] = 1
    if not maps:
        for p, why in unreadable:
            print(f"  {os.path.basename(p)}: {why}", file=sys.stderr)
        sys.exit("dna_panel: no map could be read")

    enzymes = enzyme_batch(a.enzyme, a.panel)
    counts, sites = {}, {}
    for e in enzymes:
        for _, name, _locus, seq, circ in maps:
            hits = e.search(seq, linear=not circ)
            counts[(str(e), name)] = len(hits)
            sites[(str(e), name)] = hits

    names = [m[1] for m in maps]
    uniq_all = [str(e) for e in enzymes if all(counts[(str(e), n)] == 1 for n in names)]
    absent_all = [str(e) for e in enzymes if all(counts[(str(e), n)] == 0 for n in names)]
    # The answer a map-by-map look misses, split by WHICH way it fails, because 0 sites and
    # several sites are opposite facts: no site means the map is safe to cut with it, several
    # means the digest will not linearise. Reporting them in one list reads as the same warning.
    risky = [str(e) for e in enzymes
             if any(counts[(str(e), n)] == 1 for n in names)
             and any(counts[(str(e), n)] > 1 for n in names)]
    partial = [str(e) for e in enzymes
               if str(e) not in uniq_all and str(e) not in risky
               and any(counts[(str(e), n)] == 1 for n in names)]

    print(f"{len(maps)} map(s), {len(enzymes)} enzyme(s); counts are sites on the map as given "
          f"(circular maps counted around the origin)")
    for p, label, nm, seq, circ in maps:
        called = f", the map calls itself {nm}" if nm != label else ""
        print(f"  {label}: {len(seq)} bp, {'circular' if circ else 'linear'}"
              f"  [{os.path.basename(p)}{called}]")
    for p, why in unreadable:
        print(f"  COULD NOT READ {os.path.basename(p)}: {why}")
    print()

    if a.only == "unique":
        rows = [e for e in enzymes if str(e) in uniq_all]
    elif a.only == "absent":
        rows = [e for e in enzymes if str(e) in absent_all]
    elif a.only == "informative":
        rows = [e for e in enzymes if str(e) not in absent_all]
    else:
        rows = list(enzymes)

    if rows:
        w = max(10, max(len(str(e)) for e in rows) + 1)
        colw = [max(len(n), 5) + 2 for n in names]
        print("enzyme".ljust(w) + "".join(n.rjust(c) for n, c in zip(names, colw)))
        for e in rows:
            line = str(e).ljust(w)
            for n, c in zip(names, colw):
                k = counts[(str(e), n)]
                line += ("-" if k == 0 else str(k)).rjust(c)
            print(line)
        print("  ('-' is no site at all, which is what makes a map safe to cut with it)")
    else:
        print(f"no enzyme to show under --only {a.only}")
    print()

    print("cuts EVERY map exactly once (linearises them all): "
          + (", ".join(uniq_all) if uniq_all else "none of this panel"))
    print("cuts NO map in the set: "
          + (", ".join(absent_all) if absent_all else "none of this panel"))
    if risky:
        print("single-cutter in some maps but CUTS OTHERS SEVERAL TIMES -- the ones a")
        print("map-by-map check gets wrong, because the map it is not unique in is the")
        print("one nobody re-checks:")
        for en in risky:
            ones = [n for n in names if counts[(en, n)] == 1]
            many = [f"{n} {counts[(en, n)]}x" for n in names if counts[(en, n)] > 1]
            none = [n for n in names if counts[(en, n)] == 0]
            line = f"  {en}: single-cutter in {', '.join(ones)}; cuts " + ", ".join(many)
            if none:
                line += f"; no site in {', '.join(none)}"
            print(line)
    if partial:
        print("single-cutter where it cuts at all, absent from the rest (safe, just not universal):")
        for en in partial:
            ones = [n for n in names if counts[(en, n)] == 1]
            none = [n for n in names if counts[(en, n)] == 0]
            print(f"  {en}: single-cutter in {', '.join(ones)}; no site in {', '.join(none)}")

    if a.sites:
        print()
        for e in rows:
            print(str(e) + ":")
            for n in names:
                h = sites[(str(e), n)]
                print(f"  {n}: " + (", ".join(str(x) for x in h) if h else "no site"))

    if a.out:
        draw(a.out, rows, names, counts, maps)
        print()
        print(os.path.abspath(a.out))


def draw(out, rows, names, counts, maps):
    import matplotlib
    matplotlib.use("Agg")
    matplotlib.rcParams["font.family"] = "DejaVu Sans"   # bundled; the system scan hangs headless
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm

    if not rows:
        plt.figure(figsize=(4, 1)); plt.text(0.5, 0.5, "no enzyme to draw", ha="center")
        plt.axis("off"); plt.savefig(out, dpi=150, bbox_inches="tight"); plt.close()
        return
    grid = [[counts[(str(e), n)] for n in names] for e in rows]
    # Four meanings, not a continuous scale: none / unique / two / many.
    cmap = ListedColormap(["#f0f0f0", "#2f7ab8", "#9ecae1", "#e8d7a8"])
    norm = BoundaryNorm([0, 1, 2, 3, 10 ** 6], cmap.N)
    fig, ax = plt.subplots(figsize=(1.3 + 0.95 * len(names), 0.9 + 0.26 * len(rows)))
    ax.imshow(grid, cmap=cmap, norm=norm, aspect="auto")
    ax.set_xticks(range(len(names)))
    ax.set_xticklabels([f"{n}\n{len(m[3])} bp {'c' if m[4] else 'l'}" for n, m in zip(names, maps)],
                       fontsize=7)
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels([str(e) for e in rows], fontsize=7)
    for i, r in enumerate(grid):
        for j, k in enumerate(r):
            ax.text(j, i, "-" if k == 0 else str(k), ha="center", va="center", fontsize=7,
                    color="white" if k == 1 else "#333333")
    ax.set_title("restriction sites across the set (blue = single cutter)", fontsize=8)
    ax.set_xticks([x - 0.5 for x in range(1, len(names))], minor=True)
    ax.set_yticks([y - 0.5 for y in range(1, len(rows))], minor=True)
    ax.grid(which="minor", color="white", linewidth=0.8)
    ax.tick_params(which="minor", length=0)
    fig.tight_layout()
    fig.savefig(out, dpi=150)
    plt.close(fig)


if __name__ == "__main__":
    main()
