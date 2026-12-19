#!/usr/bin/env python3
"""A diagnostic restriction digest of a DNA map, predicted and drawn as a gel beside a ladder.

Wrapped 2026-12-10: the gel is drawn by BandWagon (Edinburgh Genome Foundry, MIT), the cut
sites found by Biopython's Bio.Restriction (BSD-3-Clause, by its dual licence), both pinned by
the execution block in sharables/dna/digest.json. No upstream code is copied. The fragments are
computed here rather than by BandWagon's compute_digestion_bands, because that function gives a
linear molecule's end fragments one base wrong and draws a circular plasmid that no enzyme cuts
as a band at its full length, where supercoiled DNA does not run; this script lists such a lane
as uncut and draws no band in it.

    dna_digest.py <map> --lane <enzymes> [--lane <enzymes> ...] --out <file.png>
                  [--ladder neb-1kb] [--circular | --linear]

A map is GenBank (.gb, .gbk, ApE .ape), SnapGene-free FASTA or plain sequence. A lane is one
enzyme or several joined by '+' (a double digest), e.g. --lane EcoRI --lane EcoRI+HindIII.
Topology comes from the GenBank LOCUS line, else --circular/--linear, else circular (a plasmid).
"""
import argparse
import math
import os
import sys
import tempfile

# Band sizes as each vendor lists them (bp, largest first); the same definitions C6's
# gel.ladder reads (bin/gel/presets/ladders.json there). 'bright' is the band the vendor prints
# heavier.
LADDERS = {
    "neb-1kb": ("NEB 1 kb DNA Ladder (N3232)",
                [10002, 8001, 6001, 5001, 4001, 3001, 2000, 1500, 1000, 517, 500], 3001),
    "neb-1kb-plus": ("NEB 1 kb Plus DNA Ladder (N3200)",
                     [10002, 8001, 6001, 5001, 4001, 3001, 2000, 1500, 1200, 1000, 900, 800,
                      700, 600, 517, 500, 400, 300, 200, 100], 3001),
    "neb-100bp": ("NEB 100 bp DNA Ladder (N3231)",
                  [1517, 1200, 1000, 900, 800, 700, 600, 517, 500, 400, 300, 200, 100], 517),
    "generuler-1kb": ("Thermo GeneRuler 1 kb DNA Ladder (SM0311)",
                      [10000, 8000, 6000, 5000, 4000, 3500, 3000, 2500, 2000, 1500, 1000, 750,
                       500, 250], 3000),
}
RESOLVE = 0.05   # two fragments within 5% of each other's size read as one band on agarose


def read_map(path, topology):
    from Bio import SeqIO
    if not os.path.isfile(path):
        sys.exit(f"dna_digest: no such file: {path}")
    text = open(path, errors="replace").read()
    if text.startswith("LOCUS"):
        # Through _genbank, not bare SeqIO: ApE's LOCUS line makes Biopython REFUSE the record,
        # which crashed this capability with a traceback on 190 of the 919 GenBank maps in this
        # group's worlds -- ordinary plasmids somebody wants a diagnostic digest of.
        from _genbank import read_genbank
        try:
            rec, circ = read_genbank(path)
        except ValueError as exc:
            sys.exit(f"dna_digest: {exc}")
        name, seq, feats = rec.name, rec.seq, rec.features
        # Unstated topology still means "assume a plasmid", as before -- but the LOCUS line is
        # now part of "stated", so an ApE map that says `linear` is no longer read as circular.
        first = text.split("\n", 1)[0].lower()
        if topology is None and "topology" not in rec.annotations \
                and " circular" not in first and " linear" not in first:
            circ = True
    elif text.lstrip().startswith(">"):
        recs = list(SeqIO.parse(path, "fasta"))
        if len(recs) != 1:
            sys.exit(f"dna_digest: {path} holds {len(recs)} FASTA records; give one map")
        name, seq, feats, circ = recs[0].id, recs[0].seq, [], True
    else:
        from Bio.Seq import Seq
        name = os.path.splitext(os.path.basename(path))[0]
        seq, feats, circ = Seq("".join(text.split())), [], True
    if topology is not None:
        circ = topology == "circular"
    s = str(seq).upper()
    if not s or set(s) - set("ACGTNRYKMSWBDHV"):
        bad = "".join(sorted(set(s) - set("ACGTNRYKMSWBDHV")))[:10]
        sys.exit(f"dna_digest: {path} is not a DNA sequence" + (f" (letters {bad})" if bad else " (empty)"))
    return name, seq.upper(), feats, circ


def feature_label(f):
    for k in ("label", "gene", "product", "note"):
        if k in f.qualifiers:
            return f.qualifiers[k][0]
    return f.type


def parse_lane(spec):
    from Bio import Restriction
    names = [n.strip() for n in spec.split("+") if n.strip()]
    if not names:
        sys.exit(f"dna_digest: empty lane '{spec}'")
    enz = []
    for n in names:
        e = getattr(Restriction, n, None)
        if e is None or not hasattr(e, "search"):
            sys.exit(f"dna_digest: '{n}' is not an enzyme Biopython's REBASE list knows "
                     "(names are case-sensitive: EcoRI, HindIII, BsaI)")
        enz.append(e)
    return names, enz


def digest(seq, enzymes, circular):
    """-> (cuts {enzyme name: [positions]}, fragments [(start, end, size)], 1-based inclusive)."""
    L = len(seq)
    cuts = {}
    for e in enzymes:
        # position = first base after the cut on the top strand (1-based)
        cuts[str(e)] = sorted(set(e.search(seq, linear=not circular)))
    sites = sorted({p for ps in cuts.values() for p in ps})
    if not sites:
        return cuts, []
    frags = []
    if circular:
        for a, b in zip(sites, sites[1:]):
            frags.append((a, b - 1, b - a))
        frags.append((sites[-1], sites[0] - 1 if sites[0] > 1 else L, L - sites[-1] + sites[0]))
    else:
        edges = [1] + sites + [L + 1]
        for a, b in zip(edges, edges[1:]):
            if b > a:
                frags.append((a, b - 1, b - a))
    return cuts, frags


def contains(f, start, end, L):
    """Features lying wholly inside the fragment start..end (which may cross the origin)."""
    fs, fe = int(f.location.start) + 1, int(f.location.end)
    if start <= end:
        return start <= fs and fe <= end
    return fs >= start or fe <= end


def bands_of(frags):
    """Group fragments that co-migrate: -> [(size, count)], largest first."""
    sizes = sorted((f[2] for f in frags), reverse=True)
    out = []
    for s in sizes:
        if out and (out[-1][0] - s) / out[-1][0] <= RESOLVE:
            out[-1][1].append(s)
        else:
            out.append((s, [s]))
    return out


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    p.add_argument("map")
    p.add_argument("--lane", action="append", required=True, metavar="ENZ[+ENZ]")
    p.add_argument("--ladder", default="neb-1kb", choices=sorted(LADDERS))
    p.add_argument("--out", required=True)
    g = p.add_mutually_exclusive_group()
    g.add_argument("--circular", dest="topology", action="store_const", const="circular")
    g.add_argument("--linear", dest="topology", action="store_const", const="linear")
    a = p.parse_args(argv)

    name, seq, feats, circ = read_map(a.map, a.topology)
    L = len(seq)
    feats = [f for f in feats if f.type != "source"]
    lad_name, lad_bp, _ = LADDERS[a.ladder]
    print(f"{name}: {L} bp, {'circular' if circ else 'linear'}; ladder {lad_name}")
    lanes = []
    for spec in a.lane:
        names, enz = parse_lane(spec)
        cuts, frags = digest(seq, enz, circ)
        label = "+".join(names)
        sites = "; ".join(f"{n} {len(ps)} site(s)" + (f" at {', '.join(map(str, ps))}" if ps else "")
                          for n, ps in cuts.items())
        print(f"lane {label}: {sites}")
        for n, ps in cuts.items():
            if not ps:
                print(f"    {n} does not cut {name}")
        if not frags:
            print("    uncut: " + ("a supercoiled plasmid does not run at its length; no band drawn"
                                    if circ else f"one band at {L} bp"))
            lanes.append((label, [] if circ else [(L, [L])], True))
            continue
        for s, e, size in sorted(frags, key=lambda f: -f[2]):
            inside = [feature_label(f) for f in feats if contains(f, s, e, L)]
            where = f"{s}-{e}" if s <= e else f"{s}-{L}+1-{e} (across the origin)"
            print(f"    {size:>6} bp  {where}" + (f"  carries {', '.join(inside)}" if inside else ""))
        bands = bands_of(frags)
        for size, members in bands:
            if len(members) > 1:
                print(f"    {' and '.join(map(str, members))} bp run as one band (within {int(RESOLVE*100)}%)")
        lo, hi = min(lad_bp), max(lad_bp)
        for size, _ in bands:
            if size < lo or size > hi:
                print(f"    {size} bp is outside the ladder ({lo}-{hi} bp); its position is extrapolated"
                      + ("; under 100 bp it is faint and may run off" if size < 100 else ""))
        lanes.append((label, bands, False))
    draw(a.out, lanes, a.ladder, name, L, circ)
    print(a.out)


def draw(out, lanes, ladder_key, name, L, circ):
    os.environ["MPLCONFIGDIR"] = tempfile.mkdtemp(prefix="dna-digest-")
    # the macOS system-font scan hangs with nobody logged in; bundled fonts only
    os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from bandwagon import Band, BandsPattern, BandsPatternsSet, custom_ladder

    lad_name, lad_bp, bright = LADDERS[ladder_key]
    # agarose: migration falls with log10(size), the usual semi-log approximation. One line
    # places the ladder and every band, so a band outside the ladder lands where the same line
    # puts it (BandWagon interpolates within its ladder only, so the line is handed to it as
    # anchor points spanning every size drawn).
    sizes = lad_bp + [s for _, bands, _ in lanes for s, _ in bands]
    big, small = max(sizes) * 1.6, min(sizes) * 0.7

    def mig(bp):
        return 100 * (math.log10(big) - math.log10(bp))

    n = 40
    anchors = [small * (big / small) ** (i / n) for i in range(n + 1)]
    ladder = custom_ladder(ladder_key, {a: mig(a) for a in anchors})
    lad_lane = BandsPattern([Band(bp, migration_distance=mig(bp), band_color="#8B0000",
                                  band_thickness=4 if bp == bright else 2, label="=size",
                                  label_fontdict={"size": 6})
                             for bp in lad_bp], label=ladder_key,
                            label_fontdict={"size": 7, "rotation": 30})
    patterns = [lad_lane]
    for label, bands, uncut in lanes:
        bs = []
        for size, members in bands:
            # mass, so brightness, scales with total length in the band
            mass = sum(members) / max(lad_bp)
            bs.append(Band(size, migration_distance=mig(size),
                           band_thickness=max(1.5, min(6, 2 + 6 * mass)),
                           label=(f"{size}" + (f" x{len(members)}" if len(members) > 1 else "")),
                           label_fontdict={"size": 6}))
        patterns.append(BandsPattern(bs, label=label,
                                     label_fontdict={"size": 7, "rotation": 30},
                                     corner_note="uncut" if uncut else None,
                                     corner_note_fontdict={"size": 6}))
    fig, ax = plt.subplots(1, figsize=(1.3 * len(patterns) + 1.2, 5.5))
    BandsPatternsSet(patterns, ladder=ladder,
                     label=f"{name} ({L} bp, {'circular' if circ else 'linear'})",
                     label_fontdict={"size": 8}).plot(ax)
    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
