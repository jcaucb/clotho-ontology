#!/usr/bin/env python3
"""A plasmid or fragment drawn as its map: every annotated feature, and the enzymes that cut once.

Wrapped 2026-12-11: a circular map is drawn by plasmidcanvas (Thomas Reed, MIT), a linear one by
DNA Features Viewer (Edinburgh Genome Foundry, MIT), the file is read and the enzymes searched by
Biopython (BSD-3-Clause, by its dual licence). All pinned by the execution block in
sharables/dna/map.json. No upstream code is copied.

    dna_map.py <map> --out <file.png> [--enzyme EcoRI ...] [--panel common|none]
               [--circular | --linear] [--name <title>]

A map is GenBank (.gb, .gbk, ApE .ape), FASTA or plain sequence. Topology comes from the GenBank
LOCUS line, else --circular/--linear, else circular (a plasmid).

By default the enzymes ticked are those of a common bench panel that cut the molecule EXACTLY
ONCE — the ones you can actually clone or linearise with. --enzyme names others explicitly and
they are ticked however many times they cut (and reported when they do not cut at all).
"""
import argparse
import os
import sys

# A bench panel: the enzymes a teaching lab and this group keep on the shelf. Ticked only when
# they cut once, because that is the question a map is read for.
PANEL = ["EcoRI", "BamHI", "HindIII", "XbaI", "SpeI", "PstI", "SalI", "XhoI", "NotI", "SacI",
         "KpnI", "SmaI", "NcoI", "NdeI", "BglII", "ClaI", "EcoRV", "ApaI", "AvrII", "MfeI",
         "NheI", "SphI", "AatII", "AgeI", "AscI", "BsaI", "BsmBI", "PvuII", "ScaI", "StuI"]

# Feature type -> colour. One family of blues and greens for the things a map is read for; grey
# for everything else, so an unrecognised type looks unrecognised rather than meaningful.
COLOURS = {"CDS": "#2e75b6", "gene": "#2e75b6", "promoter": "#70ad47", "terminator": "#c00000",
           "rep_origin": "#7030a0", "oriT": "#7030a0", "RBS": "#ed7d31", "misc_RNA": "#ed7d31",
           "ncRNA": "#ed7d31", "primer_bind": "#a6a6a6", "protein_bind": "#bf8f00",
           "misc_feature": "#8faadc", "regulatory": "#70ad47", "mobile_element": "#806000"}
SKIP = {"source"}


def read(path, topology):
    """-> (name, sequence, [(type, name, start1, end, strand)], circular?)."""
    import warnings
    from Bio import SeqIO
    with open(path, "r", errors="replace") as fh:
        text = fh.read()
    head = text.lstrip()
    circular = topology

    if head.startswith("LOCUS") or "\nORIGIN" in text:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            recs = list(SeqIO.parse(path, "genbank"))
        if len(recs) != 1:
            raise SystemExit(f"{path}: holds {len(recs)} records; a map is one molecule")
        rec = recs[0]
        if circular is None:
            topo = rec.annotations.get("topology", "").lower()
            if not topo:
                # ApE writes a LOCUS line whose columns do not line up with the GenBank spec, so
                # Biopython parses no topology from it and a plasmid would be drawn as a
                # fragment. The word is there; read it.
                locus = text.lstrip().split("\n", 1)[0].lower()
                topo = ("circular" if " circular" in locus else
                        "linear" if " linear" in locus else "")
            circular = topo == "circular"
        feats = []
        for f in rec.features:
            if f.type in SKIP:
                continue
            q = f.qualifiers
            name = (q.get("label") or q.get("gene") or q.get("locus_tag") or q.get("product")
                    or q.get("note") or [f.type])[0]
            start, end = int(f.location.start) + 1, int(f.location.end)
            strand = f.location.strand if f.location.strand in (1, -1) else 1
            # One span annotated twice (a lab map often carries both a part's name and its
            # clone's) must be ONE arrow with both names, not two arrows drawn on top of each
            # other with their labels overlapping.
            same = [i for i, (_, _, s, e, d) in enumerate(feats)
                    if (s, e, d) == (start, end, strand)]
            if same:
                k, n, s, e, d = feats[same[0]]
                if name not in n.split(" / "):
                    feats[same[0]] = (k, f"{n} / {name}", s, e, d)
                continue
            feats.append((f.type, name, start, end, strand))
        return rec.name or os.path.basename(path), str(rec.seq).upper(), feats, bool(circular)

    if head.startswith(">"):
        recs = list(SeqIO.parse(path, "fasta"))
        if len(recs) != 1:
            raise SystemExit(f"{path}: holds {len(recs)} records; a map is one molecule")
        rec = recs[0]
    else:
        seq = "".join(text.split()).upper()
        if not seq:
            raise SystemExit(f"{path}: no sequence in this file")
        return os.path.basename(path), seq, [], bool(circular) if circular is not None else True
    return rec.id, str(rec.seq).upper(), [], bool(circular) if circular is not None else True


def sites(seq, circular, named, panel):
    """-> ([(enzyme, [positions])] to tick, [enzymes asked for that do not cut])."""
    from Bio.Restriction import RestrictionBatch
    from Bio.Seq import Seq
    from Bio.Restriction.Restriction_Dictionary import rest_dict

    for e in named:
        if e not in rest_dict:
            raise SystemExit(f"no enzyme named {e} (names are case-sensitive: EcoRI, not EcoRl)")
    found = RestrictionBatch(list(named) + list(panel)).search(Seq(seq), linear=not circular)
    ticked, silent = [], []
    for enz, pos in found.items():
        name = str(enz)
        if name in named:
            (ticked if pos else silent).append((name, pos) if pos else name)
        elif len(pos) == 1:
            ticked.append((name, pos))
    return sorted(ticked, key=lambda t: t[1][0]), sorted(silent)


def cluster(ticked, length):
    """Sites too close to label separately -> one tick each.

    A polylinker puts ten unique cutters inside 50 bp; drawn one label each they overwrite each
    other and the map is unreadable, which is what both upstream packages do with them. A run of
    three or more sites within a window gets ONE tick saying how many cutters are in it, and the
    text output lists them all. -> [(label, position, [(enzyme, position)] it stands for)]
    """
    window = max(60, int(length * 0.02))
    flat = sorted(((p, e) for e, pos in ticked for p in pos))
    out, i = [], 0
    while i < len(flat):
        j = i + 1
        while j < len(flat) and flat[j][0] - flat[j - 1][0] <= window:
            j += 1
        group = flat[i:j]
        if len(group) >= 3:
            mid = (group[0][0] + group[-1][0]) // 2
            out.append((f"{group[0][1]}...{group[-1][1]} ({len(group)} cutters)", mid, group))
        else:
            for p, e in group:
                out.append((f"{e} ({p})", p, [(p, e)]))
        i = j
    return out


def draw_circular(name, length, feats, ticked, out):
    from plasmidcanvas.plasmid import Plasmid
    from plasmidcanvas.feature import ArrowFeature, RestrictionSite

    p = Plasmid(name, length)
    for kind, label, start, end, strand in feats:
        a = ArrowFeature(label, start, end, direction=strand)
        a.set_color(COLOURS.get(kind, "#a6a6a6"))
        p.add_feature(a)
    for label, pos, _ in cluster(ticked, length):
        site = RestrictionSite(label, pos)
        site.set_label_text(label)
        p.add_feature(site)
    p.save_to_file(out)


def draw_linear(name, length, feats, ticked, out):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from dna_features_viewer import GraphicFeature, GraphicRecord

    gf = [GraphicFeature(start=s, end=e, strand=d, label=lab,
                         color=COLOURS.get(kind, "#a6a6a6"))
          for kind, lab, s, e, d in feats]
    for enz, pos in ticked:
        for site in pos:
            gf.append(GraphicFeature(start=site, end=site + 1, strand=0, label=enz,
                                     color="#ffffff"))
    record = GraphicRecord(sequence_length=length, features=gf)
    ax, _ = record.plot(figure_width=12)
    ax.set_title(f"{name}  {length} bp, linear", loc="left", fontsize=10)
    ax.figure.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(ax.figure)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("map")
    ap.add_argument("--out", required=True)
    ap.add_argument("--enzyme", action="append", default=[],
                    help="tick this enzyme however many times it cuts; repeatable")
    ap.add_argument("--panel", choices=["common", "none"], default="common",
                    help="also tick the common-panel enzymes that cut exactly once")
    ap.add_argument("--name", help="title for the map (default: the record's own name)")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--circular", action="store_true")
    g.add_argument("--linear", action="store_true")
    args = ap.parse_args()

    topology = True if args.circular else (False if args.linear else None)
    name, seq, feats, circular = read(args.map, topology)
    name = args.name or name
    bad = set(seq) - set("ACGTN")
    if bad:
        print(f"{args.map}: the sequence holds {''.join(sorted(bad))}; enzyme sites are "
              "searched on ACGT only and may be missed", file=sys.stderr)

    ticked, silent = sites(seq, circular, args.enzyme,
                           PANEL if args.panel == "common" else [])

    print(f"{name}: {len(seq)} bp, {'circular' if circular else 'linear'}, "
          f"{len(feats)} annotated feature(s)")
    for kind, label, start, end, strand in sorted(feats, key=lambda f: f[2]):
        span = (end - start + 1)
        print(f"    {start}-{end} {'+' if strand == 1 else '-'} {span:>6} bp  "
              f"{kind:<14} {label}")
    if not feats:
        print("    no features annotated in this file: the map is drawn as the backbone alone")
    asked = [t for t in ticked if t[0] in args.enzyme]
    once = [t for t in ticked if t[0] not in args.enzyme]
    if once:
        print("  cuts once (common panel): "
              + ", ".join(f"{e} {p[0]}" for e, p in once))
    elif args.panel == "common":
        print("  no enzyme of the common panel cuts this molecule exactly once")
    for e, p in asked:
        print(f"  {e}: {len(p)} site(s) at {', '.join(str(x) for x in p)}")
    for e in silent:
        print(f"  {e}: does not cut")

    if circular:
        draw_circular(name, len(seq), feats, ticked, args.out)
    else:
        draw_linear(name, len(seq), feats, ticked, args.out)
    print(args.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
