#!/usr/bin/env python3
"""Draw Sanger reads over the plasmid map they were meant to confirm.

Built 2026-12-07, DIY inspired by sangerseq_viewer (ponnhide; reads drawn under the GenBank map
they align to). That tool is GPL-3.0, so nothing is taken from it and it is not wrapped. The
map's features are laid out by DNA Features Viewer (MIT), the reads aligned by mappy, the
minimap2 binding (MIT), the files read by Biopython (BSD-3-Clause, by its dual licence) and the
figure drawn by matplotlib (PSF-based), all pinned by the execution block in
sharables/ab1/map.json. The reference reader is dna_search.py's own, imported, not copied.

    ab1_map.py <map> <read> [<read> ...] --out <file.png> [--linear] [--min-quality Q]

A map is GenBank (ApE's .ape and .seq included), FASTA or plain sequence; a circular map is
searched across its origin. A read is an .ab1, trimmed on its quality trace first (Biopython's
abi-trim, the Mott algorithm, at --min-quality), or a .seq/.fasta taken as it is.

Each read is drawn as an arrow under the features, on the strand it read, with every base that
differs from the map ticked: a mismatch, a base the read has extra, a base the map has that the
read lacks. Any part of a read that lands nowhere on the map is drawn as a grey stub off the end
it leaves from, labelled with its length, so a read that runs into an insert, a transposon or
the wrong plasmid shows where it stops agreeing instead of reading as a short clean read. A
difference seen in two or more reads is listed as SHARED: that is the clone, not the read.

A read that aligns nowhere is listed and drawn as NOT ON THE MAP; it never silently drops out.
"""
import argparse
import os
import shutil
import sys
import tempfile
from collections import defaultdict

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import dna_search  # noqa: E402  the reference reader (ApE quirks included), one definition

COMP = str.maketrans("ACGTN", "TGCAN")
COLOURS = {"mismatch": "#D55E00", "insertion": "#CC79A7", "deletion": "#0072B2", "no call": "#bbbbbb"}
FEATURE_COLOURS = {"CDS": "#a6cee3", "promoter": "#b2df8a", "terminator": "#fb9a99",
                   "rep_origin": "#fdbf6f", "RBS": "#cab2d6", "primer_bind": "#ffff99"}


def topology(path):
    """'circular' or 'linear' from a GenBank LOCUS line; None when the file does not say."""
    try:
        with open(path, "r", errors="replace") as fh:
            head = fh.readline()
    except OSError:
        return None
    if head.startswith("LOCUS"):
        return "circular" if "circular" in head.lower() else "linear"
    return None


def read_reads(path, min_quality):
    """-> [(name, sequence, how)] for one file (a FASTA may hold several reads); raises when empty."""
    name = os.path.splitext(os.path.basename(path))[0]
    if path.lower().endswith((".ab1", ".abi")):
        from Bio import SeqIO
        raw = SeqIO.read(path, "abi")
        rec = SeqIO.read(path, "abi-trim") if min_quality is None else trim(raw, min_quality)
        return [(name, str(rec.seq).upper(), f"{len(raw.seq)} called, {len(rec.seq)} after trimming")]
    found = dna_search.read_sequences(path)
    if not found:
        raise ValueError("no sequence in it")
    many = len(found) > 1
    return [(rec[0] if many else name, rec[2], f"{len(rec[2])} bases, untrimmed (no trace)")
            for rec in found]


def trim(rec, q):
    """Mott trimming at an explicit quality cutoff: abi-trim's algorithm, whose cutoff Bio fixes."""
    qual = rec.letter_annotations["phred_quality"]
    cutoff = 10 ** (q / -10.0)
    best, score, start, best_span = 0, 0, 0, (0, 0)
    for i, ql in enumerate(qual):
        score += cutoff - 10 ** (ql / -10.0)
        if score < 0:
            score, start = 0, i + 1
        elif score > best:
            best, best_span = score, (start, i + 1)
    return rec[best_span[0]:best_span[1]]


def parse_cs(cs, r_st):
    """minimap2's short cs string -> [(ref_pos0, kind, ref_bases, read_bases)], on the + strand."""
    out, pos, i = [], r_st, 0
    while i < len(cs):
        op = cs[i]
        j = i + 1
        while j < len(cs) and cs[j] not in ":*+-":
            j += 1
        body = cs[i + 1:j]
        if op == ":":
            pos += int(body)
        elif op == "*":
            kind = "no call" if body[1].upper() == "N" else "mismatch"
            out.append((pos, kind, body[0].upper(), body[1].upper()))
            pos += 1
        elif op == "+":
            out.append((pos, "insertion", "", body.upper()))
        elif op == "-":
            out.append((pos, "deletion", body.upper(), ""))
            pos += len(body)
        i = j
    return out


def align(aligner, seq, L, circular):
    """-> list of hits for one read, best first, coordinates folded onto 0..L-1."""
    hits = []
    for h in aligner.map(seq, cs=True):
        diffs = parse_cs(h.cs, h.r_st)
        hits.append({"q_st": h.q_st, "q_en": h.q_en, "r_st": h.r_st, "r_en": h.r_en,
                     "strand": "+" if h.strand == 1 else "-", "mlen": h.mlen, "blen": h.blen,
                     "primary": h.is_primary, "diffs": diffs})
    # a circular map is indexed twice over; a hit wholly in the second copy is the first, again
    seen, out = set(), []
    for h in sorted(hits, key=lambda h: (-h["mlen"], h["r_st"])):
        if circular and h["r_st"] >= L:
            h["r_st"] -= L
            h["r_en"] -= L
            h["diffs"] = [(p - L, *rest) for p, *rest in h["diffs"]]
        key = (h["q_st"], h["q_en"], h["r_st"] % L)
        if key in seen:
            continue
        overlap = any(min(h["q_en"], o["q_en"]) - max(h["q_st"], o["q_st"]) > 0.5 * (h["q_en"] - h["q_st"])
                      for o in out)
        if overlap:
            continue
        seen.add(key)
        out.append(h)
    return out


def label(d, L):
    pos, kind, ref, alt = d
    p = pos % L + 1
    if kind in ("mismatch", "no call"):
        return f"{ref}{p}{alt}"
    if kind == "insertion":
        return f"ins{alt} after {pos % L}"
    return f"del{ref} at {p}" + (f"..{(pos + len(ref) - 1) % L + 1}" if len(ref) > 1 else "")


def off_map(hits, n, min_len):
    """-> [(start, end)] stretches of the read (0-based) that no aligned piece covers."""
    out, at = [], 0
    for h in sorted(hits, key=lambda h: h["q_st"]):
        if h["q_st"] - at >= min_len:
            out.append((at, h["q_st"]))
        at = max(at, h["q_en"])
    if n - at >= min_len:
        out.append((at, n))
    return out


def pieces(r_st, r_en, L):
    """A span on the doubled map -> one or two spans on 0..L (split at the origin)."""
    if r_en <= L:
        return [(r_st, r_en)]
    return [(r_st, L), (0, r_en - L)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("map", help="the plasmid or construct the reads should match: GenBank, ApE, FASTA or .seq")
    ap.add_argument("reads", nargs="+", help=".ab1 traces (trimmed on quality) or .seq/.fasta reads")
    ap.add_argument("--out", required=True, help="PNG to write (overwritten)")
    ap.add_argument("--linear", action="store_true", help="treat the map as linear even if it says circular")
    ap.add_argument("--min-quality", type=float, default=None, metavar="Q",
                    help="Mott trimming cutoff in Phred (default: Biopython's abi-trim, Q20)")
    ap.add_argument("--min-segment", type=int, default=30, metavar="N",
                    help="ignore aligned pieces shorter than N bases (default 30)")
    a = ap.parse_args()

    for path in [a.map] + a.reads:
        if not os.path.isfile(path):
            sys.exit(f"ab1_map: COULD NOT READ {path}: no such file")
    refs = dna_search.read_sequences(a.map)
    if not refs:
        sys.exit(f"ab1_map: COULD NOT READ the map {a.map}: no sequence in it")
    mname, _desc, ref, feats = refs[0]
    L = len(ref)
    circular = not a.linear and (topology(a.map) or "linear") == "circular"

    reads = []
    for path in a.reads:
        try:
            reads += [(path, *r) for r in read_reads(path, a.min_quality)]
        except Exception as e:
            sys.exit(f"ab1_map: COULD NOT READ {path}: {e}")

    import mappy
    aligner = mappy.Aligner(seq=ref + ref if circular else ref, preset="map-ont")
    if not aligner:
        sys.exit("ab1_map: minimap2 could not index the map")

    results = []
    for path, rname, seq, how in reads:
        hits = [h for h in align(aligner, seq, L, circular) if h["q_en"] - h["q_st"] >= a.min_segment]
        results.append((rname, seq, how, hits))

    covered = [0] * L
    shared = defaultdict(list)
    lines = []
    for rname, seq, how, hits in results:
        if not hits:
            lines.append(f"{rname}: {how}; NOT ON THE MAP (no piece of {a.min_segment}+ bases aligns)")
            continue
        h = hits[0]
        n = len(seq)
        pct = 100.0 * h["mlen"] / h["blen"] if h["blen"] else 0.0
        mism = [d for d in h["diffs"] if d[1] == "mismatch"]
        gaps = sum(len(d[2]) + len(d[3]) for d in h["diffs"] if d[1] in ("insertion", "deletion"))
        span = f"{h['r_st'] % L + 1}..{(h['r_en'] - 1) % L + 1} ({h['strand']})"
        lines.append(f"{rname}: {how}; aligns {span}, read bases {h['q_st'] + 1}-{h['q_en']}, "
                     f"{pct:.2f}% identity, {len(mism)} mismatch(es), {gaps} gap base(s)")
        for piece in hits:
            for s, e in pieces(piece["r_st"], piece["r_en"], L):
                for i in range(s, e):
                    covered[i] += 1
        for d in h["diffs"]:
            lines.append(f"    {d[1]:<9} {label(d, L)}")
            if d[1] != "no call":
                shared[(d[0] % L, d[1], d[2], d[3])].append(f"{rname}({h['strand']})")
        for extra in hits[1:]:
            lines.append(f"    also: read bases {extra['q_st'] + 1}-{extra['q_en']} align "
                         f"{extra['r_st'] % L + 1}..{(extra['r_en'] - 1) % L + 1} ({extra['strand']})")
        for s, e in off_map(hits, n, a.min_segment):
            shown = seq[s:s + 40]
            lines.append(f"    OFF THE MAP: read bases {s + 1}-{e} ({e - s} bp) align nowhere on it: "
                         f"{shown}{'...' if e - s > 40 else ''}")

    total = sum(1 for c in covered if c)
    print(f"{mname}: {L:,} bp {'circular' if circular else 'linear'}, {len(feats)} feature(s); "
          f"{len(results)} read(s)")
    for line in lines:
        print(line)
    for (pos, kind, ref_b, alt_b), who in sorted(shared.items()):
        if len(who) >= 2:
            print(f"SHARED {kind} {label((pos, kind, ref_b, alt_b), L)} in {len(who)} reads: {', '.join(who)}")
    print(f"coverage: {total:,} of {L:,} bp ({100.0 * total / L:.0f}%), "
          f"{sum(1 for c in covered if c >= 2):,} bp by two or more reads")
    for kind, name, s, e, _st in feats:
        n_cov = sum(1 for i in range(s, min(e, L)) if covered[i])
        if e > s and n_cov:
            state = "full" if n_cov == min(e, L) - s else f"{max(1, 100 * n_cov // (min(e, L) - s))}%"
            print(f"    {state:<5} {kind} {name}")

    draw(a.out, mname, L, circular, feats, results, covered)
    print(a.out)


def draw(out, mname, L, circular, feats, results, covered):
    cfg = tempfile.mkdtemp(prefix="ab1-map-")
    os.environ["MPLCONFIGDIR"] = cfg
    # the macOS system-font scan hangs with nobody logged in; bundled fonts only
    os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from dna_features_viewer import GraphicFeature, GraphicRecord

        gfeats = [GraphicFeature(start=s, end=e, strand=1 if st == "+" else -1,
                                 color=FEATURE_COLOURS.get(k, "#dddddd"), label=n or k)
                  for k, n, s, e, st in feats if e > s and (n or k != "misc_feature")]
        nread = len(results)
        fig = plt.figure(figsize=(14, 3.2 + 0.42 * nread))
        gs = fig.add_gridspec(3, 1, height_ratios=[3.0, 0.35, 0.4 + 0.42 * nread], hspace=0.08)
        ax_f = fig.add_subplot(gs[0])
        GraphicRecord(sequence_length=L, features=gfeats).plot(ax=ax_f, with_ruler=False,
                                                               strand_in_label_threshold=7)
        ax_c = fig.add_subplot(gs[1], sharex=ax_f)
        ax_c.fill_between(range(L), covered, step="post", color="#999999", lw=0)
        ax_c.set_ylim(0, max(max(covered), 1) + 0.2)
        ax_c.set_yticks([])
        ax_c.tick_params(labelbottom=False)
        ax_c.set_ylabel("cover", fontsize=7, rotation=0, ha="right", va="center")
        ax_r = fig.add_subplot(gs[2], sharex=ax_f)
        for row, (rname, seq, how, hits) in enumerate(results):
            y = nread - row
            ax_r.text(-0.01 * L, y, rname, ha="right", va="center", fontsize=8)
            if not hits:
                ax_r.text(0, y, "NOT ON THE MAP", va="center", fontsize=8, color="#D55E00")
                continue
            for i, h in enumerate(hits):
                for s, e in pieces(h["r_st"], h["r_en"], L):
                    ax_r.add_patch(plt.Rectangle((s, y - 0.17), e - s, 0.34, lw=0,
                                                 color="#56B4E9" if i == 0 else "#a6d8f2"))
                tip_at = (h["r_en"] - 1) % L if h["strand"] == "+" else h["r_st"] % L
                ax_r.plot(tip_at, y, marker=">" if h["strand"] == "+" else "<", color="#0072B2", ms=7)
                for pos, kind, _rb, _ab in h["diffs"]:
                    ax_r.plot([pos % L, pos % L], [y - 0.3, y + 0.3], color=COLOURS[kind], lw=1.6)
            # what lands nowhere: a grey stub off the piece it leaves from, with its length
            for s, e in off_map(hits, len(seq), 30):
                before = [h for h in hits if h["q_en"] <= s]
                h = max(before, key=lambda h: h["q_en"]) if before else min(hits, key=lambda h: h["q_st"])
                leaves_from_end = bool(before)
                leaves_right = leaves_from_end == (h["strand"] == "+")
                at = (h["r_en"] - 1) % L if leaves_right else h["r_st"] % L
                w = 0.03 * L
                ax_r.add_patch(plt.Rectangle((at if leaves_right else at - w, y - 0.1), w, 0.2,
                                             color="#999999", lw=0))
                ax_r.text(at + (w if leaves_right else -w), y + 0.22, f"{e - s} bp off the map",
                          fontsize=7, color="#555555", ha="left" if leaves_right else "right")
        ax_r.set_ylim(0.4, nread + 0.6)
        ax_r.set_yticks([])
        ax_r.set_xlim(0, L)
        for ax in (ax_c, ax_r):
            for side in ("top", "right", "left"):
                ax.spines[side].set_visible(False)
        handles = [plt.Line2D([], [], color=c, lw=2, label=k) for k, c in COLOURS.items()]
        ax_r.legend(handles=handles, loc="upper right", bbox_to_anchor=(1, -0.25 / max(nread, 1)),
                    ncol=3, fontsize=8, frameon=False)
        ax_r.set_xlabel("position on the map (bp)", fontsize=8)
        fig.suptitle(f"{mname}: {L:,} bp {'circular' if circular else 'linear'}, {nread} read(s)",
                     x=0.01, ha="left", fontsize=11)
        fig.savefig(out, dpi=110, bbox_inches="tight", metadata={"Software": None})
        plt.close(fig)
    finally:
        shutil.rmtree(cfg, ignore_errors=True)


if __name__ == "__main__":
    main()
