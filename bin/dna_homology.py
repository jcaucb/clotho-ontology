#!/usr/bin/env python3
"""Perfect-identity blocks shared between the parts of an assembly, on both strands.

The failure this is for: an assembly whose junctions are all correct and which still comes
back chimeric, because two or more parts share a long stretch of identical sequence and
recombined across it. It is a different mechanism from overhang misannealing -- which
assembly/overhangs scores -- and no ligation matrix can see it.

The worst case is a LIBRARY: when every member shares one constant block, a crossover inside
that block is invisible in the sequencing read, because the block reads the same whichever
parent it came from. Pimar's Tlib3 recovered exactly this, across a 42 bp stuffer every one of
its 180 members carries.

The maximal-common-substring search is pydivsufsort's suffix array (MIT); no upstream code
is copied. That is the same engine pydna's common_sub_strings calls, checked to give identical
matches, without pinning pydna's twenty packages to reach one function.
What this adds: many parts rather than two, both strands, the block shared by EVERY member
called out as its own finding, each block attributed to the annotated feature it falls in, and
the length read against what is actually known about homologous recombination.
"""
import argparse
import os
import sys

COMPLEMENT = str.maketrans("ACGTacgtNn", "TGCAtgcaNn")

# RecA-dependent recombination needs a minimum efficient processing segment. Below ~20 bp
# crossover is rare in a recA+ host; by ~50 bp it is efficient; the numbers are host and
# pathway dependent, which is why these are bands and not a threshold.
BANDS = [
    (200, "VERY HIGH", "long enough that recombination is expected, not merely possible"),
    (50, "HIGH", "at or above the length where homologous recombination is efficient"),
    (20, "MODERATE", "above the minimum efficient processing segment for RecA"),
    (0, "LOW", "short; crossover here is unlikely in a recA- host"),
]


def revcomp(s):
    return s.translate(COMPLEMENT)[::-1]


def band(length):
    for floor, name, why in BANDS:
        if length >= floor:
            return name, why
    return "LOW", ""


def die(msg):
    sys.stderr.write("dna/homology: %s\n" % msg)
    raise SystemExit(1)


def feature_at(features, start, end):
    """The most specific annotated feature covering a block, if any."""
    best = None
    for f in features or []:
        fs, fe = f.get("start"), f.get("end")
        name = f.get("name") or f.get("type")
        if fs is None or fe is None or not name:
            continue
        if fs <= start and end <= fe:
            if best is None or (fe - fs) < best[0]:
                best = (fe - fs, name)
    return best[1] if best else None


def load(paths):
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import dna_search
    out = []
    for path in paths:
        try:
            records = dna_search.read_sequences(path)
        except Exception as exc:
            die("cannot read %s: %s" % (path, exc))
        if not records:
            die("%s holds no sequence this repository can read" % path)
        for name, _desc, seq, features in records:
            seq = "".join(str(seq).split()).upper()
            if not seq:
                continue
            out.append({"name": name or os.path.basename(path),
                        "file": os.path.basename(path),
                        "seq": seq, "features": features})
    return out


def main():
    ap = argparse.ArgumentParser(
        description="Find the perfect-identity blocks shared between assembly parts, "
                    "on both strands, that let them recombine.")
    ap.add_argument("part", nargs="+", metavar="FILE",
                    help="the parts: maps, a FASTA of several members, or a part table")
    ap.add_argument("--min", type=int, default=20, metavar="BP",
                    help="shortest block of perfect identity to report (default 20)")
    ap.add_argument("--top", type=int, default=15,
                    help="how many pairwise blocks to list (default 15)")
    ap.add_argument("--same-strand-only", action="store_true",
                    help="do not search the reverse complement")
    args = ap.parse_args()

    if args.min < 8:
        die("--min below 8 bp reports noise, not homology; a block that short occurs by chance.")

    seqs = load(args.part)
    if len(seqs) < 2:
        die("found only %d sequence; shared homology needs at least two parts to compare."
            % len(seqs))

    from pydivsufsort import common_substrings as common_sub_strings

    print("Shared homology between %d sequence(s) from %d file(s), blocks of %d bp or more"
          % (len(seqs), len(args.part), args.min))
    print("searching %s\n" % ("the given strand only" if args.same_strand_only
                              else "both strands"))
    for s in seqs:
        print("  %-28s %6d bp  [%s]" % (s["name"][:28], len(s["seq"]), s["file"]))
    print()

    # ---- every pair, both strands ---------------------------------------------
    found = []
    for i in range(len(seqs)):
        for j in range(i + 1, len(seqs)):
            a, b = seqs[i], seqs[j]
            for strand, target in (("+", b["seq"]),) + \
                    (() if args.same_strand_only else (("-", revcomp(b["seq"])),)):
                for (sx, sy, ln) in common_sub_strings(a["seq"], target, limit=args.min):
                    block = a["seq"][sx:sx + ln]
                    found.append((ln, a, b, sx, sy, strand, block))
    found.sort(key=lambda t: -t[0])

    # ---- the block every member shares, which is the library case -------------
    # Folded, not taken from the first pair: the block every member shares is very often a
    # SUBSTRING of a longer block two of them happen to share, so generating candidates from
    # one pair and testing them whole misses it. Seen to miss the Anderson promoters' own
    # 17 bp constant core before this was written as a fold.
    constant = None
    if len(seqs) >= 2:
        shortest = min(seqs, key=lambda s: len(s["seq"]))
        blocks = {shortest["seq"]}
        for s in seqs:
            if s is shortest:
                continue
            targets = [s["seq"]] + ([] if args.same_strand_only else [revcomp(s["seq"])])
            nxt = set()
            for b in blocks:
                for t in targets:
                    for (sx, _sy, ln) in common_sub_strings(b, t, limit=args.min):
                        nxt.add(b[sx:sx + ln])
            if not nxt:
                blocks = set()
                break
            # keep the field bounded; the longest survivors are the ones that matter
            blocks = set(sorted(nxt, key=len, reverse=True)[:40])
        if blocks:
            best = max(blocks, key=len)
            at = shortest["seq"].find(best)
            constant = (len(best), at if at >= 0 else 0, best, shortest)

    if constant:
        ln, sx, block, holder = constant
        name, why = band(ln)
        print("CONSTANT BLOCK SHARED BY ALL %d: %d bp  -- %s" % (len(seqs), ln, name))
        feat = feature_at(holder["features"], sx, sx + ln)
        print("  in %s at %d..%d%s" % (holder["name"], sx + 1, sx + ln,
                                       ", in %s" % feat if feat else ""))
        for k in range(0, ln, 60):
            print("    %s" % block[k:k + 60])
        print("  Every member carries this. A crossover inside it is INVISIBLE in the")
        print("  sequencing read, because the block reads the same whichever parent it came")
        print("  from -- so a chimera here is not merely possible, it is unreportable by")
        print("  sequencing the block itself. This is the Tlib3 shape.")
        print()
    else:
        print("No block of %d bp or more is shared by ALL %d sequences.\n"
              % (args.min, len(seqs)))

    # ---- pairwise ---------------------------------------------------------------
    if not found:
        print("No pair shares a block of %d bp or more. On this evidence the parts cannot"
              % args.min)
        print("recombine across perfect homology; see the closing note for what that does")
        print("not rule out.")
        return 0

    print("Pairwise blocks, longest first (%d of %d shown):"
          % (min(args.top, len(found)), len(found)))
    for ln, a, b, sx, sy, strand, block in found[:args.top]:
        name, why = band(ln)
        feat = feature_at(a["features"], sx, sx + ln)
        print("  %5d bp  %-9s %s @%d  x  %s @%d  (%s strand)%s"
              % (ln, name, a["name"][:20], sx + 1, b["name"][:20], sy + 1, strand,
                 "  [%s]" % feat if feat else ""))
    if len(found) > args.top:
        print("  ... and %d more at or above %d bp (--top to see them)"
              % (len(found) - args.top, args.min))
    print()

    longest = found[0]
    name, why = band(longest[0])
    print("Longest shared block is %d bp, %s: %s." % (longest[0], name, why))
    print()
    print("What this does NOT mean: perfect homology is the OPPORTUNITY for recombination,")
    print("not a prediction that it happened. Whether it does depends on the host (a recA-")
    print("cloning strain is far less prone than a recA+ one), on copy number and on how long")
    print("the molecules sit together. And the converse matters more: finding nothing here")
    print("does not clear an assembly, because misannealing overhangs cause chimeras by a")
    print("different route entirely -- that is assembly/overhangs, and the two checks are")
    print("complementary rather than alternatives. Only PERFECT identity is reported; near-")
    print("identical repeats recombine too and are not found here.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
