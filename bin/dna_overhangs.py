#!/usr/bin/env python3
"""Golden Gate overhangs checked as a SET, before the assembly is built.

The question this answers is not "is this overhang good" but "will these overhangs,
together, ligate into the one construct I drew" -- which is a property of the set and
cannot be seen one junction at a time.

The fidelity arithmetic is seqgate's, over NEB's empirical ligation datasets (Potapov
et al. 2018; Pryor et al. 2020): a real 256x256 matrix of observed ligation counts for
the chosen enzyme and reaction, not a model of base pairing. No upstream code is copied.

What this adds over calling seqgate directly: the overhangs are read OUT OF the real
part files through this repository's ApE-tolerant reader, so the set checked is the set
the enzyme will actually make rather than four strings typed by hand; the offending
PAIR is named rather than only a set score, because a number says a reaction will fail
and a pair says which two fragments to redesign; the type IIS sites sitting INSIDE the
parts are found and attributed to the feature they fall in, which is a different way to
lose an assembly and one seqgate does not look for; and each failure mode -- palindrome,
duplicate, reverse-complement collision -- is named as itself.
"""
import argparse
import os
import sys

# The enzymes NEB published ligation data for, with the overhang length each leaves.
ENZYMES = {
    "BsaI": 4, "BsmBI": 4, "Esp3I": 4, "BbsI": 4, "SapI": 3,
    "T4": 4,  # ligase-only datasets, 25C and 37C
}
COMPLEMENT = str.maketrans("ACGT", "TGCA")


def revcomp(s):
    return s.translate(COMPLEMENT)[::-1]


def die(msg):
    sys.stderr.write("dna/overhangs: %s\n" % msg)
    raise SystemExit(1)


def read_part(path, enzyme_name, ovhg_len):
    """Return (label, record, circular, [(cut_position, overhang, feature_name)]).

    Raises ValueError with the file named when the file cannot be read.
    """
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    import _genbank
    from Bio.Restriction import RestrictionBatch

    rec, circular = _genbank.read_genbank(path)
    enz = RestrictionBatch([enzyme_name]).get(enzyme_name)
    seq = rec.seq
    cuts = enz.search(seq, linear=not circular)
    out = []
    for p in cuts:
        overhang = str(seq[p - 1:p - 1 + ovhg_len]).upper()
        if len(overhang) < ovhg_len:
            # a site so near the end of a linear part that the overhang is not all there
            overhang = None
        out.append((p, overhang, feature_at(rec, p)))
    label = os.path.splitext(os.path.basename(path))[0]
    return label, rec, circular, out


def feature_at(rec, pos):
    """The annotated feature a cut position falls in, preferring a named gene/CDS."""
    best = None
    for f in rec.features:
        if f.type in ("source",) or f.location is None:
            continue
        try:
            start, end = int(f.location.start), int(f.location.end)
        except (TypeError, ValueError):
            continue
        if not (start <= pos <= end):
            continue
        name = None
        for key in ("gene", "label", "product", "note"):
            if f.qualifiers.get(key):
                name = f.qualifiers[key][0]
                break
        cand = "%s %s" % (f.type, name) if name else f.type
        # prefer the most specific (shortest) annotated feature
        if best is None or (end - start) < best[0]:
            best = (end - start, cand)
    return best[1] if best else None


def set_problems(named):
    """The ways a SET goes wrong that are true of the overhangs alone, each named as itself.

    `named` is [(label, overhang, where)]. Shared with the designer
    (dna_overhang_design.py) so a set PROPOSED there is judged by exactly the rules it is
    CHECKED by here; two copies of this list would drift, and a designed set would start
    passing a check the checker fails.
    """
    problems = []
    for _, a, _ in named:
        if a == revcomp(a):
            problems.append("PALINDROME  %s reads the same on both strands, so a fragment "
                            "carrying it ligates to ITSELF and to every other copy of that "
                            "junction, in either orientation." % a)
    seen = {}
    for _, a, where in named:
        seen.setdefault(a, []).append(where)
    for a, wheres in seen.items():
        if len(wheres) > 1:
            problems.append("DUPLICATE   %s is used at %d junctions (%s): they compete, and "
                            "the assembly can close with parts in the wrong order or left out."
                            % (a, len(wheres), "; ".join(wheres)))
    for i in range(len(named)):
        for j in range(i + 1, len(named)):
            a, b = named[i][1], named[j][1]
            if a != b and b == revcomp(a):
                problems.append("COLLISION   %s and %s are reverse complements, so the two "
                                "junctions anneal to each other exactly." % (a, b))
    return problems


def misannealing_pairs(matrix, distinct, threshold):
    """(ratio, a, b, off_counts, correct_counts) per misannealing pair, worst first.

    Junction a's overhang taking junction b's partner, as a fraction of a joining its own
    partner, over the measured counts. Shared with the designer, as `set_problems` is.
    """
    pairs = []
    for i in range(len(distinct)):
        for j in range(len(distinct)):
            if i == j:
                continue
            a, b = distinct[i], distinct[j]
            try:
                off = float(matrix.loc[a, revcomp(b)])
                right = float(matrix.loc[a, revcomp(a)])
            except KeyError:
                continue
            if right <= 0:
                continue
            ratio = off / right
            if ratio >= threshold:
                pairs.append((ratio, a, b, off, right))
    pairs.sort(reverse=True)
    return pairs


def matrix_for(enzyme, temperature, time):
    import seqgate
    if enzyme == "T4":
        return seqgate.get_annealing_matrix(enzyme="T4", temperature=temperature), \
            "T4 ligase, %s" % temperature
    return seqgate.get_annealing_matrix(enzyme=enzyme, temperature=temperature), \
        "%s, %s" % (enzyme, temperature)


def main():
    ap = argparse.ArgumentParser(
        description="Check a Golden Gate overhang set for the pairs that will misanneal.")
    ap.add_argument("--overhang", action="append", default=[], metavar="SEQ|NAME:SEQ",
                    help="an overhang in the planned set; repeat for each junction")
    ap.add_argument("--part", action="append", default=[], metavar="FILE",
                    help="a part's map; its enzyme sites and the overhangs they make are read out of it")
    ap.add_argument("--enzyme", default="BsaI", choices=sorted(ENZYMES),
                    help="the type IIS enzyme (default BsaI)")
    ap.add_argument("--temperature", default="37C", choices=["25C", "37C"])
    ap.add_argument("--time", default="01h", choices=["01h", "18h"])
    ap.add_argument("--threshold", type=float, default=0.01,
                    help="report a mispairing pair when it reaches this fraction of the "
                         "correct pairing (default 0.01)")
    args = ap.parse_args()

    if not args.overhang and not args.part:
        die("give at least one --overhang or --part. Nothing to check is not a passing set.")

    ovhg_len = ENZYMES[args.enzyme]

    # ---- collect the set -------------------------------------------------------
    named = []   # (label, overhang, where)
    for item in args.overhang:
        label, _, seq = item.rpartition(":")
        seq = seq.strip().upper()
        if set(seq) - set("ACGT"):
            die("overhang %r is not plain ACGT" % item)
        if len(seq) != ovhg_len:
            die("overhang %r is %d bases; %s leaves %d"
                % (seq, len(seq), args.enzyme, ovhg_len))
        named.append((label or seq, seq, "given"))

    parts = []
    for path in args.part:
        try:
            label, rec, circular, sites = read_part(path, args.enzyme, ovhg_len)
        except Exception as exc:                      # fail closed, per file, and say which
            die("cannot read %s: %s" % (path, exc))
        parts.append((label, path, rec, circular, sites))
        for pos, overhang, feat in sites:
            if overhang is None:
                continue
            where = "%s @%d%s" % (label, pos, " in %s" % feat if feat else "")
            named.append(("%s@%d" % (label, pos), overhang, where))

    overhangs = [o for _, o, _ in named]

    print("Golden Gate junction check -- %s, %s, %s"
          % (args.enzyme, args.temperature, args.time))
    print("NEB empirical ligation data via seqgate; %d overhang(s) in the set\n"
          % len(overhangs))
    for label, seq, where in named:
        print("  %-5s %s" % (seq, where if where != "given" else "given on the command line"))
    print()

    # ---- failure modes named as themselves -------------------------------------
    problems = set_problems(named)

    # ---- fidelity over the NEB matrix ------------------------------------------
    import seqgate
    try:
        matrix, which = matrix_for(args.enzyme, args.temperature, args.time)
    except Exception as exc:
        die("no NEB dataset for %s at %s: %s" % (args.enzyme, args.temperature, exc))

    distinct = sorted(set(overhangs))
    fidelity, per = seqgate.calculate_set_fidelity(matrix, distinct)

    # the offending PAIRS: junction i's overhang taking junction j's partner
    pairs = misannealing_pairs(matrix, distinct, args.threshold)

    print("SET FIDELITY %.4f" % fidelity)
    print("  the fraction of ligation events expected to be the CORRECT ones, over the")
    print("  measured counts for %s. 1.0000 is every junction joining only its own partner.\n"
          % which)

    if problems:
        for p in problems:
            print("  " + p)
        print()

    if pairs:
        print("  pairs that misanneal (at or above %.0f%% of the correct pairing):"
              % (args.threshold * 100))
        for ratio, a, b, off, right in pairs[:12]:
            print("    %s with the partner of %s  %.1f%% (%d against %d counts)"
                  % (a, b, ratio * 100, off, right))
        print("    -- a fragment ending %s joining where %s should have gone is a chimera\n"
              % (pairs[0][1], pairs[0][2]))
    elif not problems:
        print("  no pair in this set misanneals above %.0f%% in the measured data.\n"
              % (args.threshold * 100))

    worst = sorted(per.items(), key=lambda kv: kv[1])
    print("  per junction (its own share of correct ligation):")
    for oh, val in worst:
        flag = "  <-- the weakest" if val == worst[0][1] and len(worst) > 1 else ""
        print("    %s  %.4f%s" % (oh, val, flag))
    print()

    # ---- the other way to lose an assembly: sites INSIDE the parts -------------
    if parts:
        print("INTERNAL %s SITES" % args.enzyme)
        print("  a type IIS site inside a part is cut out along with the ends, so the part")
        print("  is destroyed in the same reaction that assembles it.")
        any_internal = False
        for label, path, rec, circular, sites in parts:
            top = "circular" if circular else "linear"
            print("  %s (%d bp, %s): %d site(s)" % (label, len(rec.seq), top, len(sites)))
            for pos, overhang, feat in sites:
                any_internal = True
                print("      @%-6d overhang %-5s %s"
                      % (pos, overhang or "(runs off the end)",
                         "in %s" % feat if feat else "outside any annotated feature"))
        if any_internal:
            print("  Every site listed above is a site in the part AS GIVEN. Two of them are")
            print("  the designed ends if you built the part with tails; the rest must be")
            print("  removed (see dna/optimise, which takes sites out with the protein held).")
        print()

    print("What this does NOT check: recombination between parts that share long stretches")
    print("of identical sequence, which is a different mechanism from overhang misannealing")
    print("and is not visible in a ligation matrix; whether the parts are the right length,")
    print("in frame, or expressed; methylation; and partial digestion.")

    # a bad set is a finding, not an error: exit 0 so the report is always readable
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
