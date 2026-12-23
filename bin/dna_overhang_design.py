#!/usr/bin/env python3
"""A Golden Gate overhang set DESIGNED, not merely condemned.

dna/overhangs scores the set an assembly will ligate through and names the pairs that
misanneal. It cannot propose a better one, so a failing design is told it will fail and
left there. This proposes the set: either freely, for an assembly with N junctions, or --
the case that matters -- CHOSEN OUT OF THE REAL PARTS, one overhang per junction window,
so the junctions the parts already fix are honoured and the assembly stays scarless.

The arithmetic is seqgate's, over NEB's empirical ligation datasets (Potapov et al. 2018;
Pryor et al. 2020): simulated annealing over a measured 256x256 matrix of ligation counts,
and a solver that picks one cut position per window. No upstream code is copied.

What this adds over calling seqgate directly: the junction windows are read OUT OF the real
part files through this repository's shared reader, so the overhangs proposed are ones the
enzyme can actually make there, each reported at its coordinate in the part and in the
feature it falls in; a set you already have can be handed in with --replace and is REPAIRED
rather than regenerated, keeping every overhang that was not implicated so the design that
has to change is the smallest one; and the proposal is judged by exactly the rules
dna/overhangs checks by, because both import them from the same file.

    dna_overhang_design.py --junctions 6
    dna_overhang_design.py --replace ACCC,ACCT,GCTT
    dna_overhang_design.py --junction parts.fasta:crtE:895-924 --junction ...
"""
import argparse
import os
import re
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dna_overhangs import (ENZYMES, matrix_for, misannealing_pairs, revcomp,  # noqa: E402
                           set_problems)

WINDOW = re.compile(r"^(?P<path>.+?)(?::(?P<name>[^:]*))?:(?P<a>\d+)-(?P<b>\d+)$")


def die(msg):
    sys.stderr.write("dna/overhang-design: %s\n" % msg)
    raise SystemExit(1)


def read_window(spec):
    """FILE[:RECORD]:START-END -> (label, sequence, start, path). 1-based, inclusive."""
    m = WINDOW.match(spec)
    if not m:
        die("--junction %r is not FILE:START-END or FILE:RECORD:START-END (1-based, "
            "inclusive), for example parts.fasta:crtE:895-924" % spec)
    path, name, a, b = m.group("path"), m.group("name"), int(m.group("a")), int(m.group("b"))
    if not os.path.exists(path):
        die("no such file: %s" % path)
    import dna_search
    try:
        records = dna_search.read_sequences(path)
    except Exception as exc:
        die("cannot read %s: %s" % (path, exc))
    if not records:
        die("%s holds no sequence this can read (FASTA, GenBank, ApE, a part table or a "
            "plain sequence)" % path)
    if name:
        hit = [r for r in records if r[0] == name]
        if not hit:
            die("%s holds no record called %r; it holds: %s"
                % (path, name, ", ".join(r[0] for r in records[:12])))
        rec = hit[0]
    elif len(records) > 1:
        die("%s holds %d records, so name the one the junction is in: FILE:RECORD:START-END. "
            "It holds: %s" % (path, len(records), ", ".join(r[0] for r in records[:12])))
    else:
        rec = records[0]
    seq = str(rec[2]).upper()
    if not 1 <= a <= b <= len(seq):
        die("window %d-%d is outside %s, which is %d bases" % (a, b, rec[0], len(seq)))
    return rec[0], seq[a - 1:b], a, path


def main():
    ap = argparse.ArgumentParser(
        description="Design a Golden Gate overhang set: freely, out of the real junction "
                    "windows, or by repairing a set that fails.")
    ap.add_argument("--junctions", type=int, metavar="N",
                    help="design a free set of N overhangs (no sequence constraint)")
    ap.add_argument("--junction", action="append", default=[],
                    metavar="FILE[:RECORD]:START-END",
                    help="a window, in a real part, the junction must fall inside; the "
                         "overhang is chosen from the sequence there. Repeat per junction")
    ap.add_argument("--replace", metavar="SEQ,SEQ,...",
                    help="the set you have now: it is scored, the overhangs implicated in a "
                         "misannealing pair or a named failure are replaced, and the rest kept")
    ap.add_argument("--fixed", action="append", default=[], metavar="SEQ",
                    help="an overhang the design must keep as it is (repeatable)")
    ap.add_argument("--forbid", action="append", default=[], metavar="SEQ",
                    help="an overhang, and its reverse complement, to keep out (repeatable)")
    ap.add_argument("--enzyme", default="BsaI", choices=sorted(ENZYMES))
    ap.add_argument("--temperature", default="37C", choices=["25C", "37C"])
    ap.add_argument("--time", default="01h", choices=["01h", "18h"])
    ap.add_argument("--gc-min", type=float, default=0.0)
    ap.add_argument("--gc-max", type=float, default=1.0)
    ap.add_argument("--threshold", type=float, default=0.01,
                    help="report a misannealing pair at this fraction of the correct "
                         "pairing (default 0.01), as dna/overhangs does")
    ap.add_argument("--iterations", type=int, default=5000)
    ap.add_argument("--seed", type=int, default=1,
                    help="the annealing seed; the same seed gives the same set (default 1)")
    args = ap.parse_args()

    modes = [bool(args.junctions), bool(args.junction), bool(args.replace)]
    if sum(modes) != 1:
        die("give exactly one of --junctions N, --junction WINDOW (repeatable) or "
            "--replace SEQ,SEQ. Designing with no constraint at all and repairing a set "
            "are different questions.")

    ovhg_len = ENZYMES[args.enzyme]

    def check(seqs, what):
        for s in seqs:
            if set(s) - set("ACGT"):
                die("%s %r is not plain ACGT" % (what, s))
            if len(s) != ovhg_len:
                die("%s %r is %d bases; %s leaves %d"
                    % (what, s, len(s), args.enzyme, ovhg_len))

    fixed = [s.strip().upper() for s in args.fixed]
    forbid = [s.strip().upper() for s in args.forbid]
    check(fixed, "--fixed")
    check(forbid, "--forbid")

    # Everything that can refuse is settled before a line of the report is printed: a header
    # followed by a refusal reads as though the run had started and then broken.
    have = []
    if args.replace:
        have = [s.strip().upper() for s in args.replace.split(",") if s.strip()]
        check(have, "--replace")
        if not have:
            die("--replace was given no overhangs")
    if args.junctions is not None and args.junctions < 2:
        die("an assembly with fewer than two junctions has no set to design")
    windows = [read_window(s) for s in args.junction]

    import seqgate
    try:
        matrix, which = matrix_for(args.enzyme, args.temperature, args.time)
    except Exception as exc:
        die("no NEB dataset for %s at %s: %s" % (args.enzyme, args.temperature, exc))

    def report(label, overhangs, wheres=None):
        """Score a set by the rules dna/overhangs checks by, and print it."""
        named = [(o, o, (wheres or {}).get(i, "proposed"))
                 for i, o in enumerate(overhangs)]
        distinct = sorted(set(overhangs))
        fidelity, per = seqgate.calculate_set_fidelity(matrix, distinct)
        pairs = misannealing_pairs(matrix, distinct, args.threshold)
        problems = set_problems(named)
        print("%s  SET FIDELITY %.4f" % (label, fidelity))
        for p in problems:
            print("    " + p)
        if pairs:
            print("    pairs that misanneal (at or above %.0f%% of the correct pairing):"
                  % (args.threshold * 100))
            for ratio, a, b, off, right in pairs[:8]:
                print("      %s with the partner of %s  %.1f%% (%d against %d counts)"
                      % (a, b, ratio * 100, off, right))
        elif not problems:
            print("    no pair misanneals above %.0f%% in the measured data."
                  % (args.threshold * 100))
        return fidelity, per, pairs, problems

    print("Golden Gate overhang DESIGN -- %s" % which)
    print("NEB empirical ligation data via seqgate; seed %d\n" % args.seed)

    # ---- mode 1: repair a set that fails ----------------------------------------
    if args.replace:
        print("THE SET YOU HAVE: %s" % " ".join(have))
        fid0, per0, pairs0, problems0 = report("   ", have)
        guilty = {a for _, a, _, _, _ in pairs0} | {b for _, _, b, _, _ in pairs0}
        for o in have:
            if o == revcomp(o) or have.count(o) > 1:
                guilty.add(o)
            if any(x != o and x == revcomp(o) for x in have):
                guilty.add(o)
        keep = [o for o in have if o not in guilty]
        if not guilty:
            print("\nNothing in this set is implicated, so there is nothing to replace. "
                  "A set that already works is left alone.")
            return 0
        print("\n  keeping   %s" % (" ".join(keep) or "(nothing: every overhang is implicated)"))
        print("  replacing %s" % " ".join(sorted(guilty)))
        proposed, score = seqgate.optimize_overhang_set(
            len(have), enzyme=args.enzyme, temperature=args.temperature,
            fixed_overhangs=tuple(keep + fixed),
            forbidden_overhangs=tuple(forbid) + tuple(sorted(guilty)),
            gc_min=args.gc_min, gc_max=args.gc_max,
            iterations=args.iterations, random_seed=args.seed)
        print("\nTHE SET PROPOSED: %s" % " ".join(proposed))
        fid1, _, _, _ = report("   ", proposed)
        print("\n  %.4f -> %.4f, %d of %d junctions changed"
              % (fid0, fid1, len(guilty), len(have)))
        new = [o for o in proposed if o not in keep]
        print("  the junctions to redesign carry %s instead" % " ".join(new))

    # ---- mode 2: one overhang per real junction window --------------------------
    elif args.junction:
        print("JUNCTION WINDOWS")
        for label, seq, start, path in windows:
            print("  %-22s %s:%d-%d  %d bases"
                  % (label, os.path.basename(path), start, start + len(seq) - 1, len(seq)))
        print()
        sel = seqgate.OverhangsSelector(gc_min=args.gc_min, gc_max=args.gc_max)
        sel.initialize(temperature=args.temperature, enzyme=args.enzyme,
                       forbidden_overhangs=tuple(forbid) or None,
                       external_overhangs=tuple(fixed) or None)
        try:
            result = sel.cut_sequences([w[1] for w in windows], include_extremities=True)
        except Exception as exc:
            die("the solver could not run over these windows: %s" % exc)
        if result is None:
            die("no set of compatible overhangs exists inside these windows. Widen a window, "
                "drop a --forbid, or relax --gc-min/--gc-max; a window of %d bases offers only "
                "%d cut positions."
                % (min(len(w[1]) for w in windows),
                   max(1, min(len(w[1]) for w in windows) - ovhg_len + 1)))
        candidates, _ = result
        chosen, wheres = [], {}
        print("CHOSEN, one per window")
        for i, (cand, (label, seq, start, path)) in enumerate(zip(candidates, windows)):
            oh = cand["sequence"].upper()
            at = start + int(cand["location"])
            chosen.append(oh)
            wheres[i] = "%s @%d" % (label, at)
            print("  %-5s  %s at %d  (%d bases into the window)"
                  % (oh, label, at, int(cand["location"])))
        print()
        fid, _, _, _ = report("THE SET PROPOSED (%s)" % " ".join(chosen), chosen, wheres)
        if fixed:
            print("\n  with the overhangs you fixed (%s) held out of the pool as given."
                  % " ".join(fixed))

    # ---- mode 3: a free set -----------------------------------------------------
    else:
        proposed, score = seqgate.optimize_overhang_set(
            args.junctions, enzyme=args.enzyme, temperature=args.temperature,
            fixed_overhangs=tuple(fixed), forbidden_overhangs=tuple(forbid),
            gc_min=args.gc_min, gc_max=args.gc_max,
            iterations=args.iterations, random_seed=args.seed)
        print("THE SET PROPOSED: %s" % " ".join(proposed))
        report("   ", proposed)
        if fixed:
            print("\n  keeping %s as given." % " ".join(fixed))

    print()
    print("A DESIGNED SET IS A PREDICTION OVER MEASURED LIGATION COUNTS, NOT A RESULT.")
    print("It says nothing about: type IIS sites sitting inside the parts, which destroy a")
    print("part in the same reaction that assembles it (dna/overhangs --part finds those);")
    print("recombination between parts sharing long identical stretches, a different")
    print("mechanism no ligation matrix can see (dna/homology); whether the overhangs can be")
    print("built into the oligos at all; methylation; and partial digestion.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
