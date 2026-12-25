#!/usr/bin/env python3
"""Check a set of primers for the structures that make a PCR fail, before the oligos are ordered.

    python3 bin/oligo_structure.py OLIGOS [--temp 60] [--pair A,B] [options]

OLIGOS is a FASTA, a table whose first two columns are name and sequence (tab, comma or
semicolon separated -- the shape an order file already has), or a construction file, whose
`oligo` lines are read.

What it reports, per oligo: the hairpin it folds into at the annealing temperature, with the
fact that matters most about a hairpin said separately -- whether it pairs the 3' end, which
is what stops the polymerase extending; the oligo's worst self-dimer; and the composition of
its last five bases, the 3' clamp. Then every cross-dimer between two oligos in the set, which
is the failure a pair has and neither oligo has alone.

IT DELIBERATELY REPORTS NO MELTING TEMPERATURE. The Tm model for this group's work is decided
and implemented in C6-Multiplatform (src/C6-Tm.js, with src/C6-Anneal.js and
docs/PCR-ANNEAL-SPEC.md); a second implementation here would be a second answer to a settled
question. Ask C6 for the Tm and this for the structures -- which is the gap C6 names in
docs/QUICKCHANGE-SPEC.md ("Primer dimers, template secondary structure, extension efficiency.
Nothing in C6 models" them).

No network, no credentials, nothing written outside what you name.
"""
import argparse
import os
import sys

import seqfold

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from seq_primers import read_oligos                                    # noqa: E402  one reader
import cf_draw                                                         # noqa: E402

COMP = str.maketrans("ACGT", "TGCA")
CF_REFUSAL = None            # why the file did not read as a construction file, if it did not


def die(msg):
    sys.stderr.write("error: %s\n" % msg)
    raise SystemExit(1)


def read_any(path):
    """(oligos, skipped, kind, reactions) -- oligos as [(name, sequence)] from a construction
    file's oligo lines, a FASTA or a name/sequence table. A construction file is tried first and
    only believed when it declares oligos with sequences, so an ordinary two-column table is
    never read as one; from one, `reactions` is [(product, [oligo names])] for each PCR, which
    says which oligos are ever in the same tube."""
    if not os.path.exists(path):
        die("no such file: %s" % path)
    # cf_draw refuses a file that is not a construction file by exiting with its reason. Here
    # that is a probe, not a verdict: an oligo order table is not a construction file and must
    # not die on the way to being read as what it is. The reason is kept and only used if
    # nothing else can read the file either.
    global CF_REFUSAL
    try:
        steps, declared = cf_draw.parse(path)
    except SystemExit as exc:
        CF_REFUSAL, steps, declared = str(exc), [], {}
    except Exception as exc:
        CF_REFUSAL, steps, declared = str(exc), [], {}
    oligos = [(n, s.upper()) for n, (kind, s) in declared.items() if kind == "oligo" and s]
    if oligos:
        named = {n for n, _ in oligos}
        reactions = [(s[4], [m for m in s[2] if m in named])
                     for s in steps if s[1].lower() == "pcr"]
        return oligos, 0, "construction file", [r for r in reactions if len(r[1]) > 1]
    rows, skipped = read_oligos(path)
    return [(n, s.upper()) for n, s in rows], skipped, "oligo list", []


def hairpin(seq, temp):
    """(dG, dot-bracket, paired-3'-bases) for the oligo folded on itself."""
    structs = seqfold.fold(seq, temp=temp)
    dg = seqfold.dg(seq, temp=temp)
    try:
        bracket = seqfold.dot_bracket(seq, structs)
    except Exception:
        bracket = "." * len(seq)
    if len(bracket) != len(seq):
        bracket = (bracket + "." * len(seq))[:len(seq)]
    end = sum(1 for c in bracket[-3:] if c in "()")
    return dg, bracket, end


def best_dimer(a, b):
    """The two duplexes that matter, found by sliding one oligo against the other's 3'-to-5'
    direction and taking complementary runs: (the longest run that holds either oligo's own 3'
    terminal base, the longest run anywhere). Either may be None.

    Both sequences are written 5'->3'. In a duplex the second runs the other way, so b is
    reversed and a[i] is compared with the complement of that reversed base. The two are kept
    apart deliberately: a long internal run only ties the two oligos up, while a run holding a
    3' terminal base is the base the polymerase extends from, which is what turns a dimer into
    a product and the reaction into primer-dimer."""
    br = b[::-1]
    end_best = any_best = None
    for off in range(-(len(br) - 1), len(a)):
        run = total = 0
        start = None
        runs = []
        for i in range(len(a)):
            k = i - off
            if 0 <= k < len(br) and a[i] == br[k].translate(COMP):
                total += 1
                if run == 0:
                    start = i
                run += 1
            else:
                if run:
                    runs.append((run, start, i - 1))
                run = 0
        if run:
            runs.append((run, start, len(a) - 1))
        for length, i0, i1 in runs:
            # a's 3' end is a[-1]; b's 3' end is br[0], which sits at a-index off.
            anchored = (i1 == len(a) - 1) or (i0 <= off <= i1)
            hit = {"length": length, "total": total, "anchored": anchored,
                   "offset": off, "i0": i0, "i1": i1}
            if any_best is None or (length, total) > (any_best["length"], any_best["total"]):
                any_best = hit
            if anchored and (end_best is None
                             or (length, total) > (end_best["length"], end_best["total"])):
                end_best = hit
    return end_best, any_best


def draw_dimer(a, b, d):
    """The duplex as two lines with the pairing between them, in the oligos' own directions."""
    off = d["offset"]
    br = b[::-1]
    lead_a = max(0, -off)
    lead_b = max(0, off)
    top = " " * lead_a + a
    bot = " " * lead_b + br
    width = max(len(top), len(bot))
    top, bot = top.ljust(width), bot.ljust(width)
    mid = "".join("|" if (t in "ACGT" and o in "ACGT" and t == o.translate(COMP)) else " "
                  for t, o in zip(top, bot))
    return ["5'-%s-3'" % top, "   %s   " % mid, "3'-%s-5'" % bot]


def dimer_calls(end_d, any_d, args):
    """[(mark, hit)] for one pair of oligos: a FAIL for a 3'-anchored run long enough to be
    extended, a WATCH for a long internal one, and both when both are there -- they are
    different failures and reporting only the worse one hides the other."""
    out = []
    if end_d and end_d["length"] >= args.dimer_end:
        out.append(("FAIL", end_d))
    if any_d and any_d["length"] >= args.dimer_internal and not (
            end_d and any_d["i0"] == end_d["i0"] and any_d["offset"] == end_d["offset"]):
        out.append(("WATCH", any_d))
    return out or [("ok", any_d)]


def describe_dimer(end_d, any_d):
    """What to say when neither run crosses a threshold: both numbers, not the better one."""
    if not any_d:
        return "nothing pairs"
    return ("none worth reporting (longest run %d bp, longest reaching a 3' end %s)"
            % (any_d["length"], "%d bp" % end_d["length"] if end_d else "none"))


def verdict(flags):
    return "FAIL" if "FAIL" in flags else ("WATCH" if "WATCH" in flags else "ok")


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("oligos", help="FASTA, name/sequence table, or a construction file")
    ap.add_argument("--temp", type=float, default=60.0,
                    help="annealing temperature in C the structures are judged at (default 60)")
    ap.add_argument("--hairpin-dg", type=float, default=-2.0,
                    help="a hairpin at or below this dG is reported (default -2.0 kcal/mol)")
    ap.add_argument("--dimer-end", type=int, default=5,
                    help="3'-anchored complementary run at or above this fails (default 5 bp)")
    ap.add_argument("--dimer-internal", type=int, default=8,
                    help="internal complementary run at or above this is watched (default 8 bp)")
    ap.add_argument("--only", help="comma-separated oligo names to check, instead of all of them")
    ap.add_argument("--draw", action="store_true", help="draw every dimer reported")
    args = ap.parse_args()

    oligos, skipped, kind, reactions = read_any(args.oligos)
    if args.only:
        want = [w.strip() for w in args.only.split(",") if w.strip()]
        have = dict(oligos)
        missing = [w for w in want if w not in have]
        if missing:
            die("%s names no oligo in %s (it holds: %s)"
                % (", ".join(missing), args.oligos, ", ".join(n for n, _ in oligos)))
        oligos = [(w, have[w]) for w in want]
    if not oligos:
        die("no oligos could be read from %s -- expected a construction file's oligo lines, "
            "a FASTA, or name and sequence as the first two columns%s"
            % (args.oligos, "; read as a construction file it says: %s" % CF_REFUSAL
               if CF_REFUSAL else ""))
    bad = [(n, sorted(set(s) - set("ACGT"))) for n, s in oligos if set(s) - set("ACGT")]
    if bad:
        die("%s" % "; ".join(
            "%s carries %s, which is not a single sequence to fold -- a degenerate or "
            "ambiguous oligo has no one structure, so it is refused rather than guessed at"
            % (n, "/".join(c)) for n, c in bad))

    print("%d oligo(s) read from %s (%s)%s"
          % (len(oligos), args.oligos, kind,
             ", %d row(s) skipped" % skipped if skipped else ""))
    print("structures judged at %.1f C; no salt or strand-concentration model, so a dimer is "
          "counted in base pairs, not in dG" % args.temp)
    print("NO MELTING TEMPERATURE IS REPORTED HERE: C6-Multiplatform owns the Tm model "
          "(src/C6-Tm.js). This answers only what C6 says it does not model.")
    print("")

    results = {}
    for name, seq in oligos:
        flags = []
        gc = 100.0 * sum(1 for c in seq if c in "GC") / len(seq)
        dg, bracket, end3 = hairpin(seq, args.temp)
        clamp = seq[-5:]
        gc_clamp = sum(1 for c in clamp if c in "GC")
        print("%s  %d nt  %.1f%% GC" % (name, len(seq), gc))
        print("  sequence   5'-%s-3'" % seq)
        if dg <= args.hairpin_dg:
            print("  hairpin    %+.1f kcal/mol at %.1f C" % (dg, args.temp))
            print("             %s" % bracket)
            if end3:
                print("             PAIRS THE 3' END (%d of the last 3 bases): the polymerase "
                      "has nothing free to extend from" % end3)
                flags.append("FAIL")
            else:
                print("             the 3' end is free, so it can still prime; a hairpin this "
                      "stable lowers how much oligo is available")
                flags.append("WATCH")
        else:
            print("  hairpin    none at or below %+.1f kcal/mol (folds at %+.1f)"
                  % (args.hairpin_dg, dg))
        end_d, any_d = best_dimer(seq, seq)
        for mark, d in dimer_calls(end_d, any_d, args):
            if mark == "ok":
                print("  self-dimer %s" % describe_dimer(end_d, any_d))
                continue
            print("  self-dimer %d bp %s run (%d bp paired in all)  %s"
                  % (d["length"], "3'-anchored" if d["anchored"] else "internal",
                     d["total"], mark))
            flags.append(mark)
            if args.draw:
                for line in draw_dimer(seq, seq, d):
                    print("             %s" % line)
        note = []
        if gc_clamp == 0:
            note.append("no G or C in the last 5 bases: a weak 3' end that primes poorly")
            flags.append("WATCH")
        elif gc_clamp >= 4:
            note.append("%d of the last 5 bases are G or C: a 3' end strong enough to prime in "
                        "the wrong place" % gc_clamp)
            flags.append("WATCH")
        print("  3' clamp   %s, %d/5 G or C%s"
              % (clamp, gc_clamp, " -- " + "; ".join(note) if note else ""))
        print("  %s" % verdict(flags))
        print("")
        results[name] = flags

    pair_marks = []
    if len(oligos) > 1:
        names = [n for n, _ in oligos]
        seqs = dict(oligos)
        together = {}
        for product, members in reactions:
            for a, b in ((x, y) for x in members for y in members if x < y):
                together.setdefault((a, b), []).append(product)
        pairs = [(na, nb) for i, na in enumerate(names) for nb in names[i + 1:]]
        meeting = [p for p in pairs if tuple(sorted(p)) in together] if reactions else pairs
        apart = [p for p in pairs if p not in meeting]

        if meeting:
            print("cross-dimers%s:"
                  % (" between oligos the file puts in the same PCR" if reactions else
                     " (every pair in the set)"))
        for na, nb in meeting:
            where = together.get(tuple(sorted((na, nb))), [])
            end_d, any_d = best_dimer(seqs[na], seqs[nb])
            for mark, d in dimer_calls(end_d, any_d, args):
                label = "%s / %s%s" % (na, nb, " (in %s)" % ", ".join(where) if where else "")
                if mark == "ok":
                    print("  %s  %s" % (label, describe_dimer(end_d, any_d)))
                    continue
                print("  %s  %d bp %s run (%d bp paired in all)  %s"
                      % (label, d["length"],
                         "3'-anchored" if d["anchored"] else "internal", d["total"], mark))
                pair_marks.append((na, nb, mark, where))
                if args.draw:
                    for line in draw_dimer(seqs[na], seqs[nb], d):
                        print("      %s" % line)
        if meeting:
            print("")
        if apart:
            # Overlap assemblies DESIGN their primers to be complementary across a junction --
            # a Gibson or SOE pair is complementary on purpose. Those oligos are never in the
            # same tube, so the complementarity is the design working, not a dimer. Reported,
            # because the file could be wrong, but never counted against an oligo.
            print("pairs this file never puts in the same reaction (complementarity here is "
                  "the design, not a dimer):")
            for na, nb in apart:
                end_d, any_d = best_dimer(seqs[na], seqs[nb])
                print("  %s / %s  longest run %s bp, longest reaching a 3' end %s"
                      % (na, nb, any_d["length"] if any_d else 0,
                         "%d bp" % end_d["length"] if end_d else "none"))
            print("")

    # An oligo's own structure is a property of the oligo and is reported against it. A
    # cross-dimer is a property of a PAIR and is reported as one: saying "oGho10 will fail"
    # because it dimerises with an oligo it is never in a tube with would condemn a perfectly
    # good primer, which is the opposite of what this is for.
    fails = [n for n, f in results.items() if verdict(f) == "FAIL"]
    watch = [n for n, f in results.items() if verdict(f) == "WATCH"]
    if fails:
        print("%d oligo(s) whose OWN structure would fail: %s" % (len(fails), ", ".join(fails)))
    if watch:
        print("%d oligo(s) whose own structure is worth a second look: %s"
              % (len(watch), ", ".join(watch)))
    if not fails and not watch:
        print("nothing structural against any of these %d oligo(s) on its own at %.1f C"
              % (len(oligos), args.temp))
    pf = [(a, b, w) for a, b, m, w in pair_marks if m == "FAIL"]
    pw = [(a, b, w) for a, b, m, w in pair_marks if m == "WATCH"]
    if pf:
        print("%d pair(s) that would prime off each other: %s"
              % (len(pf), ", ".join("%s+%s%s" % (a, b, " in %s" % ", ".join(w) if w else "")
                                    for a, b, w in pf)))
    if pw:
        print("%d pair(s) worth a second look together: %s"
              % (len(pw), ", ".join("%s+%s" % (a, b) for a, b, w in pw)))
    if not reactions and len(oligos) > 1:
        print("every pair was judged, because a list of oligos says nothing about which of "
              "them ever share a tube; hand it the construction file instead and only the "
              "pairs that meet in one PCR are judged.")


if __name__ == "__main__":
    main()
