#!/usr/bin/env python3
"""Pick a sequencing primer, out of the oligos already in stock, for the places a product
differs from the template it was built from.

    python3 bin/seq_primers.py PRODUCT TEMPLATE --oligos STOCK [options]

PRODUCT and TEMPLATE are GenBank (.gb/.gbk/.seq, including ApE's dialect) or FASTA. STOCK is
the oligo list: a FASTA, or a table whose first two columns are name and sequence (tab, comma
or semicolon separated), which is the shape an order file already has.

The question this answers is the one asked after a cloning or a mutagenesis: the construct
differs from its parent at a few engineered places, and somebody has to say which primer in
the freezer reads through them. It finds the differences by aligning the two sequences, finds
every place each stock oligo would prime on the product, and reports, per difference, which
primers reach it inside a Sanger read's usable window -- then the smallest set of primers that
covers them all, and what nothing covers.

No network, no credentials, nothing written outside what you name.
"""
import argparse
import itertools
import os
import sys

from Bio import SeqIO
from Bio.Align import PairwiseAligner

from _genbank import read_genbank

COMP = str.maketrans("ACGTRYKMSWBDHVNacgtrykmswbdhvn", "TGCAYRMKSWVHDBNtgcayrmkswvhdbn")


def rc(s):
    return s.translate(COMP)[::-1]


def die(msg):
    sys.stderr.write("error: %s\n" % msg)
    raise SystemExit(1)


def read_seq(path, what, force=None):
    """Return (name, uppercase sequence, circular). Topology is the GenBank LOCUS line's unless
    `force` overrides it; a FASTA says nothing about topology and is linear unless forced."""
    if not os.path.exists(path):
        die("no such file: %s (%s)" % (path, what))
    ext = os.path.splitext(path)[1].lower()
    if ext in (".fa", ".fasta", ".fna"):
        try:
            rec = next(SeqIO.parse(path, "fasta"))
        except StopIteration:
            die("%s holds no sequence (%s)" % (path, what))
        circular = False
    else:
        try:
            rec, circular = read_genbank(path)
        except Exception as exc:
            die("could not read %s (%s): %s" % (path, what, exc))
    seq = str(rec.seq).upper()
    if not seq:
        die("%s holds an empty sequence (%s)" % (path, what))
    if force is not None:
        circular = force
    name = rec.name if rec.name and rec.name != "<unknown name>" else os.path.basename(path)
    return name, seq, circular


def read_oligos(path):
    """Return [(name, sequence)] from a FASTA or a name/sequence table. Rows whose second
    column is not DNA are skipped and counted -- an order file has header rows and blanks."""
    if not os.path.exists(path):
        die("no such oligo file: %s" % path)
    text = open(path, "r", errors="replace").read()
    out, skipped = [], 0
    if text.lstrip().startswith(">"):
        for rec in SeqIO.parse(path, "fasta"):
            out.append((rec.id, str(rec.seq).upper()))
        return out, 0
    for line in text.splitlines():
        if not line.strip() or line.lstrip().startswith("#"):
            continue
        for sep in ("\t", ",", ";"):
            if sep in line:
                parts = [p.strip() for p in line.split(sep)]
                break
        else:
            parts = line.split()
        if len(parts) < 2 or not parts[0]:
            continue
        name, seq = parts[0], parts[1].upper().replace(" ", "")
        if len(seq) < 10 or set(seq) - set("ACGTRYKMSWBDHVN"):
            skipped += 1
            continue
        out.append((name, seq))
    return out, skipped


def rotate_to(template, product, k=30):
    """Rotate a circular template so it starts where the product does. Returns (rotated, offset).
    Anchors on the first k-mer of the product that occurs exactly once in the doubled template;
    with no such anchor the template is left alone and the caller is told."""
    # wrap by k-1 so a k-mer crossing the origin is still found, WITHOUT doubling the sequence:
    # in a doubled template every k-mer occurs at least twice, so "occurs once" never fires.
    hay = template + template[:k - 1]
    for start in range(0, max(1, len(product) - k), max(1, k // 2)):
        probe = product[start:start + k]
        if len(probe) < k:
            break
        if hay.count(probe) == 1:
            off = (hay.index(probe) - start) % len(template)
            return template[off:] + template[:off], off
    return template, None


def differences(product, template, circular, merge):
    """Align and return [(start, end, product_text, template_text)] in 0-based product
    coordinates, half-open, runs closer than `merge` merged into one."""
    aligner = PairwiseAligner()
    aligner.mode = "global"
    aligner.match_score = 2
    aligner.mismatch_score = -3
    aligner.open_gap_score = -7
    aligner.extend_gap_score = -2
    # End gaps are PUNISHED like any other, deliberately. Free end gaps look right for a circle
    # whose origin is arbitrary, but when the product is longer than the template the aligner
    # then buys the whole insert for nothing by splitting it across the two ends: a 768 bp IS1
    # cloned into pUC19's EcoRI site was reported as a 1,164 bp difference starting at base 1.
    # Rotating the template onto the product start (rotate_to) is what handles the origin.
    try:
        aln = aligner.align(product, template)[0]
    except (MemoryError, OverflowError):
        die("the two sequences are too large to align here (%d x %d bp)" % (len(product), len(template)))
    prow, trow = str(aln[0]), str(aln[1])
    runs, pos, cur = [], 0, None
    for pc, tc in zip(prow, trow):
        if pc != tc:
            if cur is None:
                cur = [pos, pos, "", ""]
            cur[1] = pos + (1 if pc != "-" else 0)
            cur[2] += "" if pc == "-" else pc
            cur[3] += "" if tc == "-" else tc
        elif cur is not None:
            runs.append(cur)
            cur = None
        if pc != "-":
            pos += 1
    if cur is not None:
        runs.append(cur)
    merged = []
    for r in runs:
        if merged and r[0] - merged[-1][1] <= merge:
            prev = merged[-1]
            gap = product[prev[1]:r[0]]
            prev[1] = r[1]
            prev[2] += gap + r[2]
            prev[3] += gap + r[3]
        else:
            merged.append(list(r))
    return [(a, b, p, t) for a, b, p, t in merged]


def sites(oligo, product, circular, anchor):
    """Every place the oligo's 3' anchor matches exactly. Returns [(three_prime_pos, strand)]
    where three_prime_pos is the 0-based product index of the base the polymerase extends from
    (forward: the last base of the match; reverse: the first)."""
    probe = oligo[-anchor:] if len(oligo) >= anchor else oligo
    if len(probe) < 8:
        return []
    hay = product + (product[:len(probe) - 1] if circular else "")
    found = []
    for strand, pat in (("+", probe), ("-", rc(probe))):
        i = hay.find(pat)
        while i != -1:
            tp = (i + len(pat) - 1) if strand == "+" else i
            found.append((tp % len(product), strand))
            i = hay.find(pat, i + 1)
    return sorted(set(found))


def distance(tp, strand, target, n, circular):
    """Bases from the primer's 3' end to a target position, in the reading direction.
    Negative means the target is behind the primer and will never be read."""
    d = (target - tp) if strand == "+" else (tp - target)
    if circular:
        d %= n
        if d > n // 2:
            d -= n
    return d


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("product", help="the construct that was built (GenBank or FASTA)")
    ap.add_argument("template", help="the parent it was built from (GenBank or FASTA)")
    ap.add_argument("--oligos", required=True, help="the primers already in stock")
    ap.add_argument("--anchor", type=int, default=18,
                    help="3' bases that must match exactly for the oligo to prime (default 18)")
    ap.add_argument("--window", default="50:700",
                    help="usable part of a Sanger read, bases from the 3' end (default 50:700)")
    ap.add_argument("--merge", type=int, default=10,
                    help="differences closer than this are reported as one (default 10)")
    ap.add_argument("--circular", dest="force", action="store_const", const=True, default=None,
                    help="treat both molecules as circles, whatever the file says (ApE writes "
                         "'linear' for plenty of plasmids)")
    ap.add_argument("--linear", dest="force", action="store_const", const=False,
                    help="treat both molecules as linear, whatever the file says")
    args = ap.parse_args()

    try:
        lo, hi = (int(x) for x in args.window.split(":"))
    except ValueError:
        die("--window wants LOW:HIGH in bases, for example 50:700")
    if lo >= hi or lo < 0:
        die("--window LOW must be less than HIGH and not negative")
    if args.anchor < 8:
        die("--anchor below 8 bases would match everywhere")

    pname, product, pcirc = read_seq(args.product, "product", args.force)
    tname, template, tcirc = read_seq(args.template, "template", args.force)
    oligos, skipped = read_oligos(args.oligos)
    if not oligos:
        die("no oligos could be read from %s -- expected FASTA, or name and sequence as the "
            "first two columns" % args.oligos)

    rotated, off = rotate_to(template, product) if tcirc else (template, 0)
    print("%s %s bp %s vs %s %s bp %s; %d oligo(s) in stock%s"
          % (pname, format(len(product), ","), "circular" if pcirc else "linear",
             tname, format(len(template), ","), "circular" if tcirc else "linear",
             len(oligos), ", %d row(s) skipped" % skipped if skipped else ""))
    if tcirc and off is None:
        print("COULD NOT ROTATE - no unique anchor shared with the product, so the circular "
              "template was aligned from its own base 1; differences may be an artefact of that")

    diffs = differences(product, rotated, pcirc or tcirc, args.merge)
    if not diffs:
        print("NO DIFFERENCES - the product matches the template over its whole length; there "
              "is nothing here for a sequencing primer to confirm")
        return 0

    print("%d difference(s) from the template, in %s coordinates:" % (len(diffs), pname))
    for n, (a, b, ptxt, ttxt) in enumerate(diffs, 1):
        kind = ("%d nt changed" % len(ptxt)) if len(ptxt) == len(ttxt) else (
            "%+d bp" % (len(ptxt) - len(ttxt)))
        print("  %d. %s-%s  %s  product %s / template %s"
              % (n, format(a + 1, ","), format(b, ","), kind,
                 ptxt[:30] or "-", ttxt[:30] or "-"))

    usable, multi, absent = [], [], []
    for name, seq in oligos:
        s = sites(seq, product, pcirc, args.anchor)
        if len(s) == 1:
            usable.append((name, seq, s[0]))
        elif len(s) > 1:
            multi.append((name, len(s)))
        else:
            absent.append(name)
    print("Of %d stock oligos: %d prime once on the product, %d prime at more than one place, "
          "%d do not prime" % (len(oligos), len(usable), len(multi), len(absent)))
    for name, n in sorted(multi):
        print("  AMBIGUOUS - %s has %d sites on the product; a sequencing read from it is "
              "unreadable" % (name, n))
    if not usable:
        print("NOTHING IN STOCK PRIMES ONCE - no primer here can confirm any of these "
              "differences; a new one has to be ordered")
        return 0

    # Coverage is counted in BASES, not whole differences. An insert longer than one read's
    # usable window cannot be confirmed by any single primer however well placed -- the honest
    # answer there is a pair reading in from the two ends, and that only falls out if what a
    # primer reads is an interval rather than a yes/no.
    def read_bases(tp, strand, a, b):
        got = set()
        for pos in range(a, b):
            d = distance(tp, strand, pos, len(product), pcirc)
            if lo <= d <= hi:
                got.add(pos)
        return got

    covers = {}
    for n, (a, b, _p, _t) in enumerate(diffs, 1):
        span = b - a
        hits = []
        for name, seq, (tp, strand) in usable:
            got = read_bases(tp, strand, a, b)
            if not got:
                continue
            nearest = min(abs(distance(tp, strand, p, len(product), pcirc)) for p in (a, b - 1))
            hits.append((-len(got), nearest, name, strand, got))
        hits.sort()
        covers[n] = (a, b, hits)
        whole = [h for h in hits if len(h[4]) == span]
        reach = set().union(*[h[4] for h in hits]) if hits else set()
        if whole:
            head = "%d primer(s) read all %s bp of it" % (len(whole), format(span, ","))
        elif len(reach) == span:
            head = "no single primer reads all %s bp; together they do" % format(span, ",")
        elif reach:
            head = "only %s of its %s bp can be read from stock" % (
                format(len(reach), ","), format(span, ","))
        else:
            head = "NOTHING IN STOCK READS IT"
        print("Difference %d (%s bp), %s:" % (n, format(span, ","), head))
        for neg, nearest, name, strand, got in hits[:6]:
            print("    %-14s %s strand, %s bases from its 3' end, reads %s of %s bp"
                  % (name, "forward" if strand == "+" else "reverse", format(nearest, ","),
                     format(len(got), ","), format(span, ",")))
        if not hits:
            print("    no stock primer reads toward it inside the %d-%d base window" % (lo, hi))

    # The smallest set of reads, found EXACTLY by trying every combination smallest-first rather
    # than greedily. Greedy is wrong here often enough to matter: on the worked example it takes
    # the primer reading the most bases of a 768 bp insert first and then needs three reads,
    # where two chosen together span it.
    reach = {}
    for name, _seq, (tp, strand) in usable:
        got = {n: read_bases(tp, strand, a, b) for n, (a, b, _h) in covers.items()}
        if any(got.values()):
            reach[name] = got
    want = {n: set(range(a, b)) for n, (a, b, _h) in covers.items()}
    best_all = set()
    for got in reach.values():
        for n, g in got.items():
            best_all |= {(n, p) for p in g}
    target = {(n, p) for n, s in want.items() for p in s}
    reachable = target & best_all

    chosen, names = [], list(reach)
    if reachable:
        flat = {nm: {(n, p) for n, g in got.items() for p in g} & target
                for nm, got in reach.items()}
        found = None
        for size in range(1, min(len(names), 6) + 1):
            for combo in itertools.combinations(names, size):
                if set().union(*(flat[nm] for nm in combo)) >= reachable:
                    found = combo
                    break
            if found:
                break
        if found is None:                      # too many primers to enumerate; fall back
            found, got_so_far = [], set()
            while got_so_far < reachable:
                nxt = max(names, key=lambda nm: len(flat[nm] - got_so_far))
                if not (flat[nxt] - got_so_far):
                    break
                found.append(nxt)
                got_so_far |= flat[nxt]
        used = set()
        for nm in found:
            mine = flat[nm] - used
            used |= flat[nm]
            chosen.append((nm, {n for n, _p in mine}))
    shortfall = []
    for n, s in want.items():
        missing = len({p for p in s if (n, p) not in reachable})
        if missing:
            shortfall.append((n, missing))
    if chosen:
        print("PICK: %s" % "; ".join(
            "%s (difference%s %s)" % (name, "" if len(got_by) == 1 else "s",
                                      ", ".join(str(g) for g in sorted(got_by)))
            for name, got_by in chosen if got_by))
    if shortfall:
        print("NOT COVERED: %s -- order a primer for %s, or read from the nearest primer above "
              "and accept the quality out there"
              % (", ".join("%s bp of difference %d" % (format(c, ","), n) for n, c in shortfall),
                 "them" if len(shortfall) > 1 else "it"))
    elif chosen:
        print("Every difference is confirmed by %d read(s)." % len(chosen))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
