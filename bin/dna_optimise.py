#!/usr/bin/env python3
"""A coding sequence rewritten for its host: codon-optimised, with sites held out.

Wrapped 2026-12-18. The rewriting is done by DNA Chisel (Edinburgh Genome Foundry, MIT), whose
constraint solver is the hard part and is somebody else's well-tested work: it changes codons
while holding the translation fixed, keeps GC in range over a sliding window, and removes
unwanted patterns such as restriction sites. No upstream code is copied.

What is added here is the part a design has to be able to show:

  * the protein is CHECKED to be unchanged, by translating both sequences and comparing them,
    and a run whose protein moved REFUSES rather than returning a sequence. A codon optimiser
    that silently changes a residue is worse than none, and the constraint that prevents it is
    upstream's, so it is verified here rather than trusted.
  * the host tables are python_codon_tables', the SAME ones dna/codons scores against, so the
    CAI printed before and after is in the same units as the scorer's -- the two capabilities
    agree about what 'e_coli_316407' means.
  * every site asked for is counted before and after with Biopython's Bio.Restriction (the same
    engine dna/survey uses), so "the site is gone" is a count, not a claim.

    dna_optimise.py <cds> [--host e_coli_316407 | --reference good-genes.fasta]
                    [--avoid EcoRI ...] [--gc-min 0.3 --gc-max 0.7 --gc-window 50]
                    [--out optimised.fasta] [--list-hosts]
"""
import argparse
import os
import sys
import warnings

STOPS = {"TAA", "TAG", "TGA"}

# Said out loud on every run, because the DEFAULT is the crude answer and it does not look crude:
# use_best_codon drives CAI to 1.000, which reads like a perfect score and is simply one codon per
# amino acid -- the same thing C6's gene.oneaaonecodon does, and a strategy that can deplete the
# tRNA pools it leans on. A reader who is not told this will read 1.000 as "optimal".
METHOD_NOTE = {
    "use_best_codon":
        "every amino acid gets the host's single most frequent codon, so CAI goes to ~1.000. "
        "That number is not a measure of quality here -- it is what this method maximises by "
        "construction, and leaning on one tRNA per amino acid is a known risk. "
        "--method match_codon_usage is usually the better design",
    "match_codon_usage":
        "the rewritten sequence's codon usage is matched to the host's whole profile "
        "(Hale and Thomson 1998). It does not maximise CAI and the CAI below may barely move or "
        "even fall slightly -- that is this method working, not failing, because the target is "
        "the host's distribution rather than its best codon",
    "harmonize_rca":
        "each codon is replaced by one whose usage in the new host matches that codon's usage in "
        "its original host (Claassens 2017), to keep translation pausing where it was",
}


def read_cds(path):
    """-> [(name, sequence)] from FASTA, GenBank/ApE (its CDS features) or a bare sequence."""
    sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
    from Bio import SeqIO
    import _genbank

    if not os.path.isfile(path):
        sys.exit(f"dna_optimise: no such file: {path}")
    text = open(path, errors="replace").read()
    out = []
    if text.startswith("LOCUS"):
        rec, _circ = _genbank.read_genbank(path)
        for f in rec.features:
            if f.type != "CDS":
                continue
            q = f.qualifiers
            nm = (q.get("gene") or q.get("locus_tag") or q.get("product") or ["CDS"])[0]
            out.append((nm, str(f.extract(rec.seq)).upper()))
        if not out:
            sys.exit(f"dna_optimise: {path} is GenBank but holds no CDS feature")
    elif text.lstrip().startswith(">"):
        for r in SeqIO.parse(path, "fasta"):
            out.append((r.id, str(r.seq).upper()))
    else:
        out.append((os.path.splitext(os.path.basename(path))[0], "".join(text.split()).upper()))
    return out


def check_cds(name, s):
    """-> None if usable, else why not. A sequence read in the wrong frame is named, not scored."""
    if not s:
        return "empty"
    bad = set(s) - set("ACGT")
    if bad:
        return f"not plain DNA (letters {''.join(sorted(bad))[:8]})"
    if len(s) % 3:
        return f"{len(s)} bases, not a whole number of codons"
    body = [s[i:i + 3] for i in range(0, len(s) - 3, 3)]
    if any(c in STOPS for c in body):
        at = next(i for i, c in enumerate(body) if c in STOPS)
        return f"a stop codon at codon {at + 1}, so this is not one CDS in frame"
    return None


def translate(s):
    from Bio.Seq import Seq
    return str(Seq(s).translate(table=11))


def gc(s):
    return (s.count("G") + s.count("C")) / len(s) if s else 0.0


def weights(host, reference):
    """Relative adaptiveness, and a line saying which of the two things it is."""
    import cai2
    if reference:
        from Bio import SeqIO
        good = [str(r.seq).upper() for r in SeqIO.parse(reference, "fasta")]
        good = [g for g in good if g and len(g) % 3 == 0]
        if not good:
            sys.exit(f"dna_optimise: {reference} holds no usable coding sequence")
        return (cai2.relative_adaptiveness(good, genetic_code=11),
                f"{os.path.basename(reference)}, {len(good)} reference gene(s) "
                "(a highly expressed set, as CAI is defined)", None)
    import python_codon_tables as pct
    if host not in set(pct.available_codon_tables_names):
        sys.exit(f"dna_optimise: no codon usage table named {host}; --list-hosts prints all "
                 f"{len(pct.available_codon_tables_names)} of them")
    table = pct.get_codons_table(host)
    w = {}
    for aa, codons in table.items():
        top = max(codons.values()) or 1.0
        for c, f in codons.items():
            w[c] = f / top
    return (w, f"{host}, whole-genome codon usage (Kazusa), NOT a highly expressed reference set",
            table)


def cai(s, w):
    import cai2
    body = s[:-3] if s[-3:] in STOPS else s
    try:
        return cai2.CAI(body, weights=w, genetic_code=11)
    except Exception:
        return float("nan")


def site_counts(s, enzymes):
    from Bio import Restriction
    from Bio.Seq import Seq
    out = {}
    for n in enzymes:
        e = getattr(Restriction, n)
        out[n] = len(e.search(Seq(s), linear=True))
    return out


def main():
    ap = argparse.ArgumentParser(description="rewrite a CDS for its host: codons and sites")
    ap.add_argument("files", nargs="*", help="FASTA, GenBank/ApE, or a bare coding sequence")
    ap.add_argument("--host", default="e_coli_316407")
    ap.add_argument("--reference", help="FASTA of the host's own highly expressed genes")
    ap.add_argument("--method", default="use_best_codon",
                    choices=["use_best_codon", "match_codon_usage", "harmonize_rca"],
                    help="use_best_codon maximises CAI (one best codon per amino acid); "
                         "match_codon_usage matches the host's whole usage profile "
                         "(Hale and Thomson 1998); harmonize_rca matches each codon's usage in "
                         "its ORIGINAL host (Claassens 2017), and needs --original-host")
    ap.add_argument("--original-host", help="the organism the gene comes FROM (harmonize_rca)")
    ap.add_argument("--avoid", action="append", default=[],
                    help="a restriction enzyme whose site must not appear (repeatable)")
    ap.add_argument("--gc-min", type=float, default=None)
    ap.add_argument("--gc-max", type=float, default=None)
    ap.add_argument("--gc-window", type=int, default=50)
    ap.add_argument("--out", help="FASTA to write the rewritten sequence(s) to")
    ap.add_argument("--list-hosts", action="store_true")
    a = ap.parse_args()
    warnings.filterwarnings("ignore")

    if a.list_hosts:
        import python_codon_tables as pct
        for n in sorted(pct.available_codon_tables_names):
            print(n)
        return 0
    if not a.files:
        ap.error("give a coding sequence file")

    from Bio import Restriction
    for n in a.avoid:
        if not hasattr(Restriction, n):
            sys.exit(f"dna_optimise: unknown enzyme {n!r} (REBASE names are case-sensitive)")

    if a.method == "harmonize_rca" and not a.original_host:
        sys.exit("dna_optimise: --method harmonize_rca needs --original-host, the organism the "
                 "gene comes from; without it there is no original usage to harmonise against")

    w, source, _table = weights(a.host, a.reference)
    print(f"codon optimisation against {source}")
    print(f"method {a.method}: " + METHOD_NOTE[a.method])
    if a.avoid:
        print("holding out: " + ", ".join(f"{n} ({getattr(Restriction, n).site})" for n in a.avoid))
    if a.gc_min is not None or a.gc_max is not None:
        print(f"GC held between {a.gc_min if a.gc_min is not None else 0:.0%} and "
              f"{a.gc_max if a.gc_max is not None else 1:.0%} over a {a.gc_window} bp window")
    print()

    written, failed = [], 0
    for path in a.files:
        for name, s in read_cds(path):
            why = check_cds(name, s)
            if why:
                print(f"{name}: SKIPPED, {why}")
                failed += 1
                continue
            new, note = optimise(s, w, a)
            if new is None:
                print(f"{name}: COULD NOT, {note}")
                failed += 1
                continue

            # The enforcer: upstream's EnforceTranslation is a constraint, and a constraint is a
            # claim until something checks it. Break it on purpose once and this is what catches it.
            if translate(new) != translate(s):
                print(f"{name}: REFUSED -- the protein changed, which must never happen",
                      file=sys.stderr)
                return 1

            changed = sum(1 for i in range(0, len(s), 3) if s[i:i + 3] != new[i:i + 3])
            codons = len(s) // 3
            print(f"{name}: {len(s)} bp, {codons} codons")
            print(f"  CAI {cai(s, w):.3f} -> {cai(new, w):.3f}")
            print(f"  {changed} of {codons} codons rewritten ({changed / codons:.0%}); "
                  f"protein identical ({len(translate(s).rstrip('*'))} aa), checked")
            print(f"  GC {gc(s):.1%} -> {gc(new):.1%}")
            if a.avoid:
                before, after = site_counts(s, a.avoid), site_counts(new, a.avoid)
                for n in a.avoid:
                    verdict = ("none to start with" if before[n] == 0 else
                               f"{before[n]} -> {after[n]}" + (" REMOVED" if after[n] == 0 else
                                                               " STILL PRESENT"))
                    print(f"  {n}: {verdict}")
            if note:
                print(f"  {note}")
            written.append((name, new))

    if a.out and written:
        with open(a.out, "w") as f:
            for name, s in written:
                f.write(f">{name} codon-optimised\n")
                for i in range(0, len(s), 60):
                    f.write(s[i:i + 60] + "\n")
        print()
        print(os.path.abspath(a.out))
    if not written:
        print("nothing was rewritten", file=sys.stderr)
        return 1
    return 0


def optimise(s, w, a):
    """-> (new sequence, note) or (None, why). Constraints first, then the codon objective."""
    from dnachisel import (DnaOptimizationProblem, EnforceTranslation, AvoidPattern,
                           EnforceGCContent, CodonOptimize)
    cons = [EnforceTranslation()]
    for n in a.avoid:
        cons.append(AvoidPattern(f"{n}_site"))
    if a.gc_min is not None or a.gc_max is not None:
        cons.append(EnforceGCContent(mini=a.gc_min if a.gc_min is not None else 0.0,
                                     maxi=a.gc_max if a.gc_max is not None else 1.0,
                                     window=a.gc_window))
    # NEVER pass species=: upstream resolves a species name or TaxID by DOWNLOADING its table,
    # and a sharable's script may make no network call. Only a table already in hand is given.
    kw = dict(method=a.method, codon_usage_table=as_table(w))
    if a.method == "harmonize_rca":
        import python_codon_tables as pct
        if a.original_host not in set(pct.available_codon_tables_names):
            return None, f"no codon usage table named {a.original_host} for --original-host"
        kw["original_codon_usage_table"] = pct.get_codons_table(a.original_host)
    try:
        prob = DnaOptimizationProblem(
            sequence=s, constraints=cons,
            objectives=[CodonOptimize(**kw)], logger=None)
        prob.resolve_constraints()
        prob.optimize()
    except Exception as e:
        return None, f"{type(e).__name__}: {str(e).strip().splitlines()[0][:160]}"
    note = None
    if not prob.all_constraints_pass():
        note = ("NOT every constraint could be met -- the lines above say which site survived; "
                "a site that overlaps a residue the protein needs may have no synonymous escape")
    return str(prob.sequence).upper(), note


def as_table(w):
    """Relative adaptiveness -> the per-amino-acid table DNA Chisel's CodonOptimize wants."""
    from Bio.Seq import Seq
    table = {}
    for c, val in w.items():
        aa = str(Seq(c).translate(table=11))
        table.setdefault(aa, {})[c] = val
    for aa, codons in table.items():
        tot = sum(codons.values()) or 1.0
        table[aa] = {c: v / tot for c, v in codons.items()}
    return table


if __name__ == "__main__":
    sys.exit(main())
