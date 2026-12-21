#!/usr/bin/env python3
"""Open reading frames in a stretch of DNA, translated and drawn along it.

Wraps orfipy (MIT, Singh & Wurtele 2021) for the ORF search itself and adds what a plasmid
or a sequencing read needs on top of it: a CIRCULAR molecule searched across its origin, this
repository's ApE-tolerant GenBank reader, translation, the annotated CDS each ORF corresponds
to where the file carries any, and a six-frame picture.

No network, no credentials, no files outside the arguments given.
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

CODES = {11: "bacterial/plant plastid", 1: "standard", 4: "mycoplasma/spiroplasma",
         2: "vertebrate mitochondrial"}


def read_input(path):
    """-> (name, sequence, topology, annotated_cds). Reads FASTA, GenBank/ApE or plain text."""
    import dna_search
    found = dna_search.read_sequences(path)
    if not found:
        raise SystemExit(
            f"REFUSED: no DNA sequence could be read from {path}. It is not FASTA, not a "
            f"GenBank/ApE map this repository can repair, and not plain sequence text. "
            f"`dna/map-audit` will say which of those it actually is.")
    if len(found) > 1:
        names = ", ".join(f[0] for f in found[:5])
        print(f"note: {path} holds {len(found)} sequences ({names}...); the first is used",
              file=sys.stderr)
    name, _desc, seq, features = found[0]
    topology = topology_of(path)
    return name, seq, topology, cds_of(features)


def topology_of(path):
    """-> 'circular', 'linear', or None when the file does not say."""
    import _genbank
    try:
        records = _genbank.parse_genbank(path)
    except Exception:
        return None
    if not records:
        return None
    try:
        # topology_of answers a BOOLEAN. A file that is not GenBank at all never reaches it and
        # is reported as topology unknown above, which is a different thing from "linear".
        return "circular" if _genbank.topology_of(path, records[0]) else "linear"
    except Exception:
        return None


def cds_of(features):
    """-> [(start1, end1, strand, name)] for the CDS features the file already carries."""
    out = []
    for ftype, name, start, end, strand in features or []:
        if ftype.upper() != "CDS":
            continue
        out.append((int(start) + 1, int(end), -1 if strand == "-" else 1, name or "CDS"))
    return out


def find_orfs(seq, topology, min_codons, starts, partial, between_stops):
    """-> [orf dicts], each with 1-based inclusive start/end, strand, frame, codons, wrapped."""
    import orfipy_core
    length = len(seq)
    circular = topology == "circular"
    # A CIRCULAR molecule has no end, so a linear search truncates any ORF crossing the origin.
    # Searching the sequence written twice finds it whole; hits are then folded back and the
    # ones that are merely the second copy of a hit already seen are dropped.
    haystack = seq + seq if circular else seq
    minlen = max(1, min_codons * 3)
    # Only partial3. Upstream's `partial5` does NOT mean "runs off the 5' end": it means "this
    # stop-to-stop block contains no start codon", which it reports for blocks all through the
    # middle of the sequence. That is what --between-stops is for, and calling it partial would
    # promise the caller something else.
    raw = orfipy_core.orfs(haystack, minlen=minlen, starts=list(starts),
                           include_stop=True, partial3=partial, partial5=between_stops,
                           between_stops=between_stops)
    seen, out = set(), []
    for start0, end0, strand, meta in raw:
        if circular and start0 >= length:
            continue              # wholly inside the second copy: already reported from the first
        if end0 - start0 > length:
            continue              # an ORF cannot be longer than the molecule it sits on
        fields = dict(p.split(":", 1) if ":" in p else p.split("=", 1)
                      for p in meta.split(";") if p)
        kind = fields.get("ORF_type", "complete")
        key = (start0 % length, (end0 - 1) % length, strand)
        if key in seen:
            continue
        seen.add(key)
        out.append({
            "start": start0 + 1, "end": end0, "strand": strand,
            "wrapped": end0 > length,
            "nt": end0 - start0,
            "codons": (end0 - start0) // 3 - (1 if kind == "complete" else 0),
            "start_codon": fields.get("Start", "?"),
            "stop_codon": fields.get("Stop", "-"),
            "kind": kind,
        })
    out.sort(key=lambda o: (o["start"], o["strand"]))
    for i, o in enumerate(out, 1):
        o["n"] = i
    return out


def frame_of(orf, length):
    """-> the reading frame as a person writes it: +1..+3 or -1..-3."""
    if orf["strand"] == "+":
        return orf["start"] % 3 or 3
    return -(((length - orf["end"]) % 3) + 1)


def translate(seq, orf, code):
    """-> the protein, with a non-ATG initiator read as the methionine it actually becomes."""
    from Bio.Seq import Seq
    length = len(seq)
    s, e = orf["start"] - 1, orf["end"]
    sub = (seq + seq)[s:e] if orf["wrapped"] else seq[s:e]
    if orf["strand"] == "-":
        sub = str(Seq(sub).reverse_complement())
    sub = sub[:len(sub) // 3 * 3]
    prot = str(Seq(sub).translate(table=code))
    prot = prot.rstrip("*")
    # In bacteria GTG and TTG initiate translation and the first residue is formylmethionine;
    # the plain codon table reads them as V and L, which is right in the middle of a gene and
    # wrong at its start.
    if prot and orf["kind"] in ("complete", "3-prime-partial") and orf["start_codon"] != "ATG":
        prot = "M" + prot[1:]
    return prot


def match_annotation(orf, annotated, length):
    """-> the name of an annotated CDS in the same frame ending at the same place, or None.

    Matched on the STOP, not the start: two annotations of one gene commonly disagree about
    which of several in-frame starts is the real one, and never about where it ends.
    """
    for a_start, a_end, a_strand, name in annotated:
        if (a_strand < 0) != (orf["strand"] == "-"):
            continue
        stop_o = orf["end"] if orf["strand"] == "+" else orf["start"]
        stop_a = a_end if a_strand > 0 else a_start
        if abs(stop_o - stop_a) <= 3 or abs(abs(stop_o - stop_a) - length) <= 3:
            return name
    return None


def draw(path, name, length, topology, orfs, annotated):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrow

    rows = [3, 2, 1, -1, -2, -3]
    fig, ax = plt.subplots(figsize=(max(7.0, min(18.0, length / 320.0)), 4.2))
    for y in rows:
        ax.axhline(y, color="#dddddd", lw=0.8, zorder=0)
    ax.axhline(0, color="#444444", lw=1.6, zorder=1)

    head = max(length * 0.008, 1)
    for orf in orfs:
        y = frame_of(orf, length)
        s, e = orf["start"], orf["end"]
        pieces = [(s, min(e, length))]
        if orf["wrapped"]:
            pieces.append((1, e - length))
        for ps, pe in pieces:
            if orf["strand"] == "+":
                x, dx = ps, max(pe - ps - head, 1)
            else:
                x, dx = pe, -max(pe - ps - head, 1)
            ax.add_patch(FancyArrow(
                x, y, dx, 0, width=0.34, head_width=0.52,
                head_length=min(head, abs(dx)), length_includes_head=True,
                facecolor="#7fb3d5" if orf["strand"] == "+" else "#f0a08a",
                edgecolor="#33475b", lw=0.6, zorder=3))
        label = orf.get("name") or str(orf["n"])
        ax.text((s + min(e, length)) / 2, y, label, ha="center", va="center",
                fontsize=6.5, zorder=4)

    for a_start, a_end, a_strand, nm in annotated:
        ax.add_patch(FancyArrow(
            a_start, 0, a_end - a_start, 0, width=0.18, head_width=0.18, head_length=0,
            facecolor="#bbbbbb", edgecolor="none", zorder=2))
        ax.text((a_start + a_end) / 2, -0.42, nm, ha="center", va="top", fontsize=6,
                color="#666666", zorder=4)

    ax.set_yticks(rows + [0])
    ax.set_yticklabels([f"+{r}" if r > 0 else str(r) for r in rows] +
                       (["annotated"] if annotated else [""]))
    ax.set_xlim(-length * 0.02, length * 1.02)
    ax.set_ylim(-3.9, 3.9)
    ax.set_xlabel(f"position (bp) — {length} bp {topology or 'topology not stated'}")
    ax.set_title(f"{name}: {len(orfs)} open reading frame(s) in six frames")
    ax.spines[["top", "right", "left"]].set_visible(False)
    fig.tight_layout()
    fig.savefig(path, dpi=160)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser(
        description="Open reading frames in a stretch of DNA, translated and drawn along it.")
    ap.add_argument("sequence", help="FASTA, GenBank/ApE map, or plain sequence text")
    ap.add_argument("--min-codons", type=int, default=50,
                    help="shortest ORF reported, in codons (default 50)")
    ap.add_argument("--starts", default="ATG,GTG,TTG",
                    help="start codons, comma separated (default ATG,GTG,TTG; "
                         "use ATG for ATG only)")
    ap.add_argument("--code", type=int, default=11,
                    help="NCBI genetic code table (default 11, bacterial)")
    ap.add_argument("--partial", action="store_true",
                    help="also report an ORF with no stop codon, running off the 3' end of the "
                         "sequence: what a gene caught by the end of a sequencing read looks like")
    ap.add_argument("--between-stops", action="store_true",
                    help="report every stop-to-stop block, with no start codon required")
    ap.add_argument("--circular", dest="topology", action="store_const", const="circular",
                    help="treat the molecule as circular whatever the file says")
    ap.add_argument("--linear", dest="topology", action="store_const", const="linear",
                    help="treat the molecule as linear whatever the file says")
    ap.add_argument("--draw", metavar="PNG", help="write the six-frame picture here")
    ap.add_argument("--protein", metavar="FASTA", help="write the translations here")
    ap.add_argument("--aa", type=int, default=24,
                    help="residues of each protein shown in the table (default 24)")
    args = ap.parse_args()

    if args.code not in CODES and args.code not in range(1, 34):
        raise SystemExit(f"REFUSED: {args.code} is not an NCBI genetic code table number")
    starts = [s.strip().upper() for s in args.starts.split(",") if s.strip()]
    for s in starts:
        if len(s) != 3 or set(s) - set("ACGT"):
            raise SystemExit(f"REFUSED: {s!r} is not a three-base start codon")

    name, seq, file_topology, annotated = read_input(args.sequence)
    topology = args.topology or file_topology
    length = len(seq)

    orfs = find_orfs(seq, topology, args.min_codons, starts, args.partial, args.between_stops)
    for orf in orfs:
        orf["protein"] = translate(seq, orf, args.code)
        orf["name"] = match_annotation(orf, annotated, length)

    said = topology or "topology not stated in the file, searched as LINEAR"
    print(f"{name}: {length} bp {said}")
    print(f"searched both strands, at least {args.min_codons} codons, "
          f"start codon(s) {'/'.join(starts)}, genetic code {args.code} "
          f"({CODES.get(args.code, 'NCBI table')})"
          + (", stop-to-stop blocks" if args.between_stops else "")
          + (", partial ORFs included" if args.partial else ""))
    if topology != "circular":
        print("  NOTE: searched as linear, so an ORF crossing the origin of a plasmid would be "
              "cut in two. Pass --circular if this is a plasmid.")
    print()
    if not orfs:
        print(f"no ORF of {args.min_codons} codons or more. The sequence may be shorter than "
              f"that, non-coding, or the wrong strand of something; --min-codons lowers the bar "
              f"and --between-stops drops the start-codon requirement.")
        return 0

    print(f"  {'#':>3}  {'frame':>5}  {'start..end':>13}  {'codons':>6}  start  {'protein':<{args.aa}}  annotated as")
    for orf in orfs:
        span = f"{orf['start']}..{orf['end'] - length if orf['wrapped'] else orf['end']}"
        prot = orf["protein"][:args.aa]
        if len(orf["protein"]) > args.aa:
            prot = prot[:args.aa - 3] + "..."
        notes = [orf["name"]] if orf["name"] else (["-"] if annotated else [])
        if orf["wrapped"]:
            notes.append("crosses the origin")
        if orf["kind"] != "complete":
            notes.append(f"[{orf['kind']}]")
        tail = "  ".join(notes)
        print(f"  {orf['n']:>3}  {frame_of(orf, length):>+5}  {span:>13}  {orf['codons']:>6}  "
              f"{orf['start_codon']:<5}  {prot:<{args.aa}}  {tail}")
    print()
    print(f"{len(orfs)} ORF(s) of at least {args.min_codons} codons")

    if annotated:
        hit = {o["name"] for o in orfs if o["name"]}
        missed = [nm for _s, _e, _st, nm in annotated if nm not in hit]
        print(f"the file annotates {len(annotated)} CDS; {len(hit)} of them recovered"
              + (f", NOT recovered: {', '.join(sorted(set(missed)))}" if missed else ""))
        unnamed = [o["n"] for o in orfs if not o["name"]]
        if unnamed:
            print(f"ORFs matching no annotated CDS (the ones worth looking at): "
                  f"{', '.join(str(n) for n in unnamed)}")

    if args.protein:
        with open(args.protein, "w") as fh:
            for orf in orfs:
                label = orf["name"] or f"ORF{orf['n']}"
                fh.write(f">{name}_ORF{orf['n']} {label} {orf['start']}..{orf['end']} "
                         f"strand={orf['strand']} frame={frame_of(orf, length):+d} "
                         f"codons={orf['codons']} start={orf['start_codon']}\n")
                for i in range(0, len(orf["protein"]), 60):
                    fh.write(orf["protein"][i:i + 60] + "\n")
        print(f"wrote {args.protein}")

    if args.draw:
        draw(args.draw, name, length, topology, orfs, annotated)
        print(f"wrote {args.draw}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
