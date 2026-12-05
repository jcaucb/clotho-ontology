#!/usr/bin/env python3
"""Draw a protein structure from a PDB file: its backbone and its residue contact map, one PNG.

DIY on Biopython's PDB parser (BSD-3-Clause) and matplotlib (Matplotlib licence, PSF-based),
pinned by the execution block in sharables/pdb/draw.json; the upstream code is installed by the
runner, never copied here. The secondary-structure fallback follows the P-SEA criteria of
Labesse et al. (1997) on C-alpha geometry alone, written from the paper's published numbers.

    pdb_draw.py <file.pdb> --out <file.png> [--chains A,B] [--cutoff 4.5] [--title TEXT]

Left: the C-alpha trace laid flat on its two longest principal axes, helices red, strands
gold, coil grey, each chain's N-terminus labelled. Right: the residue contact map (two
residues touch when any of their heavy atoms are within --cutoff angstroms), chains separated
by lines, so an inter-chain block is the interface. The summary names each chain's residues and
helices and strands (and whether they came from the file's HELIX/SHEET records or were
computed), and every interface residue of each pair of chains.
"""
import argparse
import math
import os
import shutil
import sys
import tempfile

THREE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLN": "Q", "GLU": "E",
         "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
         "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V", "MSE": "M"}
SSE_COLOUR = {"H": "#D55E00", "E": "#E69F00", "C": "#9a9a9a"}

# P-SEA (Labesse et al. 1997, CABIOS 13:291): C-alpha distances i..i+2, i+3, i+4 (angstroms),
# the C-alpha bond angle at i and the C-alpha dihedral i-1..i+2 (degrees), each centre +/- range.
PSEA = {"H": {"d2": (5.5, 0.5), "d3": (5.3, 0.5), "d4": (6.4, 0.6), "a": (89, 12), "t": (50, 20)},
        "E": {"d2": (6.7, 0.6), "d3": (9.9, 0.9), "d4": (12.4, 1.1), "a": (124, 14), "t": (-170, 45)}}


def file_sse(path):
    """{(chain, resseq): 'H' | 'E'} from the file's HELIX and SHEET records, by fixed columns."""
    out = {}
    with open(path, errors="replace") as f:
        for line in f:
            rec = line[:6].strip()
            try:
                if rec == "HELIX":
                    ch, a, b, kind = line[19], int(line[21:25]), int(line[33:37]), "H"
                elif rec == "SHEET":
                    ch, a, b, kind = line[21], int(line[22:26]), int(line[33:37]), "E"
                else:
                    continue
            except ValueError:
                continue
            for r in range(a, b + 1):
                out[(ch, r)] = kind
    return out


def _sub(p, q):
    return (p[0] - q[0], p[1] - q[1], p[2] - q[2])


def _dot(p, q):
    return p[0] * q[0] + p[1] * q[1] + p[2] * q[2]


def _cross(p, q):
    return (p[1] * q[2] - p[2] * q[1], p[2] * q[0] - p[0] * q[2], p[0] * q[1] - p[1] * q[0])


def _dist(p, q):
    return math.sqrt(_dot(_sub(p, q), _sub(p, q)))


def _angle(p, q, r):
    u, v = _sub(p, q), _sub(r, q)
    c = _dot(u, v) / (math.sqrt(_dot(u, u) * _dot(v, v)) or 1)
    return math.degrees(math.acos(max(-1.0, min(1.0, c))))


def _dihedral(p, q, r, s):
    b0, b1, b2 = _sub(q, p), _sub(r, q), _sub(s, r)
    n1, n2 = _cross(b0, b1), _cross(b1, b2)
    m = _cross(n1, b1)
    nb1 = math.sqrt(_dot(b1, b1)) or 1
    x, y = _dot(n1, n2), _dot(m, n2) / nb1
    return math.degrees(math.atan2(y, x))


def computed_sse(cas):
    """P-SEA on one chain's consecutive C-alpha coordinates: a list of 'H', 'E' or 'C'."""
    n = len(cas)
    raw = ["C"] * n

    def within(v, centre_range, angular=False):
        c, r = centre_range
        d = v - c
        if angular:
            d = (d + 180) % 360 - 180
        return abs(d) <= r

    for i in range(1, n - 4):
        d2, d3, d4 = _dist(cas[i], cas[i + 2]), _dist(cas[i], cas[i + 3]), _dist(cas[i], cas[i + 4])
        a = _angle(cas[i - 1], cas[i], cas[i + 1])
        t = _dihedral(cas[i - 1], cas[i], cas[i + 1], cas[i + 2])
        for kind in ("H", "E"):
            c = PSEA[kind]
            dist_ok = within(d2, c["d2"]) and within(d3, c["d3"]) and within(d4, c["d4"])
            geom_ok = within(a, c["a"]) and within(t, c["t"], angular=True)
            if dist_ok or geom_ok:
                raw[i] = kind
                break
    # a helix covers i..i+3 of each helical position; then drop elements too short to be one
    sse = list(raw)
    for i, k in enumerate(raw):
        if k == "H":
            for j in range(i, min(n, i + 4)):
                sse[j] = "H"
    out, i = ["C"] * n, 0
    while i < n:
        j = i
        while j < n and sse[j] == sse[i]:
            j += 1
        if (sse[i] == "H" and j - i >= 5) or (sse[i] == "E" and j - i >= 3):
            out[i:j] = [sse[i]] * (j - i)
        i = j
    return out


def spans(labels, numbers, kind):
    """'27-41, 49-67' for the runs of one kind."""
    out, i = [], 0
    while i < len(labels):
        if labels[i] == kind:
            j = i
            while j + 1 < len(labels) and labels[j + 1] == kind and numbers[j + 1] == numbers[j] + 1:
                j += 1
            out.append(f"{numbers[i]}-{numbers[j]}")
            i = j + 1
        else:
            i += 1
    return ", ".join(out) or "none"


def main():
    ap = argparse.ArgumentParser(description="Draw a protein structure's backbone and contact map.")
    ap.add_argument("pdb", help="a PDB-format file (.pdb, .ent)")
    ap.add_argument("--out", required=True, help="the PNG to write (overwritten)")
    ap.add_argument("--chains", help="comma-separated chain ids to draw (default: every protein chain)")
    ap.add_argument("--cutoff", type=float, default=4.5,
                    help="heavy-atom distance in angstroms for two residues to touch (default 4.5)")
    ap.add_argument("--title", help="a title (default: the file name and its TITLE record)")
    args = ap.parse_args()

    from Bio.PDB import PDBParser, NeighborSearch
    from Bio.PDB.PDBExceptions import PDBConstructionWarning
    import warnings
    warnings.simplefilter("ignore", PDBConstructionWarning)
    try:
        structure = PDBParser(QUIET=True).get_structure("s", args.pdb)
    except (OSError, ValueError, UnicodeDecodeError) as e:
        print(f"COULD NOT READ {args.pdb}: {e}", file=sys.stderr)
        return 1
    models = list(structure)
    if not models:
        print(f"COULD NOT READ {args.pdb}: no ATOM records (is it a PDB-format file?)", file=sys.stderr)
        return 1
    model = models[0]

    protein = {}
    for chain in model:
        res = [r for r in chain if r.id[0] == " " and "CA" in r and r.get_resname() in THREE]
        if res:
            protein[chain.id] = res
    if not protein:
        print(f"no protein chains in {args.pdb}: no residue has a C-alpha", file=sys.stderr)
        return 1
    if args.chains:
        want = [c.strip() for c in args.chains.split(",") if c.strip()]
        missing = [c for c in want if c not in protein]
        if missing:
            print(f"REFUSED: chain(s) {', '.join(missing)} not in {os.path.basename(args.pdb)}; "
                  f"its protein chains are {', '.join(protein)}", file=sys.stderr)
            return 1
        protein = {c: protein[c] for c in want}

    recorded = file_sse(args.pdb)
    chains = []
    for cid, res in protein.items():
        nums = [r.id[1] for r in res]
        has_records = any((cid, n) in recorded for n in nums)
        if has_records:
            labels, source = [recorded.get((cid, n), "C") for n in nums], "from the file's HELIX/SHEET records"
        else:
            labels, source = computed_sse([tuple(r["CA"].coord) for r in res]), "computed (P-SEA, C-alpha geometry)"
        chains.append({"id": cid, "res": res, "nums": nums, "sse": labels, "source": source})

    # contacts: any heavy atoms of two residues within the cutoff
    index = {}
    atoms = []
    for ci, ch in enumerate(chains):
        for ri, r in enumerate(ch["res"]):
            index[(ch["id"], r.id)] = len(index)
            atoms.extend(a for a in r if a.element != "H")
    order = [(ch["id"], r) for ch in chains for r in ch["res"]]
    pairs = set()
    for a, b in NeighborSearch(atoms).search_all(args.cutoff, level="A"):
        ra, rb = a.get_parent(), b.get_parent()
        ka = (ra.get_parent().id, ra.id)
        kb = (rb.get_parent().id, rb.id)
        if ka in index and kb in index and ka != kb:
            i, j = sorted((index[ka], index[kb]))
            pairs.add((i, j))

    title = args.title
    if not title:
        t = []
        with open(args.pdb, errors="replace") as f:
            for line in f:
                if line.startswith("TITLE"):
                    t.append(line[10:80].strip())
        title = os.path.basename(args.pdb) + (": " + " ".join(t).lower() if t else "")

    cfg = tempfile.mkdtemp(prefix="pdb-draw-")
    os.environ["MPLCONFIGDIR"] = cfg
    os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        import numpy as np

        xyz = np.array([r["CA"].coord for _, r in order], dtype=float)
        centred = xyz - xyz.mean(axis=0)
        _, _, vt = np.linalg.svd(centred, full_matrices=False)
        flat = centred @ vt[:2].T
        n = len(order)
        fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13, 6.2), gridspec_kw={"width_ratios": [1, 1]})
        k = 0
        bounds = []
        for ch in chains:
            m = len(ch["res"])
            seg = flat[k:k + m]
            for i in range(m - 1):
                if ch["nums"][i + 1] - ch["nums"][i] > 1:
                    ax1.plot(seg[i:i + 2, 0], seg[i:i + 2, 1], color="#cccccc", lw=0.8, ls=":")
                    continue
                s = ch["sse"][i] if ch["sse"][i] == ch["sse"][i + 1] else "C"
                ax1.plot(seg[i:i + 2, 0], seg[i:i + 2, 1], color=SSE_COLOUR[s],
                         lw=3.2 if s != "C" else 1.4, solid_capstyle="round")
            ax1.annotate(f"{ch['id']} N", seg[0], fontsize=10, fontweight="bold",
                         xytext=(4, 4), textcoords="offset points")
            ax1.annotate(f"{ch['id']} C", seg[-1], fontsize=8, color="#555555",
                         xytext=(4, -10), textcoords="offset points")
            bounds.append((k, k + m, ch["id"]))
            k += m
        ax1.set_aspect("equal")
        ax1.set_xlabel("first principal axis (Å)")
        ax1.set_ylabel("second principal axis (Å)")
        ax1.set_title("C-alpha trace: helix red, strand gold, coil grey", fontsize=10)

        grid = np.zeros((n, n))
        for i, j in pairs:
            grid[i, j] = grid[j, i] = 1
        ax2.imshow(grid, cmap="Greys", interpolation="nearest", origin="upper")
        for start, end, cid in bounds[1:]:
            ax2.axhline(start - 0.5, color="#0072B2", lw=0.8)
            ax2.axvline(start - 0.5, color="#0072B2", lw=0.8)
        ticks = [(s + e) / 2 for s, e, _ in bounds]
        ax2.set_xticks(ticks, [c for _, _, c in bounds])
        ax2.set_yticks(ticks, [c for _, _, c in bounds])
        strip = [SSE_COLOUR[s] for ch in chains for s in ch["sse"]]
        for i, colour in enumerate(strip):
            if colour != SSE_COLOUR["C"]:
                ax2.add_patch(plt.Rectangle((i - 0.5, -0.03 * n - 0.5), 1, 0.025 * n,
                                            color=colour, clip_on=False, lw=0))
        ax2.set_title(f"residue contacts (heavy atoms within {args.cutoff:g} Å)", fontsize=10, pad=14)
        fig.suptitle(title[:110], fontsize=11)
        fig.tight_layout()
        fig.savefig(args.out, dpi=130)
    except (OSError, ValueError) as e:
        print(f"COULD NOT WRITE {args.out}: {e}", file=sys.stderr)
        return 1
    finally:
        shutil.rmtree(cfg, ignore_errors=True)

    print(args.out)
    print(f"{os.path.basename(args.pdb)}: {len(chains)} protein chain(s), {n} residues, "
          f"{len(pairs)} residue contact(s) at {args.cutoff:g} Å")
    for ch in chains:
        seq = "".join(THREE[r.get_resname()] for r in ch["res"])
        gaps = sum(1 for a, b in zip(ch["nums"], ch["nums"][1:]) if b - a > 1)
        print(f"  chain {ch['id']}: residues {ch['nums'][0]}-{ch['nums'][-1]} ({len(seq)} modelled"
              + (f", {gaps} gap(s)" if gaps else "") + f"); secondary structure {ch['source']}")
        print(f"    helices {spans(ch['sse'], ch['nums'], 'H')}; strands {spans(ch['sse'], ch['nums'], 'E')}")
    for x in range(len(chains)):
        for y in range(x + 1, len(chains)):
            a, b = chains[x], chains[y]
            ia = {index[(a["id"], r.id)]: r for r in a["res"]}
            ib = {index[(b["id"], r.id)]: r for r in b["res"]}
            ta, tb, cnt = set(), set(), 0
            for i, j in pairs:
                if i in ia and j in ib:
                    ta.add(i); tb.add(j); cnt += 1
                elif j in ia and i in ib:
                    ta.add(j); tb.add(i); cnt += 1
            if not cnt:
                print(f"  interface {a['id']}/{b['id']}: none at {args.cutoff:g} Å")
                continue

            def names(ids, table):
                return " ".join(f"{THREE[table[i].get_resname()]}{table[i].id[1]}" for i in sorted(ids))
            print(f"  interface {a['id']}/{b['id']}: {cnt} contact(s); {len(ta)} residue(s) of {a['id']}, "
                  f"{len(tb)} of {b['id']}")
            print(f"    {a['id']}: {names(ta, ia)}")
            print(f"    {b['id']}: {names(tb, ib)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
