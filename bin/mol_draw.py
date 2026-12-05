#!/usr/bin/env python3
"""Draw molecules from SMILES as their 2D structures, a grid of named panels written as a PNG.

A wrapper of RDKit (BSD-3-Clause), pinned by the execution block in sharables/mol/draw.json;
the upstream code is installed by the runner, never copied here.

    mol_draw.py <file.smi|.csv|.tsv | SMILES>... --out <file.png> [--per-row N] [--size PX]
                [--highlight SMARTS]

Each argument is a file when one exists at that path, else a SMILES string. A .smi file holds
one molecule per line, "SMILES name" ("#" starts a comment); a .csv or .tsv has a column named
SMILES and optionally one named Name. For each molecule the summary gives its formula, its
monoisotopic mass and the [M-H]- and [M+H]+ m/z an LC-MS run would show it at. One SMILES that
does not parse refuses the whole run and names it: nothing is drawn from a partial list.
"""
import argparse
import csv
import os
import sys

PROTON = 1.007276


def entries_from_file(path):
    """[(name, smiles, where)] from a .smi, .csv or .tsv file."""
    with open(path, newline="", encoding="utf-8-sig") as f:
        text = f.read()
    lines = text.splitlines()
    out = []
    if path.lower().endswith((".csv", ".tsv")):
        delim = "\t" if path.lower().endswith(".tsv") else ","
        rows = list(csv.reader(lines, delimiter=delim))
        if not rows:
            return out
        head = [c.strip().lower() for c in rows[0]]
        if "smiles" not in head:
            raise ValueError(f"{path}: no column named SMILES (columns: {', '.join(rows[0])})")
        si = head.index("smiles")
        ni = head.index("name") if "name" in head else None
        for n, row in enumerate(rows[1:], start=2):
            if len(row) <= si or not row[si].strip():
                continue
            name = row[ni].strip() if ni is not None and len(row) > ni else ""
            out.append((name, row[si].strip(), f"{os.path.basename(path)} line {n}"))
        return out
    for n, line in enumerate(lines, start=1):
        line = line.split("#", 1)[0].strip()
        if not line:
            continue
        parts = line.split(None, 1)
        out.append((parts[1].strip() if len(parts) > 1 else "", parts[0],
                    f"{os.path.basename(path)} line {n}"))
    return out


def main():
    ap = argparse.ArgumentParser(description="Draw molecules from SMILES as a PNG grid.")
    ap.add_argument("sources", nargs="+", help="a .smi/.csv/.tsv file, or a SMILES string")
    ap.add_argument("--out", required=True, help="the PNG to write (overwritten)")
    ap.add_argument("--per-row", type=int, default=4, help="panels per row (default 4)")
    ap.add_argument("--size", type=int, default=300, help="panel size in pixels (default 300)")
    ap.add_argument("--highlight", help="a SMARTS pattern to highlight in every molecule")
    args = ap.parse_args()

    entries = []
    for src in args.sources:
        if os.path.isfile(src):
            try:
                entries.extend(entries_from_file(src))
            except (OSError, UnicodeDecodeError, ValueError) as e:
                print(f"COULD NOT READ {src}: {e}", file=sys.stderr)
                return 1
        else:
            entries.append(("", src, "argument"))
    if not entries:
        print("no molecules: the input held no SMILES", file=sys.stderr)
        return 1

    from rdkit import Chem, RDLogger
    from rdkit.Chem import Draw, rdMolDescriptors
    RDLogger.DisableLog("rdApp.*")

    mols, bad = [], []
    for name, smi, where in entries:
        mol = Chem.MolFromSmiles(smi)
        if mol is None:
            bad.append(f"  {where}: '{smi}'" + (f" ({name})" if name else ""))
        else:
            mols.append((name, smi, mol))
    if bad:
        print(f"REFUSED: {len(bad)} SMILES did not parse; nothing drawn:", file=sys.stderr)
        print("\n".join(bad), file=sys.stderr)
        return 1

    pattern = None
    if args.highlight:
        pattern = Chem.MolFromSmarts(args.highlight)
        if pattern is None:
            print(f"REFUSED: --highlight '{args.highlight}' is not a SMARTS pattern", file=sys.stderr)
            return 1

    legends, highlights, lines = [], [], []
    for i, (name, smi, mol) in enumerate(mols, start=1):
        label = name or f"molecule {i}"
        formula = rdMolDescriptors.CalcMolFormula(mol)
        mass = rdMolDescriptors.CalcExactMolWt(mol)
        atoms, bonds = set(), set()
        if pattern is not None:
            for m in mol.GetSubstructMatches(pattern):
                atoms.update(m)
                for b in pattern.GetBonds():
                    bonds.add(mol.GetBondBetweenAtoms(m[b.GetBeginAtomIdx()],
                                                     m[b.GetEndAtomIdx()]).GetIdx())
        highlights.append((sorted(atoms), sorted(bonds)))
        legends.append(f"{label}\n{formula}  {mass:.4f}")
        line = (f"{label}: {formula}, monoisotopic {mass:.4f}; [M-H]- {mass - PROTON:.4f}, "
                f"[M+H]+ {mass + PROTON:.4f}; {mol.GetNumHeavyAtoms()} heavy atoms; "
                f"canonical {Chem.MolToSmiles(mol)}")
        if pattern is not None:
            line += f"; highlight: {len(mol.GetSubstructMatches(pattern))} match(es)"
        lines.append(line)

    per_row = max(1, min(args.per_row, len(mols)))
    opts = Draw.MolDrawOptions()
    opts.legendFontSize = max(12, args.size // 18)
    img = Draw.MolsToGridImage([m for _, _, m in mols], molsPerRow=per_row,
                               subImgSize=(args.size, args.size),
                               legends=legends,
                               highlightAtomLists=[a for a, _ in highlights] if pattern is not None else None,
                               highlightBondLists=[b for _, b in highlights] if pattern is not None else None,
                               drawOptions=opts)
    try:
        img.save(args.out)
    except (OSError, ValueError) as e:
        print(f"COULD NOT WRITE {args.out}: {e}", file=sys.stderr)
        return 1

    print(args.out)
    rows = -(-len(mols) // per_row)
    print(f"{len(mols)} molecule(s) drawn, {rows} row(s) of up to {per_row}"
          + (f"; highlighting {args.highlight}" if pattern is not None else ""))
    for line in lines:
        print("  " + line)
    return 0


if __name__ == "__main__":
    sys.exit(main())
