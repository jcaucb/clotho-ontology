#!/usr/bin/env python3
"""Draw a construction file as the flow of its assembly: inputs, operations, products, as a PNG.

A construction file is a plain table — one line per step, the operation first and the product it
makes last — plus the oligos and plasmids it is built from. It is read all day and drawn by hand
onto whiteboards; this draws it, so a scheme can go into a labsheet, a slide or a paper figure.

DIY on matplotlib (Matplotlib licence, PSF-based), pinned by the execution block in
sharables/cf/draw.json; no upstream code is copied here. The layered layout (every node one
column past the last thing it needs, then barycentre sweeps to pull the arrows straight) is the
standard Sugiyama-style drawing a graph library would also give; it is ninety lines for a graph
this small, which is why no graph package is pinned.

    cf_draw.py <construction-file.txt> --out <file.png> [--title TEXT] [--no-params]

The grammar is positional: the LAST field of a step is the product it makes, the first is always
a material, and which of the middle fields are materials rather than settings depends on the
operation (PCR takes two oligos and a template; Transform takes one DNA and then a host, a drug
and a temperature). An operation this does not know keeps its first field as a material and
takes a middle field as a material only when something else in the file makes or declares it.
"""
import argparse
import os
import re
import shutil
import sys
import tempfile

# Which positions of a step are MATERIALS, counted from the first field after the operation and
# not counting the last field, which is always the product. "all" means every middle field.
# Verified against the construction files of the mounted wetlab repositories and the public
# cloning tutorials (docs/construction/*.md).
OPS = {
    "pcr": [0, 1, 2],          # forward oligo, reverse oligo, template
    "digest": [0],             # substrate; then enzymes, then which fragment
    "re": [0],                 # the older name for Digest
    "ligate": "all",
    "goldengate": "all",       # fragments, then the type IIS enzyme
    "gibson": "all",
    "assemble": "all",
    "transform": [0],          # the DNA; then host, drug, temperature
}
# Fields that are settings wherever they turn up, so an "all" operation does not take the
# enzyme it is named for as if it were a fragment.
ENZYMES = {"bsai", "bsmbi", "esp3i", "bbsi", "bpii", "sapi", "aari", "btgzi", "bsmi", "bfuai"}
# A type IIS enzyme this list has not heard of still has the shape of one (BseRI, which this
# lab's Tlib3 assemblies run on, was not in the list above and was drawn as a fragment until
# a sweep of the mounted worlds showed it). A field is only demoted to a setting by its shape
# when nothing else in the file makes or declares it, so a part really called AscI is safe.
ENZYME_SHAPED = re.compile(r"^[A-Za-z]{2,4}\d*[IV]+(?:-\w+)?$")

RESOURCES = {"oligo": "oligo", "plasmid": "plasmid", "dsdna": "dsDNA", "ssdna": "ssDNA"}


def fields(line):
    """The line's cells: tabs when it has them, runs of spaces when it does not."""
    if line.lstrip().startswith("#"):
        return []                      # a comment line; the lab's files carry whole paragraphs
    body = line.split("//")[0].rstrip()
    cells = body.split("\t") if "\t" in body else re.split(r" {2,}|\t", body.strip())
    if len(cells) == 1:
        cells = body.split()
    return [c.strip() for c in cells if c.strip()]


def parse(path):
    """(steps, declared) — each step (n, op, materials, params, product); declared name -> kind."""
    steps, declared, n = [], {}, 0
    with open(path, encoding="utf-8-sig", errors="replace") as f:
        text = f.read()
    lines = text.splitlines()
    # The older parenthetical form — "PCR a/b on T (3583bp, P6)" — names its product in
    # brackets at the end rather than in the last column, and settings and materials sit in the
    # same bracket. Reading it positionally would draw something confidently wrong, so it is
    # refused by name instead.
    old = [l for l in lines if re.search(r"\([^)]*\)\s*$", l) or re.search(r"\s+on\s+\S", l)]
    if old and len(old) * 2 >= len([l for l in lines if l.strip()]):
        sys.exit(f"cf_draw: {path} is in the older parenthetical form (its product is in "
                 f"brackets at the end: {old[0].strip()[:60]!r}). Rewrite it in the "
                 f"tab-separated form — one step per line, the operation first and the product "
                 f"it makes in the last column — and draw that.")
    for line in lines:
        cells = fields(line)
        if not cells:
            continue
        op = cells[0].lower()
        if op in RESOURCES:
            if len(cells) >= 2:
                seq = cells[2] if len(cells) > 2 else ""
                declared[cells[1]] = (RESOURCES[op], re.sub(r"\s", "", seq))
            continue
        if len(cells) < 3:
            continue                      # a title, a note, a stray word: not a step
        n += 1
        product, middles = cells[-1], cells[1:-1]
        spec = OPS.get(op)
        if spec == "all":
            mats = [m for m in middles if m.lower() not in ENZYMES]
        elif spec is not None:
            mats = [middles[i] for i in spec if i < len(middles)]
        else:
            mats = middles[:1]            # unknown operation: decided again below
        params = [m for m in middles if m not in mats]
        steps.append([n, cells[0], mats, params, product])
    # A page of prose has lines of three words or more too, and every one of them would parse
    # as a step whose product is the last word of the sentence. A construction file is mostly
    # known operations; anything else is refused by name rather than drawn as if it were one.
    # Found by running this over every *construction*.txt in the mounted worlds: five files of
    # exam prose and lab notes drew without complaint before this.
    known = [s for s in steps if s[1].lower() in OPS]
    if steps and len(known) * 2 < len(steps):
        first = ", ".join(dict.fromkeys(s[1] for s in steps))[:70]
        sys.exit(f"cf_draw: {path} does not read as a construction file: {len(known)} of "
                 f"{len(steps)} lines start with an operation this knows "
                 f"({', '.join(sorted(OPS))}). The lines start with: {first}")
    made = {s[4] for s in steps}
    for s in steps:                       # the decisions that need the file's own names, now
        spec = OPS.get(s[1].lower())      # that they are all known
        if spec is None:                  # an unknown operation: promote what the file makes
            extra = [m for m in s[3] if m in made or m in declared]
            s[2] = s[2] + extra
            s[3] = [p for p in s[3] if p not in extra]
        elif spec == "all":               # demote an enzyme nothing makes or declares
            drop = [m for m in s[2]
                    if m not in made and m not in declared and ENZYME_SHAPED.match(m)]
            s[2] = [m for m in s[2] if m not in drop]
            s[3] = s[3] + drop
    return steps, declared


def layers(steps, inputs):
    """Every node one column past the last thing it needs. Materials even, operations odd."""
    made_by = {s[4]: s[0] for s in steps}
    col, pending, guard = {m: 0 for m in inputs}, list(steps), len(steps) + 2
    while pending and guard:
        guard -= 1
        for s in list(pending):
            if all(m in col for m in s[2]):
                c = max([col[m] for m in s[2]], default=0) + 1
                col[("op", s[0])] = c
                col[s[4]] = c + 1
                pending.remove(s)
    if pending:
        names = ", ".join(s[4] for s in pending)
        sys.exit(f"cf_draw: these steps never become reachable, so the file has a loop or an "
                 f"input nothing makes in order: {names}")
    return col, made_by


def order(nodes, col, edges):
    """Barycentre sweeps: a node sits level with the mean of what it is joined to.

    Positions stay fractional and are only pushed apart to a row's width, rather than being
    re-numbered 0, 1, 2 in each column; re-numbering is what makes an operation with six inputs
    sit at the top of the page with six long arrows reaching down to it.
    """
    cols = {}
    for k in nodes:
        cols.setdefault(col[k], []).append(k)
    pos = {k: float(i) for c in cols.values() for i, k in enumerate(c)}
    up, down = {}, {}
    for a, b in edges:
        up.setdefault(b, []).append(a)
        down.setdefault(a, []).append(b)

    def separate(layer):
        """Keep the order, open the gaps to 1.0, and keep the middle where it was."""
        ks = sorted(layer, key=lambda k: pos[k])
        before = sum(pos[k] for k in ks) / len(ks)
        for i in range(1, len(ks)):
            pos[ks[i]] = max(pos[ks[i]], pos[ks[i - 1]] + 1.0)
        shift = before - sum(pos[k] for k in ks) / len(ks)
        for k in ks:
            pos[k] += shift

    for sweep in range(8):
        side = up if sweep % 2 == 0 else down
        for c in sorted(cols, reverse=bool(sweep % 2)):
            for k in cols[c]:
                near = [pos[x] for x in side.get(k, []) if x in pos]
                if near:
                    pos[k] = sum(near) / len(near)
            separate(cols[c])
    low = min(pos.values())
    for k in pos:
        pos[k] -= low
    return pos, cols


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("file", help="the construction file")
    ap.add_argument("--out", required=True, metavar="PNG", help="the PNG to write (overwritten)")
    ap.add_argument("--title")
    ap.add_argument("--no-params", action="store_true",
                    help="leave the enzymes, hosts and temperatures off the operation boxes")
    a = ap.parse_args()

    steps, declared = parse(a.file)
    if not steps:
        sys.exit(f"cf_draw: {a.file} holds no step: no line with an operation, its inputs and "
                 f"the product it makes")

    made_by, used, twice = {}, set(), []
    for s in steps:
        if s[4] in made_by:
            twice.append(s[4])
        made_by[s[4]] = s[0]
        used.update(s[2])
    inputs = sorted({m for s in steps for m in s[2]} - set(made_by))
    finals = [s[4] for s in steps if s[4] not in used]
    spare = [s[4] for s in steps if s[4] not in used and s[4] not in finals]

    col, _ = layers(steps, inputs)
    edges = [(m, ("op", s[0])) for s in steps for m in s[2]] + \
            [(("op", s[0]), s[4]) for s in steps]
    pos, cols = order(list(col), col, edges)

    cfg = tempfile.mkdtemp(prefix="cf-draw-")
    os.environ["MPLCONFIGDIR"] = cfg
    os.environ["MPL_IGNORE_SYSTEM_FONTS"] = "1"
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

        ncol = max(cols) + 1
        nrow = max(pos.values()) + 1
        fig, ax = plt.subplots(dpi=150, figsize=(1.0 + ncol * 1.55, 1.0 + nrow * 0.95))
        ax.set_axis_off()

        def xy(k):
            return col[k] * 1.55, -pos[k] * 0.95

        def box(k, label, sub, face, edge, bold=False):
            x, y = xy(k)
            ax.add_patch(FancyBboxPatch((x - 0.58, y - 0.21), 1.16, 0.42,
                                        boxstyle="round,pad=0.02,rounding_size=0.08",
                                        linewidth=1.6 if bold else 1.0,
                                        facecolor=face, edgecolor=edge, zorder=2))
            ax.text(x, y + (0.05 if sub else 0), label, ha="center", va="center", zorder=3,
                    fontsize=7.5, fontweight="bold" if bold else "normal")
            if sub:
                ax.text(x, y - 0.1, sub, ha="center", va="center", zorder=3, fontsize=5.6,
                        color="#444444")

        for a_, b_ in edges:
            (x1, y1), (x2, y2) = xy(a_), xy(b_)
            # An arrow between two rows is bowed, so a long one does not run through the boxes
            # on the rows it passes and look as though it ended at one of them.
            rad = 0.0 if abs(y1 - y2) < 0.01 else -0.12
            ax.add_patch(FancyArrowPatch((x1 + 0.58, y1), (x2 - 0.58, y2), zorder=1,
                                         arrowstyle="-|>", mutation_scale=8,
                                         shrinkA=0, shrinkB=0, linewidth=0.9, color="#888888",
                                         connectionstyle=f"arc3,rad={rad}"))
        for k in col:
            if isinstance(k, tuple):
                s = next(s for s in steps if s[0] == k[1])
                sub = " ".join(s[3]) if s[3] and not a.no_params else ""
                box(k, s[1], sub[:28], "#e8eef7", "#4a6fa5")
            elif k in inputs:
                kind, seq = declared.get(k, ("", ""))
                sub = f"{kind} {len(seq)} nt" if seq else (kind or "supplied")
                box(k, k, sub, "#f3f0e6", "#9a8c5e")
            else:
                final = k in finals
                box(k, k, "product" if final else "", "#eaf4ec" if final else "#ffffff",
                    "#4a8a5e" if final else "#aaaaaa", bold=final)

        ax.set_xlim(-0.9, (ncol - 1) * 1.55 + 0.9)
        ax.set_ylim(-(nrow - 1) * 0.95 - 0.6, 0.6)
        if a.title:
            ax.set_title(a.title, fontsize=10)
        fig.tight_layout()
        fig.savefig(a.out, metadata={"Software": None})
        plt.close(fig)
    finally:
        shutil.rmtree(cfg, ignore_errors=True)

    print(a.out)
    print(f"{len(steps)} steps, {len(inputs)} supplied inputs, "
          f"{len(steps) - len(finals)} intermediates, {len(finals)} final "
          f"{'product' if len(finals) == 1 else 'products'}")
    print("supplied:")
    for m in inputs:
        kind, seq = declared.get(m, ("", ""))
        if seq:
            print(f"  {m}: {kind}, {len(seq)} nt")
        elif kind:
            print(f"  {m}: {kind}, no sequence given")
        else:
            print(f"  {m}: nothing in this file declares it")
    print("steps:")
    for n, op, mats, params, product in steps:
        tail = f"  [{' '.join(params)}]" if params else ""
        print(f"  {n} {op} {' + '.join(mats) or '(nothing)'} -> {product}{tail}")
    print("final: " + ", ".join(finals) if finals else "final: none; every product is consumed")
    if twice:
        print("made more than once: " + ", ".join(sorted(set(twice))))
    if spare:
        print("made and never used: " + ", ".join(spare))


if __name__ == "__main__":
    main()
