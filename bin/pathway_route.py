#!/usr/bin/env python3
"""A route through a reaction network, found by network expansion and drawn.

    python3 bin/pathway_route.py REACTIONS --target NAME [--chems F] [--seeds F] [--out PNG]

Given a reaction network as an edge list (which compound ids go in, which come out) and the
compounds you already have, find how to make a target compound and draw the route.

WHY EXPANSION AND NOT SHORTEST PATH.  The obvious thing -- make a graph whose nodes are
compounds, join a substrate to a product, run Dijkstra -- gives chemically false answers on
every real network, because every reaction touching water joins its substrates to water and
every reaction touching ATP joins them to ATP.  The "shortest route" from glucose to almost
anything then runs glucose -> ATP -> target in two steps, through a cofactor that carries none
of the carbon.  This searches forward instead, and fires a reaction only when EVERY one of its
substrates is already in hand.  A route found that way is one you could actually run in the
order printed: nothing in it depends on a compound that does not yet exist.

The cost of that honesty is that the seed set matters.  If the cofactors a network uses are not
seeded, nothing fires and the answer is "nothing is reachable" -- so the output always says how
many reactions fired and, when the answer is thin, which compounds blocked the most reactions.
"""
import argparse
import csv
import os
import sys
from collections import defaultdict

# Column headers accepted for each field, lowercased.  Real files disagree about these.
COL_RXN = ("rxnid", "rxn_id", "id", "reaction", "reaction_id")
COL_EC = ("ecnum", "ec", "ec_number", "ecnumber", "enzyme")
COL_SUB = ("substrates", "substrate", "reactants", "left", "inputs")
COL_PROD = ("products", "product", "right", "outputs")
COL_CHEM = ("id", "chemid", "chem_id", "compound_id")
COL_NAME = ("name", "common_name", "compound", "chemical")


def _pick(header, names, what, path):
    """The index of the first column in HEADER whose name is one of NAMES."""
    low = [h.strip().lower() for h in header]
    for n in names:
        if n in low:
            return low.index(n)
    raise SystemExit(
        "%s: no column for %s. Looked for %s; this file's columns are %s"
        % (path, what, "/".join(names), ", ".join(header) or "(none)")
    )


def _rows(path):
    """Tab-separated rows.  Text mode, so a file written with CR-only line endings -- which
    the older curated exports are -- is split into lines like any other."""
    with open(path, newline=None, encoding="utf-8", errors="replace") as fh:
        for row in csv.reader(fh, delimiter="\t"):
            if row and any(c.strip() for c in row):
                yield row


def read_reactions(path):
    it = _rows(path)
    try:
        header = next(it)
    except StopIteration:
        raise SystemExit("%s: empty" % path)
    i_r = _pick(header, COL_RXN, "the reaction id", path)
    i_s = _pick(header, COL_SUB, "the substrates", path)
    i_p = _pick(header, COL_PROD, "the products", path)
    try:
        i_e = _pick(header, COL_EC, "the EC number", path)
    except SystemExit:
        i_e = None                                  # an EC number is useful, not required
    out = []
    for row in it:
        if len(row) <= max(i_r, i_s, i_p):
            continue
        subs = tuple(row[i_s].split())
        prods = tuple(row[i_p].split())
        if not subs or not prods:
            continue
        ec = row[i_e].strip() if i_e is not None and len(row) > i_e else ""
        out.append({"id": row[i_r].strip(), "ec": ec, "subs": subs, "prods": prods})
    if not out:
        raise SystemExit("%s: no reactions with both substrates and products" % path)
    return out


def read_chems(path):
    """id -> name, plus the two ways a compound gets named from outside: by name and by InChI.

    The InChI index matters more than it looks.  The curated compound tables and the curated
    lists of starting compounds are separate files that agree on structures and NOT on names --
    one calls it `glucose`, the other `alpha-d-glucose` -- so joining them by name silently
    drops most of the starting set and the search then reports almost nothing reachable.
    InChI is the key they actually share.
    """
    it = _rows(path)
    try:
        header = next(it)
    except StopIteration:
        raise SystemExit("%s: empty" % path)
    i_i = _pick(header, COL_CHEM, "the compound id", path)
    i_n = _pick(header, COL_NAME, "the compound name", path)
    low = [h.strip().lower() for h in header]
    i_k = low.index("inchi") if "inchi" in low else None
    name, by_name, by_inchi = {}, {}, {}
    for row in it:
        if len(row) <= max(i_i, i_n):
            continue
        cid, nm = row[i_i].strip(), row[i_n].strip()
        if not cid:
            continue
        name[cid] = nm
        if nm:
            by_name.setdefault(nm.lower(), cid)
        if i_k is not None and len(row) > i_k:
            k = row[i_k].strip().strip('"')
            if k:
                by_inchi.setdefault(k, cid)
    return name, by_name, by_inchi


def suggest(query, name, limit=6):
    """Compounds whose name contains QUERY, for a table too big to eyeball."""
    q = query.lower()
    out = [(cid, nm) for cid, nm in name.items() if nm and q in nm.lower()]
    out.sort(key=lambda kv: len(kv[1]))
    return out[:limit]


def read_seeds(path, by_name, by_inchi):
    """The compounds already in hand.  Accepts a bare list of ids or names, one per line, or a
    table with a name column (the curated metabolite lists are the latter)."""
    rows = list(_rows(path))
    if not rows:
        raise SystemExit("%s: empty" % path)
    header = [h.strip().lower() for h in rows[0]]
    seeds, unknown, kind = [], [], {}
    i_d = header.index("descriptor") if "descriptor" in header else None
    i_k = header.index("inchi") if "inchi" in header else None
    if any(h in COL_NAME for h in header) or any(h in COL_CHEM for h in header):
        try:
            i_i = _pick(rows[0], COL_CHEM, "", path)
        except SystemExit:
            i_i = None
        try:
            i_n = _pick(rows[0], COL_NAME, "", path)
        except SystemExit:
            i_n = None
        for row in rows[1:]:
            got = None
            if i_i is not None and len(row) > i_i and row[i_i].strip():
                got = row[i_i].strip()
            else:
                # InChI first: it is the key the curated files agree on. Name is the fallback.
                if i_k is not None and len(row) > i_k:
                    got = by_inchi.get(row[i_k].strip().strip('"'))
                if got is None and i_n is not None and len(row) > i_n and row[i_n].strip():
                    got = by_name.get(row[i_n].strip().lower())
                if got is None and i_n is not None and len(row) > i_n and row[i_n].strip():
                    unknown.append(row[i_n].strip())
            if got:
                seeds.append(got)
                if i_d is not None and len(row) > i_d:
                    kind[got] = row[i_d].strip().lower()
    else:
        for row in rows:
            tok = row[0].strip()
            if not tok or tok.startswith("#"):
                continue
            got = tok if tok in by_name.values() or not by_name else by_name.get(tok.lower(), tok)
            seeds.append(by_name.get(tok.lower(), tok))
    return seeds, unknown, kind


def expand(reactions, seeds, max_rounds=200):
    """Fire every reaction all of whose substrates are in hand; repeat until nothing new.

    Returns (depth, made_by, rounds, fired):
        depth[c]    the round in which c first became available (seeds are 0)
        made_by[c]  the reaction that first made c (seeds have none)
        fired       the reactions that fired at all
    """
    depth = {c: 0 for c in seeds}
    made_by, fired, ready = {}, [], set()
    by_sub = defaultdict(list)
    for r in reactions:
        for s in set(r["subs"]):
            by_sub[s].append(r)
    pending = list(reactions)
    frontier = set(seeds)
    rounds = 0
    while frontier and rounds < max_rounds:
        rounds += 1
        # only reactions touching something new can have become ready
        candidates, seen = [], set()
        for c in frontier:
            for r in by_sub.get(c, ()):
                if id(r) not in seen:
                    seen.add(id(r))
                    candidates.append(r)
        new = set()
        for r in candidates:
            if all(s in depth for s in r["subs"]):
                if id(r) not in ready:
                    ready.add(id(r))
                    fired.append(r)           # ready counts, even when it makes nothing new
                for p in r["prods"]:
                    if p not in depth and p not in new:
                        new.add(p)
                        made_by.setdefault(p, r)
        for p in new:
            depth[p] = rounds
        frontier = new
    return depth, made_by, rounds, fired


def route_to(target, made_by, depth):
    """The reactions needed for TARGET, deepest last, with nothing in it twice."""
    need, order, seen = [target], [], set()

    def walk(c):
        if c in seen:
            return
        seen.add(c)
        r = made_by.get(c)
        if r is None:
            return                                   # a seed: a leaf of the route
        for s in r["subs"]:
            walk(s)
        if r not in order:
            order.append(r)

    walk(target)
    order.sort(key=lambda r: max(depth.get(p, 0) for p in r["prods"]))
    return order


def blockers(reactions, depth, limit=5):
    """Compounds that, missing, stopped the most reactions.  Says WHY an answer is thin."""
    count = defaultdict(int)
    for r in reactions:
        missing = [s for s in r["subs"] if s not in depth]
        if len(missing) == 1:                        # one compound away from firing
            count[missing[0]] += 1
    return sorted(count.items(), key=lambda kv: -kv[1])[:limit]


def draw(path, order, target, depth, name, seeds, side):
    """SIDE compounds (cofactors, inorganics) are written beside the arrow that uses them, the
    way a textbook pathway chart does, not drawn as boxes. Drawn as boxes they are the visual
    twin of the shortest-path problem this searcher avoids: ATP and water touch most reactions,
    so a shared box for each lays a long line across every other step in the figure."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.patches import FancyArrowPatch, FancyBboxPatch

    def lbl(c):
        n = name.get(c, c)
        return n if len(n) <= 28 else n[:26] + ".."

    compounds = {target}
    for r in order:
        compounds.update(s for s in r["subs"] if s not in side)
        for p in r["prods"]:
            if p in side:
                continue
            if p == target or any(p in rr["subs"] for rr in order):
                compounds.add(p)
    layers = defaultdict(list)
    for c in compounds:
        layers[depth.get(c, 0)].append(c)
    for d in layers:
        layers[d].sort(key=lambda c: lbl(c))
    pos = {}
    width = max(len(v) for v in layers.values())
    for d, cs in layers.items():
        for i, c in enumerate(cs):
            x = (i + 1) * (width + 1) / (len(cs) + 1)
            pos[c] = (x, -d)

    depth_max = max(layers)
    fig_w = max(7.0, width * 2.1)
    fig_h = max(4.5, (depth_max + 1) * 1.15)
    fig, ax = plt.subplots(figsize=(fig_w, fig_h))

    for c, (x, y) in pos.items():
        is_seed = c in seeds
        is_target = c == target
        face = "#ffe9a8" if is_target else ("#dfe9f5" if is_seed else "#ffffff")
        edge = "#b07d00" if is_target else ("#5a7ca8" if is_seed else "#555555")
        ax.add_patch(FancyBboxPatch(
            (x - 0.46, y - 0.17), 0.92, 0.34, boxstyle="round,pad=0.02,rounding_size=0.06",
            linewidth=1.6 if is_target else 1.0, facecolor=face, edgecolor=edge, zorder=3))
        ax.text(x, y, lbl(c), ha="center", va="center", fontsize=7.4,
                fontweight="bold" if is_target else "normal", zorder=4)

    for r in order:
        prods = [p for p in r["prods"] if p in pos]
        if not prods:
            continue
        p = max(prods, key=lambda q: depth.get(q, 0))
        subs = [s for s in r["subs"] if s in pos]
        if not subs:
            continue
        px, py = pos[p]
        # Halfway between the substrates' centre and this reaction's OWN product, so two
        # reactions sharing a substrate but making different things do not stack their labels.
        mx = (sum(pos[s][0] for s in subs) / len(subs) + px) / 2.0
        my = py + 0.5
        for s in subs:
            sx, sy = pos[s]
            ax.add_patch(FancyArrowPatch((sx, sy - 0.18), (mx, my), arrowstyle="-",
                                         linewidth=0.9, color="#8a8a8a", zorder=1,
                                         connectionstyle="arc3,rad=0.0"))
        ax.add_patch(FancyArrowPatch((mx, my), (px, py + 0.19), arrowstyle="-|>",
                                     mutation_scale=11, linewidth=1.3, color="#444444",
                                     zorder=2))
        tag = r["ec"] or ("rxn " + r["id"])
        ax.text(mx + 0.06, my + 0.07, tag, ha="left", va="center", fontsize=6.6,
                color="#1b5e20", style="italic", zorder=4)
        cof_in = [lbl(s) for s in r["subs"] if s in side]
        cof_out = [lbl(p) for p in r["prods"] if p in side]
        bits = []
        if cof_in:
            bits.append("+ " + ", ".join(cof_in))
        if cof_out:
            bits.append("→ " + ", ".join(cof_out))
        if bits:
            ax.text(mx + 0.06, my - 0.10, "   ".join(bits), ha="left", va="center",
                    fontsize=5.8, color="#777777", zorder=4)

    ax.set_xlim(0, width + 1)
    ax.set_ylim(-depth_max - 0.6, 0.75)
    ax.axis("off")
    ax.set_title("Route to %s: %d reaction(s)" % (lbl(target), len(order)), fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main(argv=None):
    ap = argparse.ArgumentParser(
        description="Find and draw a route from the compounds you have to a target compound.")
    ap.add_argument("reactions", help="reaction network, tab-separated, with substrate and "
                                      "product id columns")
    ap.add_argument("--target", required=True, help="the compound to make, by name or id")
    ap.add_argument("--chems", help="compound table (id, name), so compounds read as names")
    ap.add_argument("--seeds", help="the compounds already in hand; without it, --seed only")
    ap.add_argument("--seed", action="append", default=[],
                    help="one more starting compound, by name or id; repeatable")
    ap.add_argument("--out", help="write the route drawing here (PNG)")
    ap.add_argument("--show-cofactors", action="store_true",
                    help="draw cofactors as boxes too, instead of beside the arrow that uses "
                         "them; honest but usually unreadable")
    ap.add_argument("--max-rounds", type=int, default=200)
    a = ap.parse_args(argv)

    reactions = read_reactions(a.reactions)
    name, by_name, by_inchi = ({}, {}, {})
    if a.chems:
        name, by_name, by_inchi = read_chems(a.chems)

    seeds, unknown_seeds, kind = ([], [], {})
    if a.seeds:
        seeds, unknown_seeds, kind = read_seeds(a.seeds, by_name, by_inchi)
    for s in a.seed:
        seeds.append(by_name.get(s.lower(), s))
    seeds = list(dict.fromkeys(seeds))
    if not seeds:
        raise SystemExit("no starting compounds: give --seeds FILE or --seed NAME")

    target = by_name.get(a.target.lower()) or by_inchi.get(a.target.strip('"')) or a.target
    in_network = any(target in r["subs"] or target in r["prods"] for r in reactions)

    all_ids = set()
    for r in reactions:
        all_ids.update(r["subs"])
        all_ids.update(r["prods"])
    live_seeds = [s for s in seeds if s in all_ids]

    print("network: %d reaction(s), %d compound(s); %d of %d starting compound(s) appear in it"
          % (len(reactions), len(all_ids), len(live_seeds), len(seeds)))
    if unknown_seeds:
        print("  %d starting compound(s) not in the compound table, ignored: %s"
              % (len(unknown_seeds), ", ".join(unknown_seeds[:4])))

    if not in_network:
        # Absence is not zero: not in the network at all is a different answer from unreachable.
        print("target %s: NOT IN THIS NETWORK -- no reaction makes or consumes it." % a.target)
        if a.chems and target not in name:
            print("  no compound in the compound table is called exactly that, either.")
            near = suggest(a.target, name)
            if near:
                print("  did you mean:")
                for cid, nm in near:
                    print("    %-10s %s" % (cid, nm))
            else:
                print("  and nothing in it has that word in its name.")
        return 2

    depth, made_by, rounds, fired = expand(reactions, live_seeds, a.max_rounds)
    print("expansion: %d reaction(s) fired over %d round(s); %d compound(s) reachable"
          % (len(fired), rounds, len(depth)))

    if target not in depth:
        print("target %s: IN THE NETWORK BUT NOT REACHABLE from these starting compounds."
              % (name.get(target, target)))
        bl = blockers(reactions, depth)
        if bl:
            print("  one compound short of firing, most often missing:")
            for c, n in bl:
                # the id as well as the name: these tables carry many compounds named
                # "undefined", and a list of identical names tells you nothing to act on
                print("    %-10s %-28s blocks %d reaction(s)"
                      % (c, (name.get(c) or "(unnamed)")[:28], n))
        else:
            print("  no reaction is one compound short; the network is disconnected from these"
                  " starting compounds, not merely under-seeded.")
        return 1

    order = route_to(target, made_by, depth)
    if not order:
        print("target %s is already a starting compound; no reactions needed."
              % name.get(target, target))
        return 0

    print("route to %s: %d reaction(s), %d round(s) deep"
          % (name.get(target, target), len(order), depth[target]))
    for i, r in enumerate(order, 1):
        made = [p for p in r["prods"] if made_by.get(p) is r]
        shown = made or list(r["prods"])
        print("  %2d. %-10s %s" % (i, r["ec"] or ("rxn " + r["id"]),
                                   " + ".join(name.get(s, s) for s in r["subs"])))
        print("      %-10s -> %s" % ("", " + ".join(name.get(p, p) for p in shown)))

    if a.out:
        # A starting compound is a cofactor unless it is the feedstock the route is built from.
        # With no descriptor column, fall back to how widely it is used: a starting compound
        # feeding many of the route's reactions is carrying no carbon through it.
        if kind:
            side = {c for c in live_seeds
                    if "feedstock" not in kind.get(c, "") and c != target}
        else:
            use = defaultdict(int)
            for r in order:
                for s in set(r["subs"]):
                    use[s] += 1
            side = {c for c in live_seeds if use[c] > 1 and c != target}
        for r in order:                       # a product made only as a by-product is a side one
            for p in r["prods"]:
                if p != target and made_by.get(p) is not r and p not in live_seeds:
                    side.add(p)
        if a.show_cofactors:
            side = set()
        draw(a.out, order, target, depth, name, set(live_seeds), side)
        print(a.out)
    return 0


if __name__ == "__main__":
    sys.exit(main())
