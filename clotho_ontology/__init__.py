"""clotho-ontology: the reading interface.

Every reader, a C11 kernel included, calls these functions and never opens the files under
`tree/` and `registry/`. The files are the first storage backend (`flat-json-1`); another can
replace them without any caller changing (interface rule d).

Reading:
    version()                       the tree commit, the interface version, the storage format
    top(depth=2)                    the root levels, each node with its question and counts
    node(id)                        one node in full, or a redirect, or NOT_IN_TREE
    path(id)                        the chain from the root to the node
    resolve(term)                   exact: a name, id or synonym -> node ids (may be empty)
    search(phrase, under=None, k=10)  ranked candidate nodes for loose wording
    members(id, type=None, verb=None) what hangs on a node: functions, views, datums, schemas
    worlds(under=None)              the worlds read into the registry

Every answer is a dict carrying `tree_commit`, so a reader can say which tree it came from.
"Not in the tree" (`found: False`) and "could not read the tree" (an exception) are different.
"""
import json
import os
import re
import subprocess

INTERFACE = "1.0"
ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TYPES = ("schema", "function", "view", "datum")

_cache = {}


class TreeUnreadable(Exception):
    """The storage could not be read. Never rendered as an empty tree."""


def _commit():
    try:
        out = subprocess.run(["git", "-C", ROOT, "rev-parse", "HEAD"], capture_output=True,
                             text=True, timeout=10)
        sha = out.stdout.strip()
        dirty = subprocess.run(["git", "-C", ROOT, "status", "--porcelain", "--", "tree",
                                "registry"], capture_output=True, text=True, timeout=10).stdout
        return (sha or "uncommitted") + ("+local-changes" if dirty.strip() else "")
    except (OSError, subprocess.SubprocessError):
        return "unknown"


def _load():
    if _cache:
        return _cache
    try:
        idx = json.load(open(os.path.join(ROOT, "tree", "index.json")))
        nodes, redirects = {}, {}
        for f in idx["files"]:
            for n in json.load(open(os.path.join(ROOT, "tree", f + ".json")))["nodes"]:
                nodes[n["id"]] = n
        rp = os.path.join(ROOT, "tree", "redirects.json")
        if os.path.exists(rp):
            redirects = json.load(open(rp))
        members = [json.loads(l) for l in open(os.path.join(ROOT, "registry", "members.jsonl"))
                   if l.strip()]
        worlds = [json.loads(l) for l in open(os.path.join(ROOT, "registry", "worlds.jsonl"))
                  if l.strip()]
    except (OSError, ValueError, KeyError) as e:
        raise TreeUnreadable(f"clotho-ontology at {ROOT} could not be read: {e}") from e
    children = {}
    for n in nodes.values():
        for p in n.get("parents", []):
            children.setdefault(p, []).append(n["id"])
    _cache.update(idx=idx, nodes=nodes, redirects=redirects, members=members, worlds=worlds,
                  children=children, commit=_commit())
    return _cache


def _stamp(d):
    d["tree_commit"] = _load()["commit"]
    return d


def _below(i):
    """i and every node under it."""
    t, out, stack = _load(), [], [i]
    while stack:
        x = stack.pop()
        if x not in out:
            out.append(x)
            stack += t["children"].get(x, [])
    return out


def _counts(i):
    """Members under a node (itself included), by type."""
    ids = set(_below(i))
    c = {}
    for m in _load()["members"]:
        if m["node"] in ids:
            c[m["type"]] = c.get(m["type"], 0) + 1
    return c


def _brief(i):
    n = _load()["nodes"][i]
    return {"id": i, "name": n["name"], "definition": n["definition"],
            "question": n.get("question"), "children": len(_load()["children"].get(i, [])),
            "members": _counts(i)}


def version():
    t = _load()
    return _stamp({"interface": INTERFACE, "storage": t["idx"].get("storage"),
                   "nodes": len(t["nodes"]), "members": len(t["members"]),
                   "worlds": len(t["worlds"]), "path": ROOT})


def top(depth=2):
    t = _load()

    def walk(i, d):
        b = _brief(i)
        if d > 0:
            b["under"] = [walk(c, d - 1) for c in sorted(t["children"].get(i, []))]
        return b
    return _stamp({"root": walk(t["idx"]["root"], depth)})


def node(id):
    t = _load()
    if id in t["redirects"]:
        return _stamp({"found": True, "redirect": t["redirects"][id]})
    if id not in t["nodes"]:
        return _stamp({"found": False, "id": id, "why": "not in the tree"})
    n = dict(t["nodes"][id])
    n["children"] = [_brief(c) for c in sorted(t["children"].get(id, []))]
    n["members"] = _counts(id)
    return _stamp({"found": True, "node": n})


def path(id):
    t = _load()
    if id not in t["nodes"]:
        return _stamp({"found": False, "id": id, "why": "not in the tree"})
    chain = [id]
    while t["nodes"][chain[0]].get("parents"):
        chain.insert(0, t["nodes"][chain[0]]["parents"][0])
    return _stamp({"found": True, "path": chain})


def _norm(s):
    return re.sub(r"[^a-z0-9]+", " ", s.lower()).strip()


def resolve(term):
    t, k = _load(), _norm(term)
    hits = [i for i, n in t["nodes"].items()
            if k in {_norm(i), _norm(n["name"])} | {_norm(s) for s in n.get("synonyms", [])}]
    return _stamp({"term": term, "nodes": sorted(hits)})


def search(phrase, under=None, k=10):
    """Rank nodes by word overlap with name, synonyms, definition, phrasings and the
    descriptions of what hangs on them. A ranker: it always returns its best few."""
    t = _load()
    words = set(_norm(phrase).split()) - {"a", "an", "the", "for", "of", "to", "this", "and",
                                          "or", "me", "my", "i", "make", "is", "it", "in"}
    pool = _below(under) if under else list(t["nodes"])
    text = {}
    for m in t["members"]:
        text[m["node"]] = text.get(m["node"], "") + " " + m.get("description", "")
    scored = []
    for i in pool:
        n = t["nodes"][i]
        strong = set(_norm(" ".join([i, n["name"]] + n.get("synonyms", []))).split())
        weak = set(_norm(" ".join([n["definition"]] + n.get("phrases", []) +
                                  [text.get(i, "")])).split())
        s = 3 * len(words & strong) + len(words & weak)
        if s:
            scored.append((s, i))
    scored.sort(key=lambda x: (-x[0], x[1]))
    return _stamp({"phrase": phrase, "under": under,
                   "nodes": [dict(_brief(i), score=s) for s, i in scored[:k]]})


def members(id, type=None, verb=None):
    t = _load()
    if id not in t["nodes"]:
        return _stamp({"found": False, "id": id, "why": "not in the tree"})
    out = [m for m in t["members"] if m["node"] == id
           and (type is None or m["type"] == type) and (verb is None or m.get("verb") == verb)]
    return _stamp({"found": True, "node": id, "members": out})


def worlds(under=None):
    t = _load()
    ws = t["worlds"]
    if under:
        ids = set(_below(under))
        keep = {m["world"] for m in t["members"] if m["node"] in ids}
        ws = [w for w in ws if w["repo"] in keep]
    return _stamp({"under": under, "worlds": ws})
