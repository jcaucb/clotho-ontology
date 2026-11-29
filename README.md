# clotho-ontology

One curated tree of the kinds of things software capabilities are about, and the published
worlds whose functions, views, datums and schemas hang on it. It is just a repository: no
server. Clone it and import the module; a C11 kernel mounts it like any other world and finds
it because its connector says it `holds` `ontology`.

## How the tree is divided

- **Subject first, type last.** Nodes are kinds of thing (sequence > DNA). A function hangs on the
  node it takes, a view on the node it draws, a datum on the node it is an instance of.
- **One question per split**, written on the parent ("What kind of molecule?").
- **A node can be judged from itself**: a one-line definition, includes/excludes, synonyms,
  and counts of what is under each child.
- **About 5 to 15 children, no more than about 6 levels.** Split past ~30 members, fold below ~3.
- **By what a thing is, never where it came from.** World, lab and language are labels on members.
- **Verbs are a short list**, not a tree. **Names are the practitioner's plain word**; ids are
  permanent and a move leaves a redirect.

## The interface (read through these, never the files)

```python
import clotho_ontology as o
o.version()                         # tree commit, interface version, storage format
o.top(depth=2)                      # root levels with questions and member counts
o.node("qr-code")                   # one node in full; found: False if not in the tree
o.path("oligo")                     # ["thing", "sequence", "oligo"]
o.resolve("primer")                 # exact: name, id or synonym -> ["oligo"]
o.search("QR code for a web link")  # ranked candidate nodes (a ranker: always answers)
o.members("qr-code")                # what hangs there, each with world, commit, licence
o.worlds(under="lab-material")      # worlds read into the registry
```

Every answer carries `tree_commit`. "Not in the tree" is `found: False`; an unreadable tree
raises `TreeUnreadable`, never an empty answer. Storage today is flat JSON (`tree/` one file
per top-level subtree, `registry/worlds.jsonl`, `registry/members.jsonl`); it can change
without any caller changing.

## What is in it

A seed: 17 nodes, the public worlds C6-Multiplatform and cloning-tutorials, and
[qrcode-world](https://github.com/jcaucb/qrcode-world), a wrapper of python-qrcode made to show
that an ordinary non-science project can be wrapped and found. Members are `indexed`: listed
here at a named commit, runnable only where a reader has mounted the world. Changes come as pull
requests; nothing writes the tree directly.

`python3 tests/test_interface.py` checks the interface.
