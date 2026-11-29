"""Run: python3 tests/test_interface.py"""
import os, sys
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import clotho_ontology as o

v = o.version()
assert v["interface"] == "1.0" and v["tree_commit"] and v["nodes"] > 0
assert o.path("oligo")["path"] == ["thing", "sequence", "oligo"]
assert o.resolve("primer")["nodes"] == ["oligo"]
assert o.resolve("no such word")["nodes"] == []                  # exact: it can abstain
assert o.node("no-such-node")["found"] is False                  # not in the tree, said so
assert o.search("QR code for a web link")["nodes"][0]["id"] == "qr-code"
qr = o.members("qr-code")["members"]
assert {m["id"] for m in qr} == {"qr.text", "qr.png"} and all(m["commit"] for m in qr)
assert all(n["parents"] or i == "thing" for i, n in o._load()["nodes"].items())
for m in o._load()["members"]:                                    # every member on a real node
    assert m["node"] in o._load()["nodes"], m
    assert m["type"] in o.TYPES, m
print("PASS clotho-ontology interface")
