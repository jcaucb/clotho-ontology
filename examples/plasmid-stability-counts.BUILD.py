#!/usr/bin/env python3
"""Build plasmid.stability's worked example: SYNTHETIC colony counts with known loss rates.

    python3 examples/plasmid-stability-counts.BUILD.py     (writes plasmid-stability-counts.csv)

These are not anybody's plates. Four constructs are drawn from the model the estimator assumes
-- each division loses the plasmid with probability p, so a colony still carries it with
probability (1-p)^n -- at four loss rates spanning what a partition system does, counted at two
numbers of generations, with the plate sizes a real screen gets (tens of colonies, not
thousands). The example is synthetic ON PURPOSE: the true rate is written down here, so the
example checks that the estimator recovers it and that its interval covers it, which no real
dataset can do.

    stable-root     p = 0.002   a well-partitioned plasmid
    weak-par        p = 0.02    a partition mutant
    broken-par      p = 0.08    partitioning gone
    zero-observed   p = 0.001   a rate too low to see in 90 colonies: the assay's blind spot

Seeded, so the file rebuilds byte for byte.
"""
import csv
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TRUE = {"stable-root": 0.002, "weak-par": 0.02, "broken-par": 0.08, "zero-observed": 0.001}
GENERATIONS = [10, 20]
PICKS = 3
PLATE = 48                      # colonies counted per pick

rng = np.random.default_rng(20261211)
rows = []
for name, p in TRUE.items():
    for gen in GENERATIONS:
        for pick in range(PICKS):
            retained = int(rng.binomial(PLATE, (1 - p) ** gen))
            rows.append({"construct": name, "generations": gen,
                         "retained": retained, "lost": PLATE - retained,
                         "note": f"pick {pick + 1}, SYNTHETIC, true p={p}"})

path = os.path.join(HERE, "plasmid-stability-counts.csv")
with open(path, "w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=["construct", "generations", "retained", "lost", "note"])
    w.writeheader()
    w.writerows(rows)
print(path, len(rows), "rows")
