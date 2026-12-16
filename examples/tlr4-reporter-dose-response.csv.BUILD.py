#!/usr/bin/env python3
"""Write examples/tlr4-reporter-dose-response.csv: a SYNTHETIC dose-response series.

Two endotoxin preparations read on a TLR4 reporter line, three independent experiments each,
two wells per concentration, eight concentrations spanning five decades. The numbers are drawn
from a Hill curve with a fixed seed and are nobody's data; they exist so
sharables/assay/dose-response.json has a worked example that reproduces exactly.

    python3 examples/tlr4-reporter-dose-response.csv.BUILD.py > examples/tlr4-reporter-dose-response.csv
"""
import random

SERIES = [
    # name,                       midpoint ng/mL, hill, bottom, top
    ("LPS E. coli O111:B4", 0.30, 1.1, 0.05, 1.95),
    ("lipid A hexa-acyl variant", 7.5, 0.95, 0.06, 1.70),
]
CONCS = [0.003, 0.01, 0.03, 0.1, 0.3, 1.0, 3.0, 10.0, 30.0]
EXPERIMENTS = ["2026-03-04", "2026-03-11", "2026-03-18"]

rng = random.Random(20261216)
print("compound,experiment,concentration (ng/mL),response (OD630)")
for name, ec50, hill, bottom, top in SERIES:
    for exp in EXPERIMENTS:
        scale = rng.uniform(0.93, 1.07)       # plate-to-plate gain
        shift = rng.uniform(0.85, 1.18)       # preparation-to-preparation potency
        for c in CONCS:
            frac = c ** hill / ((ec50 * shift) ** hill + c ** hill)
            mean = (bottom + (top - bottom) * frac) * scale
            for _ in range(2):
                y = mean + rng.gauss(0, 0.025 + 0.03 * mean)
                print(f"{name},{exp},{c:g},{max(y, 0.01):.3f}")
