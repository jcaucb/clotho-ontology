#!/usr/bin/env python3
"""Build assay.kinetics' worked example: SYNTHETIC enzyme progress curves with known Vmax and Km.

    python3 examples/enzyme-progress.BUILD.py     (writes enzyme-progress.csv)

These are not anybody's wells. One enzyme at eight substrate levels, 5 to 400 uM, three
replicate wells each, read every 2 minutes for 20 minutes as the absorbance of a coloured product
(0.010 absorbance per uM of product over a 0.045 baseline, the shape of a p-nitrophenol release
assay). The curves are the INTEGRATED Michaelis-Menten equation (the Lambert W solution,
Schnell and Mendoza 1997), not straight lines, so the low substrate levels run out and bend
within the run, which is what the initial-rate step has to cope with:

    Vmax = 0.80 uM/min    Km = 50 uM

Each read has 0.003 absorbance of noise. Seeded, so the file rebuilds byte for byte.
"""
import csv
import os

import numpy as np
from scipy.special import lambertw

HERE = os.path.dirname(os.path.abspath(__file__))
VMAX, KM = 0.80, 50.0
LEVELS = [5, 10, 25, 50, 100, 200, 300, 400]
TIMES = list(range(0, 21, 2))
EPS, BASE, NOISE, REPS = 0.010, 0.045, 0.003, 3


def product(s0, t):
    s = KM * lambertw((s0 / KM) * np.exp((s0 - VMAX * t) / KM)).real
    return s0 - s


rng = np.random.default_rng(20261213)
with open(os.path.join(HERE, "enzyme-progress.csv"), "w", newline="") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(["substrate (uM)", "time (min)", "well", "A405"])
    for s0 in LEVELS:
        for r in range(1, REPS + 1):
            for t in TIMES:
                a = BASE + EPS * product(s0, t) + rng.normal(0, NOISE)
                w.writerow([s0, t, f"S{s0}-{r}", f"{a:.4f}"])
