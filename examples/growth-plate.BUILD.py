#!/usr/bin/env python3
"""Build assay.growth's worked example: a SYNTHETIC plate-reader growth run with known parameters.

    python3 examples/growth-plate.BUILD.py     (writes growth-plate.csv)

These are not anybody's wells. Three strains, three replicate wells each, and three blank wells
are read every 15 minutes for 12 hours, the way a plate reader's kinetic run is exported (a time
column, one column per well). The curves are drawn from the Baranyi-Roberts model (Baranyi &
Roberts 1994), NOT from the modified Gompertz model the fitter uses, so the example checks that
the estimates recover the truth without the fitter being handed its own model:

    parent           mu = 1.20 /h (doubling 34.7 min)   lag 1.0 h   K = 1.20 OD
    plasmid-burden   mu = 0.60 /h (doubling 69.3 min)   lag 2.0 h   K = 1.00 OD
    still-growing    mu = 0.35 /h (doubling 119 min)    lag 3.0 h   K = 1.50 OD

every well starting at OD 0.005 above the blank. Only the parent reaches its K within the 12
hours; the other two are still growing at the last read. Each read is the cells' OD plus the plate and
medium (0.045), with 1.5% multiplicative and 0.002 OD additive noise, rounded to the 4 decimals a
Tecan prints. Seeded, so the file rebuilds byte for byte.
"""
import csv
import math
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
TRUE = {"parent": (1.20, 1.0, 1.20),
        "plasmid-burden": (0.60, 2.0, 1.00),
        "still-growing": (0.35, 3.0, 1.50)}
N0, BLANK, REPS = 0.005, 0.045, 3
TIMES = [15 * i for i in range(49)]               # minutes, 0-720


def baranyi(t, mu, lag, k):
    h0 = mu * lag
    a = t + math.log(math.exp(-mu * t) + math.exp(-h0) - math.exp(-mu * t - h0)) / mu
    y = math.log(N0) + mu * a - math.log(1 + (math.exp(mu * a) - 1) / (k / N0))
    return math.exp(y)


rng = np.random.default_rng(20261213)
cols = {}
for name, (mu, lag, k) in TRUE.items():
    for r in range(1, REPS + 1):
        cols[f"{name} rep{r}"] = [baranyi(t / 60, mu, lag, k) for t in TIMES]
for r in range(1, REPS + 1):
    cols[f"blank rep{r}"] = [0.0] * len(TIMES)

with open(os.path.join(HERE, "growth-plate.csv"), "w", newline="") as fh:
    w = csv.writer(fh, lineterminator="\n")
    w.writerow(["Time (min)"] + list(cols))
    for i, t in enumerate(TIMES):
        row = [t]
        for name, ys in cols.items():
            od = (ys[i] + BLANK) * (1 + rng.normal(0, 0.015)) + rng.normal(0, 0.002)
            row.append(f"{od:.4f}")
        w.writerow(row)
