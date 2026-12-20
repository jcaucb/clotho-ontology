#!/usr/bin/env python3
"""Build examples/reporter-screen.csv, the worked example of assay.compare. SYNTHETIC.

No laboratory data of any installation is published here. These are nobody's wells: the
readings are drawn from a normal distribution, seeded so the file rebuilds byte for byte.

It is synthetic on purpose. What a comparison tool has to be judged on is whether it recovers a
difference that is really there and declines to claim one that is not, and only invented data
knows which is which. So each group's draw is then RESCALED to exactly the mean and standard
deviation written below, before rounding to one decimal. That makes the differences in the table
exactly the differences stated here, rather than whatever a particular draw happened to give —
one block of twelve from this seed came out at a quarter of its stated spread, and an example
built on a freak draw documents the draw instead of the tool.

    construct        mean    sd     n     true difference from the control
    empty vector      400    45    12     - (the control)
    promoter A       4200   260    12     +3800
    promoter B       1500   120    12     +1100
    promoter C        620    60    12      +220
    no promoter       400    45    12         0   <- nothing to find
    promoter D       1800   150     2     too few wells to resample at all

    python3 examples/reporter-screen.BUILD.py > examples/reporter-screen.csv
"""
import numpy as np

GROUPS = [("empty vector", 400, 45, 12),
          ("promoter A", 4200, 260, 12),
          ("promoter B", 1500, 120, 12),
          ("promoter C", 620, 60, 12),
          ("no promoter", 400, 45, 12),
          ("promoter D", 1800, 150, 2)]

rng = np.random.default_rng(20261220)
print("construct,well,fluorescence (RFU)")
well = 0
for name, mean, sd, n in GROUPS:
    v = rng.normal(0, 1, n)
    v = (v - v.mean()) / v.std(ddof=1) * sd + mean
    for x in v:
        row, col = divmod(well, 12)
        print(f"{name},{'ABCDEFGH'[row]}{col + 1},{round(float(x), 1)}")
        well += 1
