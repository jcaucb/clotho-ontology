#!/usr/bin/env python3
"""Build image.heic-convert's worked example: a real HEIC file, of a drawn gel.

    python3 examples/checkpoint-photo.BUILD.py      (writes checkpoint-photo.heic)

NOT a photograph of anybody's gel. The picture is DRAWN here with matplotlib -- a dark lane
background with a ladder and two sample lanes painted as bright bands, in the shape a student's
checkpoint photo takes -- and then encoded to HEIC by macOS's own `sips`, the same encoder the
capability decodes with. So the example input is a genuine HEIC file (the point of the example)
and no real photograph, of any lab, is published in this repository.

The drawn gel carries no EXIF orientation tag, which is also true of the real checkpoint photos
this was built for: the example therefore exercises the "no orientation tag, so written as
stored" path, which is the one a reader needs to understand.

Deterministic: seeded, so the file rebuilds the same way. Needs macOS, as the capability does.
"""
import os
import shutil
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "checkpoint-photo.heic")
PNG = os.path.join(HERE, "checkpoint-photo.png")

LADDER = [(0.12, 1.0), (0.22, 0.55), (0.33, 0.85), (0.45, 0.5), (0.58, 0.45), (0.72, 0.4)]
LANES = {1: [(0.27, 0.95)], 2: [(0.27, 0.9), (0.52, 0.35)]}


def main():
    sips = shutil.which("sips")
    if not sips:
        sys.exit("needs macOS `sips` to encode the HEIC")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import numpy as np

    rng = np.random.default_rng(20261215)
    fig, ax = plt.subplots(figsize=(6.4, 4.8), dpi=200)
    ax.set_facecolor("#120b06")

    grid = rng.normal(0.06, 0.012, (480, 640))
    for lane, bands in [(0, LADDER)] + list(LANES.items()):
        centre = 90 + lane * 170
        for position, strength in bands:
            row = int(position * 430) + 20
            rows = np.arange(480)[:, None]
            cols = np.arange(640)[None, :]
            grid += strength * np.exp(
                -((rows - row) ** 2) / 18.0 - ((cols - centre) ** 2) / 600.0)

    ax.imshow(np.clip(grid, 0, 1), cmap="afmhot", vmin=0, vmax=1.05)
    ax.axis("off")
    fig.subplots_adjust(0, 0, 1, 1)
    fig.savefig(PNG, dpi=200, facecolor="#120b06")
    plt.close(fig)

    result = subprocess.run([sips, "-s", "format", "heic", PNG, "--out", OUT],
                            capture_output=True, text=True)
    os.remove(PNG)
    if result.returncode != 0 or not os.path.exists(OUT):
        sys.exit(f"sips could not write the HEIC: {result.stderr.strip()}")
    print(OUT)


if __name__ == "__main__":
    main()
