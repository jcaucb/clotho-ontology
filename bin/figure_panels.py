#!/usr/bin/env python3
"""Several pictures assembled into one labelled figure.

DIY, written 2026-12-20, inspired by figquilt (MIT, https://github.com/yy/figquilt), whose idea
is a declarative layout with automatic panel lettering. Its own engine is PyMuPDF, which is
AGPL-3.0-or-commercial, so it could not be wrapped under the permissive-only rule; what is taken
is the idea, not a line of code. Built on Pillow and Matplotlib, which this repository already
pins everywhere.

    figure_panels.py <panel.png> [<panel.png> ...] --out <figure.png>
                     [--cols N] [--width-mm 180] [--dpi 300] [--labels A,B,C | --no-labels]
                     [--label-style "A"|"a"|"(A)"|"A."] [--captions "first;second;third"]
                     [--caption TEXT] [--title TEXT] [--background white|none]

Panels are placed left to right, top to bottom, in the order given. No panel is ever stretched:
each keeps its own aspect ratio, and a row is as tall as its tallest panel needs.
"""
import argparse
import math
import os
import sys

MM_PER_INCH = 25.4
STYLES = {"A": "{L}", "a": "{l}", "(A)": "({L})", "(a)": "({l})", "A.": "{L}.", "a.": "{l}."}


def letters(n):
    """A, B, ... Z, AA, AB, ... — so a 30-panel supplement does not run out."""
    out = []
    for i in range(n):
        s, k = "", i
        while True:
            s = chr(ord("A") + k % 26) + s
            k = k // 26 - 1
            if k < 0:
                break
        out.append(s)
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("panels", nargs="+", help="PNG, JPEG or TIFF files, in reading order")
    p.add_argument("--out", required=True, help="PNG to write (overwritten)")
    p.add_argument("--cols", type=int, help="columns (default: a near-square grid)")
    p.add_argument("--width-mm", type=float, default=180.0,
                   help="finished figure width in mm (default 180, a two-column page)")
    p.add_argument("--dpi", type=int, default=300)
    p.add_argument("--labels", help="comma-separated panel labels, instead of A,B,C")
    p.add_argument("--no-labels", action="store_true")
    p.add_argument("--label-style", choices=sorted(STYLES), default="A")
    p.add_argument("--captions", help="semicolon-separated caption under each panel")
    p.add_argument("--caption", help="one caption under the whole figure")
    p.add_argument("--title")
    p.add_argument("--background", default="white", help="'white' or 'none' for transparent")
    args = p.parse_args()

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from PIL import Image

    images, sizes = [], []
    for path in args.panels:
        if not os.path.isfile(path):
            sys.exit(f"figure_panels: no such panel file: {path}")
        try:
            im = Image.open(path)
            im.load()
        except Exception as exc:                                   # noqa: BLE001
            sys.exit(f"figure_panels: cannot read {path} as an image: {exc}")
        if im.mode not in ("RGB", "RGBA", "L"):
            im = im.convert("RGBA")
        images.append(im)
        sizes.append(im.size)

    n = len(images)
    cols = args.cols or (1 if n == 1 else min(n, int(math.ceil(math.sqrt(n)))))
    if cols < 1:
        sys.exit("figure_panels: --cols must be 1 or more")
    rows = int(math.ceil(n / cols))

    if args.no_labels:
        labels = [""] * n
    elif args.labels:
        labels = [s.strip() for s in args.labels.split(",")]
        if len(labels) != n:
            sys.exit(f"figure_panels: --labels gives {len(labels)} label(s) for {n} panel(s)")
    else:
        labels = [STYLES[args.label_style].format(L=L, l=L.lower()) for L in letters(n)]

    captions = [""] * n
    if args.captions:
        got = [s.strip() for s in args.captions.split(";")]
        if len(got) != n:
            sys.exit(f"figure_panels: --captions gives {len(got)} caption(s) for {n} panel(s)")
        captions = got

    # Geometry, in inches. Nothing is stretched: a cell is as wide as the column and as tall as
    # that panel's own aspect ratio makes it.
    W = args.width_mm / MM_PER_INCH
    margin, gap = 0.12, 0.14
    label_h = 0.0 if args.no_labels else 0.22
    cap_h = 0.20 if args.captions else 0.0
    title_h = 0.30 if args.title else 0.0
    figcap_h = 0.26 if args.caption else 0.0
    cell_w = (W - 2 * margin - (cols - 1) * gap) / cols
    if cell_w <= 0:
        sys.exit("figure_panels: --width-mm is too small for this many columns")

    heights, rowspan = [], []
    for r in range(rows):
        panels = range(r * cols, min(n, (r + 1) * cols))
        h = max(cell_w * sizes[i][1] / sizes[i][0] for i in panels)
        heights.append(h)
        rowspan.append(list(panels))
    H = (2 * margin + sum(heights) + (rows - 1) * gap + rows * (label_h + cap_h)
         + title_h + figcap_h)

    fig = plt.figure(figsize=(W, H))
    if args.background != "none":
        fig.patch.set_facecolor(args.background)

    y = H - margin - title_h
    if args.title:
        fig.text(0.5, 1 - (margin + title_h * 0.45) / H, args.title, ha="center", va="center",
                 fontsize=11, fontweight="bold")

    soft = []
    for r in range(rows):
        y -= label_h
        for c, i in enumerate(rowspan[r]):
            x = margin + c * (cell_w + gap)
            ph = cell_w * sizes[i][1] / sizes[i][0]
            ax = fig.add_axes([x / W, (y - ph) / H, cell_w / W, ph / H])
            ax.imshow(images[i])
            ax.set_axis_off()
            if labels[i]:
                fig.text(x / W, (y + 0.03) / H, labels[i], ha="left", va="bottom",
                         fontsize=12, fontweight="bold")
            if captions[i]:
                # On the row's baseline, not under each panel: captions in a row have to line
                # up with one another, or the shorter panel's caption floats.
                fig.text((x + cell_w / 2) / W, (y - heights[r] - cap_h * 0.5) / H, captions[i],
                         ha="center", va="center", fontsize=8)
            drawn_px = cell_w * args.dpi
            if sizes[i][0] < drawn_px * 0.9:
                soft.append((args.panels[i], sizes[i][0], int(round(drawn_px))))
        y -= heights[r] + cap_h + gap

    if args.caption:
        fig.text(0.5, (margin + figcap_h * 0.4) / H, args.caption, ha="center", va="center",
                 fontsize=8, wrap=True)

    out = os.path.abspath(args.out)
    fig.savefig(out, dpi=args.dpi,
                facecolor="none" if args.background == "none" else fig.get_facecolor(),
                transparent=args.background == "none")
    plt.close(fig)

    print(f"{n} panel(s) in {rows} row(s) x {cols} column(s), {args.width_mm:g} mm wide at "
          f"{args.dpi} dpi")
    for i, path in enumerate(args.panels):
        lab = labels[i] or "-"
        print(f"  {lab}  {os.path.basename(path)}  {sizes[i][0]}x{sizes[i][1]} px")
    for path, have, want in soft:
        print(f"  SOFT: {os.path.basename(path)} is {have} px wide and is drawn {want} px wide; "
              f"it will look soft in print. Remake it larger rather than enlarging it here")
    print(f"{out}  ({int(round(W * args.dpi))}x{int(round(H * args.dpi))} px)")


if __name__ == "__main__":
    main()
