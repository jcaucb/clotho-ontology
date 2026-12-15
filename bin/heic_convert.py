#!/usr/bin/env python3
"""Turn an iPhone's HEIC photos into PNG or JPEG the rest of the toolkit can read.

DIY on macOS's own `sips`, which ships with the operating system: nothing is installed and no
upstream code is copied. The HEIC decoders on PyPI were all ruled out on their licences -- see
sharables/image/heic-convert.json and the 2026-12-15 wrap record.

    heic_convert.py <file.heic|directory>... --out-dir <dir> [--format png|jpeg]
                    [--max-edge N] [--rotate DEGREES] [--quality N] [--overwrite]

A directory is searched one level deep for .heic and .HEIC, so a whole checkpoint folder of a
student's photos converts in one command. Each photo is written under --out-dir with the same
stem and the new extension.

ORIENTATION IS ONLY AS GOOD AS THE FILE. sips applies the EXIF orientation tag where the photo
carries one; a photo with no tag comes out exactly as stored, which may be on its side. Each
line of output says whether the photo carried a tag, because "upright" is not something this
can promise. --rotate turns a photo by a quarter turn when you have looked at it and it needs
one.

This needs macOS. `sips` is the only decoder here, and on a machine without it the command
REFUSES and says so, rather than reporting the photos as unreadable.
"""
import argparse
import os
import shutil
import subprocess
import sys

SUFFIXES = (".heic", ".heif")
FORMATS = {"png": "png", "jpeg": "jpg", "jpg": "jpg"}


def sips_or_refuse():
    found = shutil.which("sips")
    if not found:
        sys.exit(
            "REFUSING: no `sips` on this machine. This capability decodes HEIC with macOS's\n"
            "own sips and nothing else, so it runs on macOS only. The photos were NOT read and\n"
            "this is not a statement about them. On Linux, libheif's heif-convert does the same\n"
            "job (LGPL, which is why it is not wrapped here)."
        )
    return found


def properties(sips, path):
    """What sips knows about the file: {} when it cannot open it at all."""
    out = subprocess.run(
        [sips, "-g", "format", "-g", "pixelWidth", "-g", "pixelHeight",
         "-g", "orientation", path],
        capture_output=True, text=True,
    )
    if out.returncode != 0:
        return {}
    facts = {}
    for line in out.stdout.splitlines()[1:]:
        if ":" in line:
            key, value = line.split(":", 1)
            facts[key.strip()] = value.strip()
    return facts


def inputs(paths):
    found = []
    for path in paths:
        if os.path.isdir(path):
            for name in sorted(os.listdir(path)):
                if name.lower().endswith(SUFFIXES):
                    found.append(os.path.join(path, name))
        elif os.path.isfile(path):
            found.append(path)
        else:
            sys.exit(f"no such file or directory: {path}")
    return found


def main():
    p = argparse.ArgumentParser(
        description="Convert iPhone HEIC photos to PNG or JPEG, keeping their orientation.")
    p.add_argument("paths", nargs="+", help="HEIC files, or directories holding them")
    p.add_argument("--out-dir", required=True, help="where to write (created if absent)")
    p.add_argument("--format", default="png", choices=sorted(FORMATS),
                   help="png (lossless, the default) or jpeg")
    p.add_argument("--max-edge", type=int,
                   help="shrink so the longest edge is at most this many pixels")
    p.add_argument("--rotate", type=int, choices=[90, 180, 270],
                   help="turn every photo clockwise by this many degrees, for photos that "
                        "carry no orientation tag and were taken on their side")
    p.add_argument("--quality", type=int, default=90,
                   help="JPEG quality 1-100, ignored for PNG (default 90)")
    p.add_argument("--overwrite", action="store_true",
                   help="write over an output that is already there")
    args = p.parse_args()

    sips = sips_or_refuse()
    files = inputs(args.paths)
    if not files:
        print("no HEIC photos found", file=sys.stderr)
        return 0

    os.makedirs(args.out_dir, exist_ok=True)
    suffix = FORMATS[args.format]
    written, skipped, failed = 0, 0, 0

    for path in files:
        facts = properties(sips, path)
        stem = os.path.splitext(os.path.basename(path))[0]
        out = os.path.join(args.out_dir, f"{stem}.{suffix}")

        if os.path.exists(out) and not args.overwrite:
            print(f"{os.path.basename(path)}: {out} is already there, left alone "
                  "(--overwrite to replace)")
            skipped += 1
            continue

        command = [sips, "-s", "format", "png" if suffix == "png" else "jpeg"]
        if suffix == "jpg":
            command += ["-s", "formatOptions", str(args.quality)]
        if args.max_edge:
            command += ["-Z", str(args.max_edge)]
        if args.rotate:
            command += ["-r", str(args.rotate)]
        command += [path, "--out", out]

        result = subprocess.run(command, capture_output=True, text=True)
        if result.returncode != 0 or not os.path.exists(out):
            message = (result.stderr or result.stdout).strip().splitlines()
            print(f"{os.path.basename(path)}: COULD NOT CONVERT -- "
                  f"{message[-1] if message else 'sips gave no reason'}")
            failed += 1
            continue

        after = properties(sips, out)
        was = f"{facts.get('pixelWidth', '?')}x{facts.get('pixelHeight', '?')}"
        now = f"{after.get('pixelWidth', '?')}x{after.get('pixelHeight', '?')}"
        shape = was if was == now else f"{was} -> {now}"
        size = os.path.getsize(out)
        tag = facts.get("orientation", "<nil>")
        turned = (f", turned {args.rotate} degrees" if args.rotate else "")
        marked = ("no orientation tag, so written as stored"
                  if tag in ("<nil>", "", "1") else f"orientation tag {tag} applied")
        print(f"{os.path.basename(path)}: {facts.get('format', 'unknown')} {shape}, "
              f"{marked}{turned}, {size // 1024} KiB written to {out}")
        written += 1

    print(f"{written} converted, {skipped} already there, {failed} could not be read")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
