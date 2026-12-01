#!/usr/bin/env python3
"""
Check the QC plots (rule qc_plots).

    python tests/e2e/check_qc_plots.py <e2e output dir> [--expect-drawn <panel>...]

index.html must show every panel's PNG, the PDFs must exist, and no panel may have
failed (a panel may be skipped when the run lacks its data, such as a GTF). Panels named
with --expect-drawn (PNG names without the library prefix, e.g. metaplot) must have been
drawn for every library.
"""

import argparse
import csv
import os
import sys


def fail(msg):
    print(f"  FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def ok(msg):
    print(f"  ok  {msg}")


def main(outdir, expect_drawn):
    plots = os.path.join(outdir, "qc", "plots")
    html = open(os.path.join(plots, "index.html")).read()
    with open(os.path.join(plots, "panels.tsv")) as fh:
        panels = list(csv.DictReader(fh, delimiter="\t"))
    if not panels:
        fail("no panels")
    for p in panels:
        png = os.path.join(plots, p["png"])
        if not os.path.getsize(png):
            fail(f"{p['png']} is empty")
        if f'src="{p["png"]}"' not in html:
            fail(f"index.html does not show {p['png']}")
        if p["status"] == "failed":
            fail(f"{p['png']} failed: {p['reason']}")
    for f in ["summary.pdf"] + [s + ".pdf" for s in {p["section"] for p in panels} if s != "Summary"]:
        if not os.path.getsize(os.path.join(plots, f)):
            fail(f"{f} is empty")
    drawn = sum(p["status"] == "drawn" for p in panels)
    ok(f"{len(panels)} panels on index.html ({drawn} drawn, {len(panels) - drawn} skipped), none failed")
    for name in expect_drawn:
        hits = [p for p in panels if p["png"].endswith(f"_{name}.png")]
        if not hits or any(p["status"] != "drawn" for p in hits):
            fail(f"{name} not drawn for every library: {[(p['png'], p['reason']) for p in hits]}")
    if expect_drawn:
        ok(f"drawn for every library: {', '.join(expect_drawn)}")


if __name__ == "__main__":
    a = argparse.ArgumentParser()
    a.add_argument("outdir")
    a.add_argument("--expect-drawn", nargs="*", default=[])
    args = a.parse_args()
    main(args.outdir, args.expect_drawn)
