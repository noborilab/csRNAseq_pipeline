#!/usr/bin/env python3
"""
Check the TSS regions (rule tss_regions).

    python tests/e2e/check_regions.py <e2e output dir>

Every final TSS belongs to exactly one region on its strand that contains it; regions on
a strand are more than the gap apart (filtering/tss_region_gap, 100 by default); and each
region's raw counts are the sums of its TSSs'.
"""

import csv
import os
import sys

GAP = 100


def fail(msg):
    print(f"  FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def ok(msg):
    print(f"  ok  {msg}")


def bed(path):
    out = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if len(f) >= 6 and not line.startswith(("#", "track")):
            out[f[3]] = (f[0], int(f[1]), int(f[2]), f[5])
    return out


def table(path, key):
    with open(path) as fh:
        return {r[key]: r for r in csv.DictReader(fh, delimiter="\t")}


def main(outdir):
    tss = bed(os.path.join(outdir, "tss.final.bed"))
    regions = bed(os.path.join(outdir, "tss.regions.bed"))
    with open(os.path.join(outdir, "tss.regions.members.txt")) as fh:
        members = list(csv.DictReader(fh, delimiter="\t"))
    if sorted(m["TSS"] for m in members) != sorted(tss):
        fail("tss.regions.members.txt does not list every final TSS exactly once")
    for m in members:
        c, s, e, st = tss[m["TSS"]]
        rc, rs, re_, rst = regions[m["Region"]]
        if (c, st) != (rc, rst) or s < rs or e > re_:
            fail(f"{m['TSS']} lies outside its region {m['Region']}")
    by_strand = {}
    for c, s, e, st in regions.values():
        by_strand.setdefault((c, st), []).append((s, e))
    for ivs in by_strand.values():
        ivs.sort()
        for a, b in zip(ivs, ivs[1:]):
            if b[0] - a[1] <= GAP:
                fail(f"regions {a} and {b} are within {GAP} bp")
    ok(f"{len(tss)} TSSs in {len(regions)} regions, more than {GAP} bp apart")

    raw = table(os.path.join(outdir, "tss.final.raw.txt"), "TSS")
    rraw = table(os.path.join(outdir, "tss.regions.raw.txt"), "Region")
    libs = [k for k in next(iter(raw.values())) if k != "TSS"]
    sums = {}
    for m in members:
        for lib in libs:
            sums[(m["Region"], lib)] = sums.get((m["Region"], lib), 0.0) + float(raw[m["TSS"]][lib])
    for (region, lib), v in sums.items():
        if abs(float(rraw[region][lib]) - v) > 1e-6 * max(1.0, v):
            fail(f"{region} {lib}: {rraw[region][lib]} is not the sum of its TSSs ({v})")
    ok("region counts are the sums of their TSSs' counts")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print(__doc__, file=sys.stderr)
        sys.exit(2)
    main(sys.argv[1])
