#!/usr/bin/env python3
"""
Assertions for a run with csrnatss as the TSS caller (program/homer/tss/program).

Usage:
    python tests/e2e/check_csrnatss.py default   <outdir>
    python tests/e2e/check_csrnatss.py sensitive <outdir>

Checks that csrnatss, not HOMER, made the calls, from the command line it records in each
stats.txt, and that the tag directories stayed gzipped (csrnatss reads them as they are).
With the sensitive tier, the csRNA tables carry a Tier column, the summits carry the tier
of each call, and stats.txt reports the sensitive clusters.
"""

import glob
import os
import sys


def fail(msg):
    print(f"  FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def ok(msg):
    print(f"  ok  {msg}")


def main(mode, outdir):
    stats = sorted(glob.glob(os.path.join(outdir, "tss", "*.stats.txt")))
    if not stats:
        fail(f"no stats.txt under {outdir}/tss")
    for path in stats:
        first = open(path).readline()
        if not first.startswith("cmd = ") or " call " not in first or "csrnatss" not in first:
            fail(f"{os.path.basename(path)} was not written by csrnatss call: {first.strip()}")
    ok(f"all {len(stats)} TSS calls made by csrnatss")
    for path in stats:
        if "_input" in os.path.basename(path) and "Read filters" in open(path).read():
            fail(f"{os.path.basename(path)}: input libraries should be called without read filters")
    ok("input libraries called without the read filters")
    if glob.glob(os.path.join(outdir, "tagdir", "*", "*.tags.tsv")):
        fail("plain tag files found; the tag directories should have stayed gzipped")
    ok("tag directories stayed gzipped")

    cs_tables = sorted(glob.glob(os.path.join(outdir, "tss", "*_csrna*.tss.txt")))
    summits = sorted(glob.glob(os.path.join(outdir, "bed", "*_csrna*.tss.summits.txt")))
    if not cs_tables or len(summits) != len(cs_tables):
        fail(f"{len(cs_tables)} csRNA tss.txt but {len(summits)} summit files")
    tiers = set()
    for path in summits:
        for line in open(path):
            fields = line.rstrip("\n").split("\t")
            if len(fields) != 4:
                fail(f"{os.path.basename(path)}: expected 4 columns, got {line!r}")
            tiers.add(fields[3])
    header = open(cs_tables[0]).readline().rstrip("\n").split("\t")
    text = open(stats[0]).read()
    if mode == "sensitive":
        if header[-1] != "Tier":
            fail(f"{os.path.basename(cs_tables[0])} has no Tier column")
        if "sensitive" not in tiers or "core" not in tiers:
            fail(f"summits should hold core and sensitive calls, found {sorted(tiers)}")
        if "Sensitive TSS clusters:" not in text:
            fail("stats.txt does not report the sensitive clusters")
        ok("Tier column, core and sensitive summits, sensitive clusters reported")
    else:
        if "Tier" in header:
            fail("Tier column without the sensitive tier")
        if tiers != {"core"}:
            fail(f"every call should be core, found {sorted(tiers)}")
        ok("every call is core")


if __name__ == "__main__":
    if len(sys.argv) != 3 or sys.argv[1] not in ("default", "sensitive"):
        print(__doc__, file=sys.stderr)
        sys.exit(2)
    main(sys.argv[1], sys.argv[2])
