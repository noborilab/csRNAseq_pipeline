#!/usr/bin/env python3
"""
Check the TSS regions (rule tss_regions).

    python tests/e2e/check_regions.py <e2e output dir>

Every final TSS belongs to exactly one region on its strand that contains it. Within a
region, neighbouring summits lie within filtering/tss_region_summit_distance (250 by
default), and a region holding more than one TSS is at most filtering/tss_region_max_width
(750) wide. Neighbouring regions whose summits are that close were split for a reason:
the gene or location changes between them (when annotation ran), or together with the
regions they chain to they would exceed the width cap. Each region's raw counts are the
sums of its TSSs'.
"""

import csv
import os
import sys

DISTANCE = 250
MAX_WIDTH = 750


def consensus_path(outdir: str, name: str) -> str:
    """A file of the consensus folder, which lives in intermediate_dir: a subfolder of the
    results in the main e2e run, the results folder itself in the others."""
    for base in (os.path.join(outdir, "intermediate"), outdir):
        path = os.path.join(base, "consensus", name)
        if os.path.exists(path):
            return path
    return os.path.join(outdir, "consensus", name)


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
    with open(consensus_path(outdir, "tss.consensus.summits.txt")) as fh:
        summit = {r["TSS"]: int(r["Summit"]) for r in csv.DictReader(fh, delimiter="\t")}
    anno_path = os.path.join(outdir, "annotation", "tss.final.anno.txt")
    key = {}
    if os.path.exists(anno_path):
        with open(anno_path) as fh:
            key = {r["TSS"]: (r["GeneID"], r["TSSTypeLocation"])
                   for r in csv.DictReader(fh, delimiter="\t")}
    of = {}
    for m in members:
        of.setdefault(m["Region"], []).append(m["TSS"])
    info = []
    for name, ids in of.items():
        ids.sort(key=lambda t: summit[t])
        c, s, e, st = regions[name]
        sm = [summit[t] for t in ids]
        if any(b - a > DISTANCE for a, b in zip(sm, sm[1:])):
            fail(f"{name} joins summits more than {DISTANCE} bp apart")
        if len(ids) > 1 and e - s > MAX_WIDTH:
            fail(f"{name} holds {len(ids)} TSSs over {e - s} bp, wider than {MAX_WIDTH}")
        info.append((c, st, sm[0], sm[-1], s, e, key.get(ids[0]), key.get(ids[-1])))
    info.sort()
    # Runs of neighbouring regions that chaining alone would have joined: summits close,
    # and no change of gene or location between them. Only the width cap can have cut such
    # a run, so it must be wider than the cap.
    run = [info[0]]
    def check_run(run):
        if len(run) > 1:
            span = max(r[5] for r in run) - min(r[4] for r in run)
            if span <= MAX_WIDTH:
                fail(f"regions {[(r[0], r[4], r[5]) for r in run]} were split for no reason")
    for prev, cur in zip(info, info[1:]):
        if (prev[:2] == cur[:2] and cur[2] - prev[3] <= DISTANCE
                and prev[7] == cur[6]):
            run.append(cur)
        else:
            check_run(run)
            run = [cur]
    check_run(run)
    ok(f"{len(tss)} TSSs in {len(regions)} regions, chained within {DISTANCE} bp and "
       f"at most {MAX_WIDTH} bp wide" + (", split by gene and location" if key else ""))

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
