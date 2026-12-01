#!/usr/bin/env python3
"""
Check the annotation of the final TSSs (rules tss_shape and annotate_tss).

    python tests/e2e/check_annotation.py <e2e output dir>

Every final TSS must be annotated and appear in the cross-library thick BEDs and the
entropy tables; every csRNA library must have its per-library thick BEDs; the
bidirectional BEDs must exist (they may be empty on a small genome).
"""

import csv
import os
import sys


def fail(msg):
    print(f"  FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def ok(msg):
    print(f"  ok  {msg}")


def rows(path, header=False):
    if not os.path.exists(path):
        fail(f"missing {path}")
    with open(path) as fh:
        lines = [l for l in fh if l.strip()]
    return lines[1:] if header else lines


def main(outdir):
    anno_dir = os.path.join(outdir, "annotation")
    final = [l.split("\t")[3] for l in rows(os.path.join(outdir, "tss.final.bed"))]
    if not final:
        fail("tss.final.bed is empty")

    with open(os.path.join(anno_dir, "tss.final.anno.txt")) as fh:
        anno = list(csv.DictReader(fh, delimiter="\t"))
    if sorted(r["TSS"] for r in anno) != sorted(final):
        fail(f"tss.final.anno.txt has {len(anno)} TSSs, tss.final.bed {len(final)}")
    classes = {r["TSSTypeCoding"] for r in anno}
    if not classes <= {"pcTSS", "ncTSS", "teTSS"}:
        fail(f"unexpected TSS classes {sorted(classes)}")
    ok(f"all {len(final)} final TSSs annotated ({', '.join(sorted(classes))})")

    cpm_header = open(os.path.join(outdir, "tss.final.cpm.txt")).readline().rstrip("\n").split("\t")
    libraries = cpm_header[1:]
    for k in ("shannon", "simpson"):
        table = rows(os.path.join(anno_dir, f"tss.final.{k}.txt"))
        if table[0].rstrip("\n").split("\t") != ["TSS"] + libraries or len(table) != len(final) + 1:
            fail(f"tss.final.{k}.txt is not one row per TSS and one column per library")
    ok(f"entropy and diversity tables cover {len(final)} TSSs in {len(libraries)} libraries")

    for t in ("max", "max.size1", "median", "median.size1"):
        n = len(rows(os.path.join(anno_dir, f"tss.final.thick_{t}.bed")))
        if n == 0 or n > len(final):
            fail(f"tss.final.thick_{t}.bed has {n} rows for {len(final)} TSSs")
    for lib in libraries:
        for q in ("q1_q9", "q2_q8", "q5"):
            path = os.path.join(anno_dir, "bed_thick", f"{lib}.tss.thick_{q}.bed")
            if not os.path.exists(path):
                fail(f"missing {path}")
    ok("cross-library and per-library thick BEDs written")

    regions = [l.split("\t")[3] for l in rows(os.path.join(outdir, "tss.regions.bed"))]
    for t in ("max", "max.size1", "median", "median.size1"):
        bed = rows(os.path.join(anno_dir, "regions", f"tss.regions.thick_{t}.bed"))
        if not bed or len(bed) > len(regions) or not {l.split("\t")[3] for l in bed} <= set(regions):
            fail(f"regions/tss.regions.thick_{t}.bed does not match tss.regions.bed")
    for lib in libraries:
        for q in ("q1_q9", "q2_q8", "q5"):
            path = os.path.join(anno_dir, "regions", "bed_thick", f"{lib}.regions.thick_{q}.bed")
            if not os.path.exists(path):
                fail(f"missing {path}")
    ok(f"region thick BEDs written for {len(regions)} regions")

    for f in ("bidir.ncTSS.bed", "bidir.filt.minimal.bed", "bidir.filt.minimal_strict.bed"):
        if not os.path.exists(os.path.join(anno_dir, f)):
            fail(f"missing annotation/{f}")
    ok("bidirectional BEDs written")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print(__doc__, file=sys.stderr)
        sys.exit(2)
    main(sys.argv[1])
