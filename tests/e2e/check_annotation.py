#!/usr/bin/env python3
"""
Check the annotation of the final TSSs (rules tss_shape and annotate_tss).

    python tests/e2e/check_annotation.py <e2e output dir>

Every final TSS and every TSS region must be annotated, and every TSS appear in the
cross-library thick BEDs and the entropy tables; every csRNA library must have its per-library thick BEDs; the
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
    # GeneID is the gene of the nearest feature, from the GTF's transcript-to-gene map:
    # present wherever a feature is, and never a transcript ID when the gene is known
    no_gene = [r["TSS"] for r in anno if r["FeatureID"] != "NA" and r["GeneID"] == "NA"]
    if no_gene:
        fail(f"{len(no_gene)} TSSs have a FeatureID but no GeneID, e.g. {no_gene[:3]}")
    if not any(r["GeneID"] != r["FeatureID"] for r in anno if r["FeatureID"] != "NA"):
        fail("GeneID always equals FeatureID; the transcript-to-gene map was not applied")
    ok("every annotated TSS has the gene of its nearest feature")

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
        bed = rows(os.path.join(anno_dir, f"tss.regions.thick_{t}.bed"))
        if not bed or len(bed) > len(regions) or not {l.split("\t")[3] for l in bed} <= set(regions):
            fail(f"tss.regions.thick_{t}.bed does not match tss.regions.bed")
    for lib in libraries:
        for q in ("q1_q9", "q2_q8", "q5"):
            path = os.path.join(anno_dir, "bed_thick", f"{lib}.regions.thick_{q}.bed")
            if not os.path.exists(path):
                fail(f"missing {path}")
    ok(f"region thick BEDs written for {len(regions)} regions")

    with open(os.path.join(anno_dir, "tss.regions.anno.txt")) as fh:
        ranno = list(csv.DictReader(fh, delimiter="\t"))
    if sorted(r["Region"] for r in ranno) != sorted(regions):
        fail(f"tss.regions.anno.txt has {len(ranno)} regions, tss.regions.bed {len(regions)}")
    members = rows(os.path.join(outdir, "tss.regions.members.txt"), header=True)
    if sum(int(r["NTSS"]) for r in ranno) != len(members):
        fail("NTSS in tss.regions.anno.txt does not add up to the region members")
    if not {r["TSSTypeCoding"] for r in ranno} <= {"pcTSS", "ncTSS", "teTSS"}:
        fail("unexpected region classes")
    if any(not r["TSSClasses"] for r in ranno):
        fail("a region has no member TSS classes")
    if any(r["TopTSSClass"] not in r["TSSClasses"].split(",") for r in ranno):
        fail("a region's TopTSSClass is not among its member TSS classes")
    ok(f"all {len(regions)} TSS regions annotated")
    if os.path.exists(os.path.join(anno_dir, "regions")):
        fail("annotation/regions/ still exists; region annotation belongs in annotation/")

    for f in ("bidir.ncTSS.bed", "bidir.filt.minimal.bed", "bidir.filt.minimal_strict.bed"):
        if not os.path.exists(os.path.join(anno_dir, f)):
            fail(f"missing annotation/{f}")
    ok("bidirectional BEDs written")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        print(__doc__, file=sys.stderr)
        sys.exit(2)
    main(sys.argv[1])
