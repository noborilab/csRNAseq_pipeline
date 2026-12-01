#!/usr/bin/env python3
"""
Assertions for csRNA libraries run without a matched input (the input_control column).

Usage:
    python tests/e2e/check_input_control.py mixed       <outdir>
    python tests/e2e/check_input_control.py no-inputs   <outdir>
    python tests/e2e/check_input_control.py signal-only <outdir>

The three modes match the sample sheets in tests/data/input_control/. The mixed sheet
pairs condA_csrna1 and condA_csrna2 with their inputs, calls condB_csrna1 without one
(none) and processes condC_csrna1, which reuses condB's reads, without calling it
(skip_calling). The no-inputs sheet has only unpaired csRNA libraries, and the
signal-only sheet only skip_calling ones.
"""

import csv
import os
import sys

# Columns computed against the paired input, which have nothing to be computed from for
# an unpaired library. PhosEfficiency and miRNADepletion also need the tRNA and miRNA
# annotations, which the test config sets.
INPUT_DERIVED = ("csEnrichment", "sDepletion", "PhosEfficiency", "miRNADepletion")


def fail(msg):
    print(f"  FAIL: {msg}", file=sys.stderr)
    sys.exit(1)


def ok(msg):
    print(f"  ok  {msg}")


def read_table(path):
    with open(path) as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def by_sample(outdir, rel):
    return {r["Sample"]: r for r in read_table(os.path.join(outdir, rel))}


def exists(outdir, rel):
    return os.path.exists(os.path.join(outdir, rel))


def assert_calls_without_input(outdir, sample):
    """HOMER was run without -i: it reports csRNAinput as na on every cluster."""
    rows = read_table(os.path.join(outdir, "tss", sample + ".tss.txt"))
    if not rows:
        fail(f"{sample}: no TSSs called, so the no-input call cannot be checked")
    col = "csRNAinput"
    if col not in rows[0]:
        fail(f"{sample}: tss.txt has no {col} column")
    if any(r[col] != "na" for r in rows):
        fail(f"{sample}: {col} is not na, so HOMER was given an input")
    ok(f"{sample}: {len(rows)} TSSs called without an input")


def assert_not_called(outdir, sample):
    stray = [rel for rel in (f"tss/{sample}.tss.txt", f"tss/{sample}.stats.txt",
                             f"bed/{sample}.tss.bed") if exists(outdir, rel)]
    if stray:
        fail(f"{sample} is skip_calling but has TSS outputs: {stray}")
    ok(f"{sample}: no TSS outputs")


def assert_unpaired_qc(outdir, samples, control):
    """Input-derived columns NA, enrichment check skipped rather than failed."""
    for rel in ("qc/qc_initial_cs.txt", "qc_final_cs.txt"):
        rows = by_sample(outdir, rel)
        for s in samples:
            r = rows.get(s)
            if r is None:
                fail(f"{rel}: no row for {s}")
            if r["InputControl"] != control:
                fail(f"{rel}: {s} InputControl is {r['InputControl']!r}, expected {control!r}")
            for col in INPUT_DERIVED + ("Log2FoldThreshold",):
                if r.get(col) != "NA":
                    fail(f"{rel}: {s} {col} is {r.get(col)!r}, expected NA")
            for threshold in ("Log2FoldThreshold", "sDepletion"):
                if threshold in r["StatusReason"].split(","):
                    fail(f"{rel}: {s} failed the {threshold} threshold it should have skipped")
        ok(f"{rel}: {', '.join(samples)} have NA input-derived columns and no "
           "enrichment-check failure")


def assert_matched_qc(outdir, samples):
    for rel in ("qc/qc_initial_cs.txt", "qc_final_cs.txt"):
        rows = by_sample(outdir, rel)
        for s in samples:
            r = rows[s]
            if r["InputControl"] != "matched":
                fail(f"{rel}: {s} InputControl is {r['InputControl']!r}")
            if r["csEnrichment"] in ("", "NA") or r["Log2FoldThreshold"] in ("", "NA"):
                fail(f"{rel}: paired library {s} lost its input-derived numbers")
        ok(f"{rel}: paired libraries keep csEnrichment and Log2FoldThreshold")


def assert_final_outputs(outdir, cs_samples):
    if not read_table(os.path.join(outdir, "tss.final.raw.txt")):
        fail("tss.final.raw.txt is empty")
    header = read_table(os.path.join(outdir, "tss.final.raw.txt"))[0].keys()
    missing = [s for s in cs_samples if s not in header]
    if missing:
        fail(f"tss.final.raw.txt is missing libraries {missing}")
    nf = {r["sample"] for r in read_table(os.path.join(outdir, "norm_factors.txt"))}
    if nf != set(cs_samples):
        fail(f"norm_factors.txt has {sorted(nf)}, expected {sorted(cs_samples)}")
    for s in cs_samples:
        for strand in ("pos", "neg"):
            if not exists(outdir, f"bw/{s}.rpm.{strand}.bw"):
                fail(f"missing bigWig for {s} ({strand})")
    ok(f"final counts, normalisation factors and bigWigs cover {', '.join(cs_samples)}")


def mixed(outdir):
    assert_calls_without_input(outdir, "condB_csrna1")
    assert_not_called(outdir, "condC_csrna1")
    assert_matched_qc(outdir, ["condA_csrna1", "condA_csrna2"])
    assert_unpaired_qc(outdir, ["condB_csrna1"], "none")
    assert_unpaired_qc(outdir, ["condC_csrna1"], "skip_calling")
    assert_final_outputs(outdir, ["condA_csrna1", "condA_csrna2", "condB_csrna1",
                                  "condC_csrna1"])


def no_inputs(outdir):
    cs = ["condA_csrna1", "condA_csrna2", "condB_csrna1"]
    for s in cs:
        assert_calls_without_input(outdir, s)
    assert_unpaired_qc(outdir, cs, "none")
    for rel in ("qc/stats_initial_in.txt", "qc/qc_initial_in.txt", "qc_final_in.txt"):
        if read_table(os.path.join(outdir, rel)):
            fail(f"{rel} has rows in a run with no input libraries")
    ok("input-side QC tables are empty")
    assert_final_outputs(outdir, cs)


def signal_only(outdir):
    cs = ["condA_csrna1", "condB_csrna1"]
    for s in cs:
        assert_not_called(outdir, s)
        for rel in (f"tagdir/{s}/tagInfo.txt",
                    f"bedgraph/{s}.raw.pos.bedGraph.gz",
                    f"bedgraph/{s}.raw.neg.bedGraph.gz"):
            if not exists(outdir, rel):
                fail(f"missing {rel}")
    stats = by_sample(outdir, "qc/stats_initial_cs.txt")
    if set(stats) != set(cs):
        fail(f"stats_initial_cs.txt has {sorted(stats)}, expected {sorted(cs)}")
    ok("tag directories, raw bedGraphs and read-flow statistics exist")
    stray = [rel for rel in ("tss.consensus.bed", "tss.final.bed", "qc/qc_initial_cs.txt",
                             "qc_final_cs.txt", "norm_factors.txt")
             if exists(outdir, rel)]
    if stray:
        fail(f"a signal-only run built downstream outputs: {stray}")
    if not exists(outdir, "run_info.txt"):
        fail("missing run_info.txt")
    ok("nothing downstream of TSS calling was built, and run_info.txt was written")


if __name__ == "__main__":
    modes = {"mixed": mixed, "no-inputs": no_inputs, "signal-only": signal_only}
    if len(sys.argv) != 3 or sys.argv[1] not in modes:
        sys.exit(f"Usage: {sys.argv[0]} {{{'|'.join(modes)}}} <outdir>")
    print(f"Checking {sys.argv[1]} outputs in: {sys.argv[2]}")
    modes[sys.argv[1]](sys.argv[2])
    print("\nAll assertions passed.")
