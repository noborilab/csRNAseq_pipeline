#!/usr/bin/env bash
# ──────────────────────────────────────────────────────────────────────────────
# csRNA-seq pipeline test runner
#
# Usage:
#   ./tests/run_tests.sh [schema|validate|unit|e2e|all] [-k]
#
# Subcommands:
#   schema    Schema validation tests (snakemake + pandas required; fast)
#   validate  Snakemake --lint and -n dry-run (fast)
#   unit      R-script unit tests via mini Snakefiles (requires R + edgeR + rtracklayer)
#   e2e       Full end-to-end pipeline run (requires all pipeline tools)
#   input-control  End-to-end runs of libraries without a matched input
#   csrnatss  End-to-end with csrnatss as the TSS caller, with and without its sensitive tier
#   star      End-to-end with STAR alignment
#   bowtie2   End-to-end with bowtie2 alignment
#   bwa-mem   End-to-end with bwa-mem alignment
#   hisat2    End-to-end with hisat2 alignment
#   all       Run all in order, cheapest first (default)
#
# Options:
#   -k        Keep going on failure (default: stop at first failure)
#
# Run from the repository root:
#   ./tests/run_tests.sh all
# ──────────────────────────────────────────────────────────────────────────────
set -euo pipefail
REPO_ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$REPO_ROOT"

KEEP_GOING=0
CMD="${1:-all}"
shift || true
for arg in "$@"; do
    [[ "$arg" == "-k" ]] && KEEP_GOING=1
done

PASS=0
FAIL=0
FAILED_TESTS=()

run_step() {
    local name="$1"
    shift
    echo ""
    echo "══════════════════════════════════════════════"
    echo "  $name"
    echo "══════════════════════════════════════════════"
    if "$@"; then
        echo "  → PASSED"
        PASS=$((PASS + 1))
    else
        echo "  → FAILED" >&2
        FAIL=$((FAIL + 1))
        FAILED_TESTS+=("$name")
        if [[ $KEEP_GOING -eq 0 ]]; then
            exit 1
        fi
    fi
}

# Helper: generate a temp config YAML with runtime paths substituted.
# Prints the path to the temp file; caller removes it.
make_cfg() {
    python tests/scripts/make_test_config.py "$@"
}

# ── schema ────────────────────────────────────────────────────────────────────
run_schema() {
    python -m pytest tests/schema/test_schemas.py -v --tb=short
}

# ── validate ──────────────────────────────────────────────────────────────────
run_validate() {
    local tmp cfg
    tmp=$(mktemp -d)
    cfg=$(make_cfg "$tmp" "$tmp" "$tmp/index/genome.fa")
    trap "rm -rf $tmp $cfg" EXIT

    echo "Running snakemake --lint (style warnings are informational, not fatal) ..."
    snakemake --lint \
        --cores 3 \
        -s workflow/Snakefile \
        --configfile "$cfg" \
        --quiet 2>&1 || true

    echo ""
    echo "Running snakemake -n (dry-run) ..."
    local dry_out
    dry_out=$(snakemake -n \
        --cores 3 \
        -s workflow/Snakefile \
        --configfile "$cfg" \
        2>&1)
    echo "$dry_out"

    # Verify all expected rules appear in the dry-run output
    local expected_rules=(
        trim align make_tagdir find_tss_initial make_raw_bedgraph
        gather_stats merge_initial_tss
        quantify_initial_cs_tss quantify_initial_in_tss qc_initial_tss
        tss_summits collect_consensus_tss quantify_final_tss tss_regions qc_plots
        qc_plots_library collapse_reads
        tss_size_composition_library tss_size_composition
        normalize_tss_quantification run_info
        quantify_final_in_tss qc_final_tss generate_normalized_bw
        qc_five_prime qc_complexity
    )
    local missing=()
    for rule in "${expected_rules[@]}"; do
        if ! grep -qE "^$rule[[:space:]]" <<< "$dry_out"; then
            missing+=("$rule")
        fi
    done
    if [[ ${#missing[@]} -gt 0 ]]; then
        echo "ERROR: these rules were not in dry-run output: ${missing[*]}" >&2
        return 1
    fi
    echo ""
    echo "All ${#expected_rules[@]} expected rules found in dry-run."
}

# ── unit ──────────────────────────────────────────────────────────────────────
run_unit_smk() {
    local rule_name="$1"
    local smk="tests/unit/${rule_name}.smk"
    # Every step records into rc rather than aborting, so a failure in one
    # invocation is still reported when later invocations follow it.
    local rc=0

    echo "--- $rule_name (default params) ---"
    local tmp cfg
    tmp=$(mktemp -d)
    cfg=$(make_cfg "$tmp" "$tmp" "$tmp/index/genome.fa")
    trap "rm -rf $tmp $cfg" EXIT

    snakemake -s "$smk" \
        --configfile "$cfg" \
        --config "test_outdir=$tmp" \
        --cores 1 \
        --quiet 2>&1 || rc=1
    python tests/e2e/unit_assertions.py "$rule_name" "$tmp" || rc=1

    if [[ "$rule_name" == "normalize" ]]; then
        local tmp2 cfg2
        tmp2=$(mktemp -d)
        cfg2=$(make_cfg "$tmp2" "$tmp2" "$tmp2/index/genome.fa" --min-cpm 1 --min-samples 2)
        trap "rm -rf $tmp2 $cfg2" EXIT
        echo ""
        echo "--- normalize (CPM filter: min_cpm=1, min_samples=2) ---"
        snakemake -s "$smk" \
            --configfile "$cfg2" \
            --config "test_outdir=$tmp2" \
            --cores 1 \
            --quiet 2>&1 || rc=1
        python tests/e2e/unit_assertions.py normalize "$tmp2" --filtered || rc=1

        # Size-composition filter. The fixture is built so TSS_3 is small-RNA
        # dominated in all three libraries and TSS_9 in condB only, so any-library
        # voting drops both and requiring two libraries drops only TSS_3.
        local tmp3 cfg3
        tmp3=$(mktemp -d)
        cfg3=$(make_cfg "$tmp3" "$tmp3" "$tmp3/index/genome.fa" --srna-sizes 21,22,23,24,25)
        trap "rm -rf $tmp3 $cfg3" EXIT
        echo ""
        echo "--- normalize (size filter: srna sizes 21-25, min_samples=1) ---"
        snakemake -s "$smk" \
            --configfile "$cfg3" \
            --config "test_outdir=$tmp3" \
            --cores 1 \
            --quiet 2>&1 || rc=1
        python tests/e2e/unit_assertions.py normalize "$tmp3" --expect-kept 8 || rc=1

        local tmp4 cfg4
        tmp4=$(mktemp -d)
        cfg4=$(make_cfg "$tmp4" "$tmp4" "$tmp4/index/genome.fa" \
            --srna-sizes 21,22,23,24,25 --srna-min-samples 2)
        trap "rm -rf $tmp4 $cfg4" EXIT
        echo ""
        echo "--- normalize (size filter: srna sizes 21-25, min_samples=2) ---"
        snakemake -s "$smk" \
            --configfile "$cfg4" \
            --config "test_outdir=$tmp4" \
            --cores 1 \
            --quiet 2>&1 || rc=1
        python tests/e2e/unit_assertions.py normalize "$tmp4" --expect-kept 9 || rc=1

        # Top-lengths filter. TSS_3 and TSS_7 have only two lengths each in every
        # library, and condB's TSS_9 collapses to one, so any-library voting drops
        # three clusters and requiring two libraries drops two.
        local tmp6 cfg6
        tmp6=$(mktemp -d)
        cfg6=$(make_cfg "$tmp6" "$tmp6" "$tmp6/index/genome.fa" --max-top-sizes-fraction 0.8)
        trap "rm -rf $tmp6 $cfg6" EXIT
        echo ""
        echo "--- normalize (top-lengths filter: n=2, max 0.8, min_samples=1) ---"
        snakemake -s "$smk" \
            --configfile "$cfg6" \
            --config "test_outdir=$tmp6" \
            --cores 1 \
            --quiet 2>&1 || rc=1
        python tests/e2e/unit_assertions.py normalize "$tmp6" --expect-kept 7 || rc=1

        local tmp7 cfg7
        tmp7=$(mktemp -d)
        cfg7=$(make_cfg "$tmp7" "$tmp7" "$tmp7/index/genome.fa" \
            --max-top-sizes-fraction 0.8 --srna-min-samples 2)
        trap "rm -rf $tmp7 $cfg7" EXIT
        echo ""
        echo "--- normalize (top-lengths filter: n=2, max 0.8, min_samples=2) ---"
        snakemake -s "$smk" \
            --configfile "$cfg7" \
            --config "test_outdir=$tmp7" \
            --cores 1 \
            --quiet 2>&1 || rc=1
        python tests/e2e/unit_assertions.py normalize "$tmp7" --expect-kept 8 || rc=1
    fi

    if [[ "$rule_name" == "collect_consensus" ]]; then
        # condB_csrna1 is FAIL in the QC fixture and is the only library seeing TSS_7. The
        # two condA libraries agree on every window, but their summits in TSS_5 lie 100 bp
        # apart, so merging on summits gives 8 TSSs (7 with failed libraries excluded) and
        # the union of windows 7 (6).
        python tests/e2e/unit_assertions.py collect_consensus "$tmp" --expect-clusters 8 || rc=1
        local tmp10 cfg10
        tmp10=$(mktemp -d)
        cfg10=$(make_cfg "$tmp10" "$tmp10" "$tmp10/index/genome.fa" --tss-merge union)
        trap "rm -rf $tmp10 $cfg10" EXIT
        echo ""
        echo "--- collect_consensus (tss_merge union) ---"
        snakemake -s "$smk" \
            --configfile "$cfg10" \
            --config "test_outdir=$tmp10" \
            --cores 1 \
            --quiet 2>&1 || rc=1
        python tests/e2e/unit_assertions.py collect_consensus "$tmp10" --expect-clusters 7 || rc=1
        local tmp9 cfg9
        tmp9=$(mktemp -d)
        cfg9=$(make_cfg "$tmp9" "$tmp9" "$tmp9/index/genome.fa" --exclude-failed)
        trap "rm -rf $tmp9 $cfg9" EXIT
        echo ""
        echo "--- collect_consensus (exclude_failed_from_consensus) ---"
        snakemake -s "$smk" \
            --configfile "$cfg9" \
            --config "test_outdir=$tmp9" \
            --cores 1 \
            --quiet 2>&1 || rc=1
        python tests/e2e/unit_assertions.py collect_consensus "$tmp9" --expect-clusters 7 || rc=1
    fi

    if [[ "$rule_name" == "qc_initial" ]]; then
        # Drop the enrichment floor below the worst fixture threshold (-0.680). Every
        # library then passes, which is what shows the threshold is the configured number
        # rather than a constant, and that the two failures above were its work.
        local tmp11 cfg11
        tmp11=$(mktemp -d)
        cfg11=$(make_cfg "$tmp11" "$tmp11" "$tmp11/index/genome.fa" --min-log2-fold -1)
        trap "rm -rf $tmp11 $cfg11" EXIT
        echo ""
        echo "--- qc_initial (min_log2_fold -1, below every fixture threshold) ---"
        snakemake -s "$smk" \
            --configfile "$cfg11" \
            --config "test_outdir=$tmp11" \
            --cores 1 \
            --quiet 2>&1 || rc=1
        python tests/e2e/unit_assertions.py qc_initial "$tmp11" --expect-status Ok || rc=1

        # And editing a threshold must make Snakemake rerun the rule at all. This is the item
        # most worth a regression test, because the failure mode is silence: while the
        # thresholds reached the script through snakemake@config, no rerun trigger could see
        # them, so a new threshold left the old Status on disk without a word in the log.
        local dry cfg_moved
        echo ""
        echo "--- qc_initial (a changed threshold must trigger a rerun) ---"
        dry=$(snakemake -s "$smk" --configfile "$cfg" \
            --config "test_outdir=$tmp" --cores 1 -n 2>&1) || rc=1
        if grep -q "test_qc_initial_tss" <<< "$dry"; then
            echo "  FAIL: the rule is scheduled to rerun with an unchanged config" >&2
            rc=1
        else
            echo "  ok  unchanged config: nothing to redo"
        fi
        cfg_moved=$(make_cfg "$tmp" "$tmp" "$tmp/index/genome.fa" --min-log2-fold -1)
        dry=$(snakemake -s "$smk" --configfile "$cfg_moved" \
            --config "test_outdir=$tmp" --cores 1 -n 2>&1) || rc=1
        if grep -q "test_qc_initial_tss" <<< "$dry"; then
            echo "  ok  changed threshold: the rule is scheduled to rerun"
        else
            echo "  FAIL: changing qc/min_log2_fold did not schedule a rerun; the threshold is" >&2
            echo "        not reaching the rule as a param" >&2
            rc=1
        fi
        rm -f "$cfg_moved"
    fi

    if [[ "$rule_name" == "qc_final" ]]; then
        # The default run leaves min_cs_frip_final unset, which is the path every existing
        # config takes: the final threshold falls back to the initial one and nothing changes.
        # Both default runs are asserted against the fixture panel by the plain
        # invocation above, which is where the enrichment threshold is checked.

        # Then set the final threshold away from the initial one. The two tables measure csFRiP
        # against different TSS sets, so disagreeing is the point rather than a fault.
        local tmp10 cfg10
        tmp10=$(mktemp -d)
        cfg10=$(make_cfg "$tmp10" "$tmp10" "$tmp10/index/genome.fa" --min-cs-frip-final 0.99)
        trap "rm -rf $tmp10 $cfg10" EXIT
        echo ""
        echo "--- qc_final (min_cs_frip_final 0.99 against an initial threshold of 0.0) ---"
        snakemake -s "$smk" \
            --configfile "$cfg10" \
            --config "test_outdir=$tmp10" \
            --cores 1 \
            --quiet 2>&1 || rc=1
        python tests/e2e/unit_assertions.py qc_final "$tmp10" \
            --expect-status FAIL --expect-reason csFRiP || rc=1
    fi

    if [[ "$rule_name" == "size_composition" ]]; then
        local tmp5 cfg5
        tmp5=$(mktemp -d)
        cfg5=$(make_cfg "$tmp5" "$tmp5" "$tmp5/index/genome.fa" --srna-sizes 21,22,23,24,25)
        trap "rm -rf $tmp5 $cfg5" EXIT
        echo ""
        echo "--- size_composition (srna sizes 21-25) ---"
        snakemake -s "$smk" \
            --configfile "$cfg5" \
            --config "test_outdir=$tmp5" \
            --cores 1 \
            --quiet 2>&1 || rc=1
        python tests/e2e/unit_assertions.py size_composition "$tmp5" --srna-enabled || rc=1

        local tmp8 cfg8
        tmp8=$(mktemp -d)
        cfg8=$(make_cfg "$tmp8" "$tmp8" "$tmp8/index/genome.fa" --max-top-sizes-fraction 0.8)
        trap "rm -rf $tmp8 $cfg8" EXIT
        echo ""
        echo "--- size_composition (top-lengths only, n=2) ---"
        snakemake -s "$smk" \
            --configfile "$cfg8" \
            --config "test_outdir=$tmp8" \
            --cores 1 \
            --quiet 2>&1 || rc=1
        python tests/e2e/unit_assertions.py size_composition "$tmp8" --top-enabled || rc=1
    fi

    return $rc
}

run_unit() {
    run_step "trimming adapter regressions" python tests/scripts/test_trim_adapter.py
    run_step "tag directory organelle exclusion" python tests/scripts/test_tagdir_filter.py
    run_step "stats IO regressions" python tests/scripts/test_stats_io.py
    run_step "TSS summits" python tests/scripts/test_tss_summits.py
    run_step "filter regressions" Rscript tests/scripts/test_filter_regressions.R
    run_step "overlap resolution regressions" Rscript tests/scripts/test_overlap_resolution.R
    run_step "TSS grouping regressions" Rscript tests/scripts/test_tss_grouping.R
    run_step "provenance" python tests/scripts/test_provenance.py
    for rule in normalize size_composition collect_consensus qc_initial qc_final aln_summary; do
        run_step "unit/$rule" run_unit_smk "$rule"
    done
}

# ── e2e ───────────────────────────────────────────────────────────────────────
run_e2e() {
    echo "--- e2e: default params (no-op CPM filter) ---"
    local tmp cfg
    tmp=$(mktemp -d)
    # Intermediates in a folder of their own inside the results, as by default
    cfg=$(make_cfg "$tmp" "$tmp/intermediate" "$tmp/index/genome.fa")
    trap "rm -rf $tmp $cfg" EXIT

    snakemake \
        --cores 4 \
        -s workflow/Snakefile \
        --configfile "$cfg" \
        2>&1
    python tests/e2e/assertions.py "$tmp" --no-annotation
    python tests/e2e/check_regions.py "$tmp"
    python tests/e2e/check_qc_plots.py "$tmp" --expect-drawn lengths initiator nucleotides

    echo ""
    echo "--- e2e: CPM filter (min_cpm=10000, min_samples=3) ---"
    local tmp2 cfg2
    tmp2=$(mktemp -d)
    cfg2=$(make_cfg "$tmp2" "$tmp2" "$tmp2/index/genome.fa" --min-cpm 10000 --min-samples 3)
    trap "rm -rf $tmp2 $cfg2" EXIT

    snakemake \
        --cores 4 \
        -s workflow/Snakefile \
        --configfile "$cfg2" \
        2>&1
    python tests/e2e/assertions.py "$tmp2" --filter-pass

    # The optional GTF. Asserted on HOMER's own report rather than on the flag being
    # present, since -gtf is easy to wire up so that it looks fine and does nothing.
    echo ""
    echo "--- e2e: optional -gtf wiring ---"
    local tmp3 cfg3
    tmp3=$(mktemp -d)
    # Gzipped, which HOMER cannot read: the pipeline unpacks it for HOMER (unpack_gtf).
    gzip -c tests/data/annotation.gtf > "$tmp3/annotation.gtf.gz"
    cfg3=$(make_cfg "$tmp3" "$tmp3" "$tmp3/index/genome.fa" --gtf "$tmp3/annotation.gtf.gz")
    trap "rm -rf $tmp3 $cfg3" EXIT

    snakemake \
        --cores 4 \
        -s workflow/Snakefile \
        --configfile "$cfg3" \
        2>&1
    python tests/e2e/assertions.py "$tmp3" --skip-golden
    python tests/e2e/check_annotation_wiring.py "$tmp3"
    python tests/e2e/check_annotation.py "$tmp3"
    python tests/e2e/check_qc_plots.py "$tmp3" --expect-drawn lengths classes enrichment metaplot
}

run_ratio_e2e() {
    local tmp cfg
    tmp=$(mktemp -d)
    cfg=$(make_cfg "$tmp" "$tmp" "$tmp/index/genome.fa" --min-ratio 0.01 --min-reps 2)
    trap "rm -rf $tmp $cfg" EXIT
    snakemake --cores 4 -s workflow/Snakefile --configfile "$cfg"
    python tests/e2e/assertions.py "$tmp" --skip-golden
    python tests/e2e/check_ratio_wiring.py "$tmp"
}

# ── input_control e2e ─────────────────────────────────────────────────────────
# Libraries without a matched input. The three runs cover a mixed sheet (paired, none and
# skip_calling side by side), a sheet with no input libraries at all, and a signal-only
# sheet. The sheets that must be refused are checked with a dry run, since the refusal
# happens while the Snakefile is parsed and nothing would run anyway.
expect_refused() {
    local sheet="$1" message="$2" extra=("${@:3}") tmp cfg out
    tmp=$(mktemp -d)
    # The ${a[@]+...} form because bash 3.2, the macOS default, calls an empty array
    # unbound under set -u.
    cfg=$(make_cfg "$tmp" "$tmp" "$tmp/index/genome.fa" --sample-table "$sheet" \
        ${extra[@]+"${extra[@]}"})
    if out=$(snakemake -n --cores 3 -s workflow/Snakefile --configfile "$cfg" 2>&1); then
        echo "  FAIL: $sheet was accepted" >&2
        rm -rf "$tmp" "$cfg"
        return 1
    fi
    rm -rf "$tmp" "$cfg"
    if ! grep -qF "$message" <<< "$out"; then
        echo "  FAIL: $sheet was refused for the wrong reason:" >&2
        echo "$out" | tail -5 >&2
        return 1
    fi
    echo "  ok  $sheet refused: $message"
}

run_input_control_e2e() {
    local dir=tests/data/input_control mode sheet tmp cfg
    expect_refused "$dir/samples_forgotten_input.tsv" \
        "All samples must have a matching csrna and input [condB_csrna1]" || return 1
    expect_refused "$dir/samples_flag_conflict.tsv" \
        "has input_control=none but matches input" || return 1
    expect_refused "$dir/samples_no_inputs.tsv" \
        "no csRNA library has a matched input" --min-ratio 0.01 || return 1
    for mode in mixed no-inputs signal-only; do
        sheet="$dir/samples_${mode//-/_}.tsv"
        echo ""
        echo "--- e2e: input_control ($mode) ---"
        tmp=$(mktemp -d)
        cfg=$(make_cfg "$tmp" "$tmp" "$tmp/index/genome.fa" --sample-table "$sheet")
        snakemake --cores 4 -s workflow/Snakefile --configfile "$cfg" 2>&1 || {
            rm -rf "$tmp" "$cfg"; return 1; }
        python tests/e2e/check_input_control.py "$mode" "$tmp" || {
            rm -rf "$tmp" "$cfg"; return 1; }
        rm -rf "$tmp" "$cfg"
    done
}

# ── csrnatss ──────────────────────────────────────────────────────────────────
# The vendored csrnatss as the TSS caller, on gzipped tag directories (which it reads
# without unpacking) with the GTF, and with its sensitive tier.
run_csrnatss_e2e() {
    local mode tmp cfg extra
    for mode in default sensitive; do
        echo ""
        echo "--- e2e: csrnatss ($mode) ---"
        tmp=$(mktemp -d)
        # The sensitive run reads a gzipped GTF, as csrnatss can.
        extra=(--gtf tests/data/annotation.gtf)
        if [[ $mode == sensitive ]]; then
            gzip -c tests/data/annotation.gtf > "$tmp/annotation.gtf.gz"
            extra=(--sensitive --gtf "$tmp/annotation.gtf.gz")
        fi
        cfg=$(make_cfg "$tmp" "$tmp" "$tmp/index/genome.fa" --tss-program csrnatss \
            --compress-tagdirs "${extra[@]}")
        snakemake --cores 4 -s workflow/Snakefile --configfile "$cfg" 2>&1 || {
            rm -rf "$tmp" "$cfg"; return 1; }
        python tests/e2e/assertions.py "$tmp" --skip-golden && \
            python tests/e2e/check_csrnatss.py "$mode" "$tmp" && \
            python tests/e2e/check_annotation.py "$tmp" && \
            python tests/e2e/check_regions.py "$tmp" && \
            python tests/e2e/check_qc_plots.py "$tmp" --expect-drawn lengths shape metaplot || {
            rm -rf "$tmp" "$cfg"; return 1; }
        rm -rf "$tmp" "$cfg"
    done
}

# ── gzipped tag directories ───────────────────────────────────────────────────
# The default case twice, with plain and with gzipped tag directories. Everything read
# from the tags must come out the same, and the compressed run must still pass the full
# assertions, golden QC tables included.
run_gzip_tagdir_e2e() {
    local plain packed cfg cfg2 f rc=0
    plain=$(mktemp -d); packed=$(mktemp -d)
    cfg=$(make_cfg "$plain" "$plain" "$plain/index/genome.fa")
    cfg2=$(make_cfg "$packed" "$packed" "$packed/index/genome.fa" --compress-tagdirs)
    snakemake --cores 4 -s workflow/Snakefile --configfile "$cfg" 2>&1 || rc=1
    snakemake --cores 4 -s workflow/Snakefile --configfile "$cfg2" 2>&1 || rc=1
    if [[ $rc -eq 0 ]]; then
        python tests/e2e/assertions.py "$packed" --no-annotation || rc=1
        if compgen -G "$packed/tagdir/*/*.tags.tsv" > /dev/null \
                || ! compgen -G "$packed/tagdir/*/*.tags.tsv.gz" > /dev/null; then
            echo "  FAIL: tag directories were not stored gzipped" >&2; rc=1
        fi
        for f in consensus/tss.consensus.bed tss.final.bed tss.final.raw.txt tss.final.cpm.txt \
                 consensus/tss.consensus.raw.txt tss.final.in.raw.txt norm_factors.txt \
                 qc_final_cs.txt qc_final_in.txt; do
            if ! cmp -s <(sed "s#$plain#X#g" "$plain/$f") <(sed "s#$packed#X#g" "$packed/$f"); then
                echo "  FAIL: $f differs between plain and gzipped tag directories" >&2; rc=1
            fi
        done
        for f in "$plain"/bw/*.bw; do
            if ! cmp -s "$f" "$packed/bw/$(basename "$f")"; then
                echo "  FAIL: $(basename "$f") differs between plain and gzipped tag directories" >&2; rc=1
            fi
        done
        [[ $rc -eq 0 ]] && echo "  ok  gzipped tag directories give the same results"
    fi
    rm -rf "$plain" "$packed" "$cfg" "$cfg2"
    return $rc
}

# ── per-aligner e2e ───────────────────────────────────────────────────────────
# run_aligner_e2e PROG
# Runs a full pipeline end-to-end with a non-default alignment program and
# asserts all outputs are present (same checks as the default e2e run).
run_aligner_e2e() {
    local aln="$1"
    echo "--- e2e: $aln ---"
    local tmp cfg index_path
    tmp=$(mktemp -d)

    # STAR needs a directory path; other aligners use a file prefix.
    if [[ "$aln" == "STAR" ]]; then
        index_path="$tmp/index_star"
    else
        index_path="$tmp/index/genome"
    fi

    cfg=$(make_cfg "$tmp" "$tmp" "$index_path" --alignment-program "$aln")
    trap "rm -rf $tmp $cfg" EXIT

    snakemake \
        --cores 4 \
        -s workflow/Snakefile \
        --configfile "$cfg" \
        2>&1
    python tests/e2e/assertions.py "$tmp" --skip-golden
}

# ── dispatch ──────────────────────────────────────────────────────────────────
case "$CMD" in
    schema)
        run_step "schema" run_schema
        ;;
    validate)
        run_step "validate" run_validate
        ;;
    unit)
        run_unit
        ;;
    e2e)
        run_step "e2e" run_e2e
        run_step "e2e/ratio" run_ratio_e2e
        run_step "e2e/input_control" run_input_control_e2e
        run_step "e2e/gzip_tagdir" run_gzip_tagdir_e2e
        run_step "e2e/csrnatss" run_csrnatss_e2e
        ;;
    csrnatss)
        run_step "e2e/csrnatss" run_csrnatss_e2e
        ;;
    ratio)
        run_step "e2e/ratio" run_ratio_e2e
        ;;
    input-control)
        run_step "e2e/input_control" run_input_control_e2e
        ;;
    gzip-tagdir)
        run_step "e2e/gzip_tagdir" run_gzip_tagdir_e2e
        ;;
    star)
        run_step "e2e/STAR" run_aligner_e2e "STAR"
        ;;
    bowtie2)
        run_step "e2e/bowtie2" run_aligner_e2e "bowtie2"
        ;;
    bwa-mem)
        run_step "e2e/bwa-mem" run_aligner_e2e "bwa-mem"
        ;;
    hisat2)
        run_step "e2e/hisat2" run_aligner_e2e "hisat2"
        ;;
    all)
        run_step "schema"      run_schema
        run_step "validate"    run_validate
        run_unit
        run_step "e2e"         run_e2e
        run_step "e2e/ratio"   run_ratio_e2e
        run_step "e2e/input_control" run_input_control_e2e
        run_step "e2e/gzip_tagdir" run_gzip_tagdir_e2e
        run_step "e2e/csrnatss" run_csrnatss_e2e
        run_step "e2e/STAR"    run_aligner_e2e "STAR"
        run_step "e2e/bowtie2" run_aligner_e2e "bowtie2"
        run_step "e2e/bwa-mem" run_aligner_e2e "bwa-mem"
        run_step "e2e/hisat2"  run_aligner_e2e "hisat2"
        ;;
    *)
        echo "Usage: $0 [schema|validate|unit|e2e|ratio|input-control|gzip-tagdir|csrnatss|star|bowtie2|bwa-mem|hisat2|all] [-k]" >&2
        exit 1
        ;;
esac

echo ""
echo "══════════════════════════════════════════════"
echo "  Results: $PASS passed, $FAIL failed"
if [[ ${#FAILED_TESTS[@]} -gt 0 ]]; then
    echo "  Failed: ${FAILED_TESTS[*]}"
fi
echo "══════════════════════════════════════════════"
[[ $FAIL -eq 0 ]]
