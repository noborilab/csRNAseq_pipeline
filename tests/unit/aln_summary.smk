"""
Unit test for workflow/scripts/aln_summary.awk

The awk sits in the alignment pipe, so two things have to hold: the stream it passes on
must be byte-identical to the stream it received, and its counts must partition the reads
correctly. The SAM fixture holds one record for each branch (unmapped, secondary,
supplementary, below MAPQ on either strand, too short, too many mismatches, no NM tag at
all), which the synthetic e2e libraries cannot exercise.

With collapsed=1 (rule collapse_reads), each record stands for the reads counted at the end
of its name, so the fixture is also run collapsed, each record k named <name>_x<k> and
every third one without qualities as bwa writes collapsed reads, against the same reads
written out k times each: the two summaries must agree read for read.

Run via tests/run_tests.sh or directly:
    tmp=$(mktemp -d)
    snakemake -s tests/unit/aln_summary.smk --configfile tests/data/config.yaml \
        --config test_outdir=$tmp --cores 1
"""

configfile: "tests/data/config.yaml"

FIXTURES = "tests/data/unit_fixtures"
TEST_OUTDIR = config.get("test_outdir", "tests/unit/tmp_aln_summary")


rule all:
    input:
        TEST_OUTDIR + "/passthrough.sam",
        TEST_OUTDIR + "/collapsed/aln.raw.txt",
        TEST_OUTDIR + "/expanded/aln.raw.txt",


rule test_aln_summary:
    input:
        sam=FIXTURES + "/aln_summary.sam",
    output:
        passthrough=TEST_OUTDIR + "/passthrough.sam",
        summary=TEST_OUTDIR + "/aln.raw.txt",
        unmapped=TEST_OUTDIR + "/unmapped.sample.fastq.gz",
        belowmapq=TEST_OUTDIR + "/belowmapq.sample.fastq.gz",
    params:
        awk=workflow.basedir + "/../../workflow/scripts/aln_summary.awk",
    shell:
        # Thresholds chosen so every branch fires: maxmm=2 fails one record, minlen=15 fails
        # another, mapq=30 fails three. unmapped_n=2 keeps two of the three unmapped
        # reads, so the cap is exercised rather than just the write; belowmapq_n=3 keeps
        # all three below-MAPQ reads, so the reverse-strand one is included and the
        # reverse-complement back to sequenced orientation is checked.
        """
            awk -f {params.awk} -v out={output.summary} \
                -v mapq=30 -v excl=2308 -v incl=0 -v minlen=15 -v maxmm=2 -v nm_tag=NM \
                -v unmapped_fq={output.unmapped} -v unmapped_n=2 \
                -v belowmapq_fq={output.belowmapq} -v belowmapq_n=3 \
                {input.sam} > {output.passthrough}
        """


rule test_aln_summary_collapsed:
    input:
        sam=FIXTURES + "/aln_summary.sam",
    output:
        collapsed_sam=TEST_OUTDIR + "/collapsed/in.sam",
        expanded_sam=TEST_OUTDIR + "/expanded/in.sam",
        collapsed=TEST_OUTDIR + "/collapsed/aln.raw.txt",
        expanded=TEST_OUTDIR + "/expanded/aln.raw.txt",
        passthrough=TEST_OUTDIR + "/collapsed/passthrough.sam",
        unmapped=TEST_OUTDIR + "/collapsed/unmapped.sample.fastq.gz",
        belowmapq=TEST_OUTDIR + "/collapsed/belowmapq.sample.fastq.gz",
    params:
        awk=workflow.basedir + "/../../workflow/scripts/aln_summary.awk",
        opts="-v mapq=30 -v excl=2308 -v incl=0 -v minlen=15 -v maxmm=2 -v nm_tag=NM",
    shell:
        """
            awk 'BEGIN {{ OFS = "\\t" }} /^@/ {{ print; next }}
                 {{ k++; $1 = $1 "_x" k; if (k % 3 == 0) $11 = "*"; print }}' \
                {input.sam} > {output.collapsed_sam}
            awk 'BEGIN {{ OFS = "\\t" }} /^@/ {{ print; next }}
                 {{ k++; for (i = 1; i <= k; i++) print }}' \
                {input.sam} > {output.expanded_sam}
            awk -f {params.awk} -v out={output.collapsed} {params.opts} -v collapsed=1 \
                -v unmapped_fq={output.unmapped} -v unmapped_n=3 \
                -v belowmapq_fq={output.belowmapq} -v belowmapq_n=3 \
                {output.collapsed_sam} > {output.passthrough}
            awk -f {params.awk} -v out={output.expanded} {params.opts} \
                {output.expanded_sam} > /dev/null
        """
