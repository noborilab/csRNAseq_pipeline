# Pass-through SAM counter: prints every line unchanged and, at the end, writes a summary
# of what the alignment filter is about to discard.
#
#   ... | awk -f aln_summary.awk -v out=<file> -v mapq=30 -v excl=2308 -v incl=0 \
#             -v minlen=15 -v maxmm=999 -v nm_tag=NM | samtools view -b ...
#
# build_aln_cmd inserts this between the aligner and samtools view, because that is the
# only place the unfiltered alignment exists: it is a pipe, and the flagstat the pipeline
# keeps afterwards runs on the filtered BAM, so it reports 100% mapped for every library
# and carries no information. Without this, the reads lost between TrimmedReads and
# TotalReads (a median 74.9% per library on one Arabidopsis panel) are unaccounted for,
# and alignment failure cannot be told apart from multi-mapper loss, which have opposite
# implications.
#
# An inline filter rather than `tee >(...)` on purpose: process substitution races with
# shell exit and can truncate the summary, whereas a filter in the pipe cannot.
#
# Bit tests use integer arithmetic rather than and(), which is a gawk extension that mawk
# and BSD awk do not have.
#
# Variables (-v):
#   out          where to write the summary (required)
#   mapq         filtering/alignment_mapq            (samtools view -q)
#   excl         filtering/exclude_flags             (samtools view -F)
#   incl         filtering/include_flags             (samtools view -f)
#   minlen       filtering/min_alignment_length      (compared against the CIGAR
#                reference length, which is what samtools calls rlen)
#   maxmm        filtering/max_mismatch
#   nm_tag       NM for most aligners, nM for STAR
#   star_log     optional STAR Log.final.out. STAR keeps unmapped reads out of
#                Aligned.out.bam entirely, so the stream cannot see them and STAR's own
#                report is the only place its read accounting exists.
#   unmapped_fq  optional gzipped FASTQ to sample unmapped reads into
#   unmapped_n   how many unmapped reads to keep in that sample
#   belowmapq_fq optional gzipped FASTQ to sample reads that aligned but fell below the
#                MAPQ floor, which for bwa means multi-mappers. A separate file from the
#                unmapped one on purpose: the two classes have opposite implications, and
#                mixing them would throw away the distinction the counts exist to draw.
#   belowmapq_n  how many of those to keep
#   collapsed    1 when the reads were collapsed before alignment (rule collapse_reads):
#                each record then stands for the number of reads at the end of its name
#                (<n>_x<count>), and every count below is weighted by it, so the summary
#                is in reads either way. The FASTQ samples hold distinct sequences, with
#                their counts in the names, and a placeholder quality, since collapsed
#                reads have none.

function bits_any(flag, mask,   b) {
    # true when flag and mask share a set bit, i.e. samtools -F would drop the record
    for (b = 1; b <= mask; b *= 2)
        if (int(mask / b) % 2 == 1 && int(flag / b) % 2 == 1) return 1
    return 0
}

function bits_all(flag, mask,   b) {
    # true when every bit set in mask is set in flag, i.e. samtools -f would keep it
    for (b = 1; b <= mask; b *= 2)
        if (int(mask / b) % 2 == 1 && int(flag / b) % 2 == 0) return 0
    return 1
}

function ref_len(cigar,   i, c, num, total) {
    # length of the alignment on the reference: the CIGAR ops that consume reference
    total = 0
    num = ""
    for (i = 1; i <= length(cigar); i++) {
        c = substr(cigar, i, 1)
        if (c ~ /[0-9]/) {
            num = num c
            continue
        }
        if (c == "M" || c == "D" || c == "N" || c == "=" || c == "X") total += num + 0
        num = ""
    }
    return total
}

function mismatches(   i, prefix) {
    # -1 when the tag is absent, which samtools treats as failing the expression
    prefix = nm_tag ":i:"
    for (i = 12; i <= NF; i++)
        if (substr($i, 1, length(prefix)) == prefix)
            return substr($i, length(prefix) + 1) + 0
    return -1
}

function revcomp(seq,   i, c, out) {
    # SAM stores SEQ in alignment orientation, so a reverse-strand record has to be
    # turned back to give the read as it was sequenced. Unmapped records are never
    # flipped, which is why the unmapped sample needs none of this.
    out = ""
    for (i = length(seq); i >= 1; i--) {
        c = substr(seq, i, 1)
        out = out ((c in comp) ? comp[c] : "N")
    }
    return out
}

function reverse_str(str,   i, out) {
    # the quality string is reversed alongside the sequence, but not complemented
    out = ""
    for (i = length(str); i >= 1; i--) out = out substr(str, i, 1)
    return out
}

function weight(name) {
    # the read count of a collapsed record, from the _x<count> ending its name
    if (match(name, /_x[0-9]+$/) && substr(name, RSTART + 2) + 0 > 0)
        return substr(name, RSTART + 2) + 0
    printf "aln_summary.awk: read %s has no _x<count>, which collapsed=1 needs\n", name > "/dev/stderr"
    bad = 1
    exit 2
}

function quals(seq, qual) {
    # collapsed reads come out of bwa with no qualities (*); a FASTQ sample needs some
    if (qual != "*") return qual
    return substr(fill, 1, length(seq))
}

function last_field(s,   n, part) {
    # STAR's log is "  Number of input reads |\t12345"
    n = split(s, part, "\t")
    return part[n] + 0
}

BEGIN {
    if (out == "") {
        print "aln_summary.awk: -v out=<path> is required" > "/dev/stderr"
        bad = 1
        exit 2
    }
    mapq += 0; excl += 0; incl += 0; minlen += 0; maxmm += 0
    unmapped_n += 0; belowmapq_n += 0
    if (unmapped_n > 0 && unmapped_fq != "") fq_cmd = "gzip -c > \"" unmapped_fq "\""
    else unmapped_n = 0
    if (belowmapq_n > 0 && belowmapq_fq != "") bmq_cmd = "gzip -c > \"" belowmapq_fq "\""
    else belowmapq_n = 0
    collapsed += 0
    fill = "IIIIIIIIII"
    while (length(fill) < 1024) fill = fill fill
    split("A T C G G C T A N N a t c g g c t a n n", pair, " ")
    for (i = 1; i < 20; i += 2) comp[pair[i]] = pair[i + 1]
}

/^@/ { print; next }

{
    print
    w = collapsed ? weight($1) : 1
    records += w
    flag = $2 + 0
    if (int(flag / 4) % 2) {
        unmapped += w
        if (sampled < unmapped_n) {
            print "@" $1 "\n" $10 "\n+\n" quals($10, $11) | fq_cmd
            sampled++
        }
        next
    }
    if (int(flag / 256) % 2)  { secondary += w;     next }
    if (int(flag / 2048) % 2) { supplementary += w; next }

    # One primary record per read from here on, so these counts are reads, not alignments,
    # and they partition: PrimaryMapped = BelowMapq + FailedOtherFilters + Passed.
    primary += w
    q = $5 + 0
    mapq_hist[q] += w
    if (q < mapq) {
        below_mapq += w
        if (bmq_sampled < belowmapq_n) {
            if (int(flag / 16) % 2)
                print "@" $1 "\n" revcomp($10) "\n+\n" reverse_str(quals($10, $11)) | bmq_cmd
            else
                print "@" $1 "\n" $10 "\n+\n" quals($10, $11) | bmq_cmd
            bmq_sampled++
        }
        next
    }
    if (excl > 0 && bits_any(flag, excl))  { filtered += w;   next }
    if (incl > 0 && !bits_all(flag, incl)) { filtered += w;   next }
    if (minlen > 0 && ref_len($6) < minlen) { filtered += w;  next }
    nm = mismatches()
    if (nm < 0 || nm > maxmm)              { filtered += w;   next }
    passed += w
}

END {
    if (bad) exit 2
    if (star_log != "") {
        while ((getline line < star_log) > 0)
            if (line ~ /Number of input reads/) reads_seen = last_field(line)
        close(star_log)
        # Everything STAR read but did not put in the BAM: unmapped, too short, or mapped
        # to more loci than outFilterMultimapNmax allows.
        if (reads_seen > 0) unmapped = reads_seen - primary
    } else {
        reads_seen = unmapped + primary
    }
    printf "ReadsSeen\t%.0f\n",          reads_seen    > out
    printf "Records\t%.0f\n",            records       > out
    printf "Unmapped\t%.0f\n",           unmapped      > out
    printf "Secondary\t%.0f\n",          secondary     > out
    printf "Supplementary\t%.0f\n",      supplementary > out
    printf "PrimaryMapped\t%.0f\n",      primary       > out
    printf "BelowMapq\t%.0f\n",          below_mapq    > out
    printf "FailedOtherFilters\t%.0f\n", filtered      > out
    printf "Passed\t%.0f\n",             passed        > out
    printf "MinMapq\t%s\n",              mapq          > out
    printf "ExcludeFlags\t%s\n",         excl          > out
    printf "IncludeFlags\t%s\n",         incl          > out
    printf "MinAlignmentLength\t%s\n",   minlen        > out
    printf "MaxMismatch\t%s\n",          maxmm         > out
    printf "UnmappedSampled\t%.0f\n",    sampled       > out
    printf "BelowMapqSampled\t%.0f\n",    bmq_sampled       > out
    for (q = 0; q <= 255; q++)
        if (q in mapq_hist) printf "MAPQ\t%d\t%.0f\n", q, mapq_hist[q] > out
    close(out)
    # Close only what was actually opened. awk opens the pipe on first write, so closing
    # an unused one leaves a truncated, unreadable .gz behind for a library that had no
    # reads in that class; no file at all is the honest outcome, and aln.raw.txt already
    # records the zero.
    if (sampled > 0) close(fq_cmd)
    if (bmq_sampled > 0) close(bmq_cmd)
}
