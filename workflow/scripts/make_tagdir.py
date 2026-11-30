"""Build nuclear HOMER tags while retaining pre-exclusion QC tag counts.

bam2td writes the tags and tagInfo.txt. The two summaries the pipeline reads on top of
those, the read-length histogram and the base at each tag's 5' end, are written here
rather than by "makeTagDirectory -update -checkGC", which loads the whole genome into
memory for each library and writes a dozen other files nothing reads.
"""
import argparse
from decimal import Decimal
from pathlib import Path
import shlex
import shutil
import subprocess
import tempfile

# HOMER's cap on the read-length histogram, so a longer read lands in the last bin as
# it did there.
MAX_READ_LENGTH = 32000
# Bases of genome read per seek when looking up tag 5' ends. The tags are read in
# position order, so a window this size serves many tags per read.
FASTA_BLOCK = 1 << 20
COMPLEMENT = {"A": "T", "C": "G", "G": "C", "T": "A"}
# The bam2td to run: the pipeline's own build of the vendored copy, or a user's own.
BAM2TD = "bam2td"


def tag_count(directory):
    with (Path(directory) / "tagInfo.txt").open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if fields[0].startswith("genome="):
                return Decimal(fields[2])
    raise ValueError(f"Missing total tag count in {directory}/tagInfo.txt")


def tag_files(directory):
    return sorted(Path(directory).glob("*.tags.tsv"))


def write_length_distribution(directory):
    """Write tagLengthDistribution.txt exactly as makeTagDirectory -update writes it:
    each length's share of all tags, weighted by tag count, from 0 up to the longest."""
    dist = {}
    for path in tag_files(directory):
        with path.open() as handle:
            for line in handle:
                fields = line.rstrip("\n").split("\t")
                length = min(max(int(fields[5]), 0), MAX_READ_LENGTH - 1)
                dist[length] = dist.get(length, 0.0) + float(fields[4])
    total = float(tag_count(directory))
    longest = max((n for n, v in dist.items() if v > 0), default=0)
    frac = [dist.get(n, 0.0) / total if total > 0 else 0.0 for n in range(longest + 1)]
    average = 0.0
    for n, f in enumerate(frac):
        average += n * f
    with (Path(directory) / "tagLengthDistribution.txt").open("w") as out:
        out.write(f"Tag Length (Average tag length = {average:f})\tFraction of Tags\n")
        for n, f in enumerate(frac):
            out.write(f"{n}\t{f:f}\n")


def resolve_fasta(genome):
    """The genome FASTA behind the HOMER -genome value: the value itself when it is a file,
    otherwise genome.fa in the installed HOMER genome of that name. None when neither."""
    if Path(genome).is_file():
        return Path(genome)
    for program in ("findcsRNATSS.pl", "findcsRNATSR.pl", "findPeaks"):
        executable = shutil.which(program)
        if executable:
            break
    else:
        return None
    root = Path(executable).resolve().parent.parent
    config = root / "config.txt"
    if not config.is_file():
        return None
    section = ""
    for line in config.read_text().splitlines():
        fields = line.split("\t")
        if len(fields) == 1 and fields[0].isupper():
            section = fields[0]
        elif section == "GENOMES" and fields[0] == genome and len(fields) >= 5:
            fasta = root / fields[4] / "genome.fa"
            return fasta if fasta.is_file() else None
    return None


def index_matches(fasta, index):
    """Spot-check an index against the FASTA it claims to describe: every sequence must
    start just after a newline, and its first line must end where the index says. A stale
    .fai fails this; HOMER's own tair10 genome.fa.fai, for one, describes a different
    file, which HOMER never notices because it does not use the index."""
    with open(fasta, "rb") as handle:
        for length, offset, bases, width in index.values():
            if offset < 1 or bases < 1 or width <= bases:
                return False
            handle.seek(offset - 1)
            if handle.read(1) != b"\n":
                return False
            if length > bases:
                handle.seek(offset + bases)
                if handle.read(width - bases).strip(b"\r\n") != b"":
                    return False
    return True


def fasta_index(fasta):
    """Per sequence: length, byte offset of the first base, bases and bytes per line. Read
    from the .fai when there is one that matches the FASTA, otherwise built by one pass
    over the FASTA."""
    fai = Path(str(fasta) + ".fai")
    if fai.is_file():
        index = {}
        for line in fai.read_text().splitlines():
            name, length, offset, bases, width = line.split("\t")[:5]
            index[name] = (int(length), int(offset), int(bases), int(width))
        if index_matches(fasta, index):
            return index
        print(f"WARNING: {fai} does not match {fasta}; indexing the FASTA afresh")
    index = {}
    with open(fasta, "rb") as handle:
        name = None
        offset = position = 0
        for line in handle:
            if line.startswith(b">"):
                if name is not None:
                    index[name] = (length, offset, bases, width)
                name = line[1:].split()[0].decode()
                offset = position + len(line)
                length = bases = width = 0
            elif name is not None:
                stripped = line.rstrip(b"\r\n")
                if bases == 0:
                    bases, width = len(stripped), len(line)
                length += len(stripped)
            position += len(line)
        if name is not None:
            index[name] = (length, offset, bases, width)
    return index


def write_five_prime_base(directory, genome):
    """Write fivePrimeBase.txt: the genomic base at each tag's 5' end, on the tag's strand,
    as a share of A, C, G and T, weighted by tag count. Freq1A in the stats tables is the
    A row. N and other symbols are left out, as HOMER leaves them out of tagFreq.txt.

    Unlike HOMER's tagFreq.txt, which needs the genome in memory and drops tags within
    a fragment length of a chromosome end, this reads only the bases the tags sit on and
    counts every tag, so on a chromosome-sized test genome the two can differ slightly."""
    out = Path(directory) / "fivePrimeBase.txt"
    fasta = resolve_fasta(genome)
    if fasta is None:
        print(f"WARNING: no genome FASTA found for {genome!r}; Freq1A will be NA")
        out.write_text("Base\tFraction\tTags\n" + "".join(f"{b}\tNA\t0\n" for b in "ACGT"))
        return
    index = fasta_index(fasta)
    counts = dict.fromkeys("ACGT", 0.0)
    with open(fasta, "rb") as handle:
        for path in tag_files(directory):
            entry = block_start = block_end = None
            block = b""
            with path.open() as tags:
                for line in tags:
                    fields = line.rstrip("\n").split("\t")
                    if entry is None:
                        entry = index.get(fields[1])
                        if entry is None:
                            break
                        length, offset, bases, width = entry
                    pos = int(fields[2]) - 1
                    if pos < 0 or pos >= length:
                        continue
                    if block_start is None or not block_start <= pos < block_end:
                        block_start, block_end = pos, min(length, pos + FASTA_BLOCK)
                        first = offset + block_start // bases * width + block_start % bases
                        last = offset + (block_end - 1) // bases * width + (block_end - 1) % bases
                        handle.seek(first)
                        block = handle.read(last - first + 1).replace(b"\n", b"").replace(b"\r", b"")
                    base = chr(block[pos - block_start]).upper()
                    if fields[3] == "1":
                        base = COMPLEMENT.get(base, base)
                    if base in counts:
                        counts[base] += float(fields[4])
    total = sum(counts.values())
    with out.open("w") as handle:
        handle.write("Base\tFraction\tTags\n")
        for b in "ACGT":
            share = f"{counts[b] / total:f}" if total > 0 else "NA"
            handle.write(f"{b}\t{share}\t{counts[b]:.0f}\n")


def build_subset(bam, directory, genome, options, regions, bed):
    # -L with -M uses the BAM index and preserves coordinate order. An empty
    # selection must yield header-only BAM, never samtools' default of all reads.
    bed.write_text("".join(f"{chrom}\t0\t{length}\n" for chrom, length in regions))
    select = ["-M", "-L", str(bed)] if regions else ["-H"]
    command = ["samtools", "view", "-u", *select, str(bam)]
    with subprocess.Popen(command, stdout=subprocess.PIPE) as source:
        try:
            subprocess.run([BAM2TD, str(directory), "/dev/stdin",
                            "-genome", genome, *options], stdin=source.stdout, check=True)
        finally:
            source.stdout.close()
        if source.wait():
            raise subprocess.CalledProcessError(source.returncode, command)


def compress_tags(directory):
    """Gzip the tag files in place, after everything that reads them here has run. -n so
    the files do not record a timestamp and two runs stay byte-identical."""
    for path in tag_files(directory):
        subprocess.run(["gzip", "-n", "-f", str(path)], check=True)


def make_tagdir(bam, directory, counts, genome, extra_args, organelles, compress=False):
    options = shlex.split(extra_args)
    directory = Path(directory)
    counts = Path(counts)
    counts.parent.mkdir(parents=True, exist_ok=True)
    organelles = set(organelles)
    excluded = Decimal(0)
    if organelles:
        # Only names present in the BAM header are queried. Exact-name matching
        # avoids mistaking e.g. Mt_random for Mt, or interpreting names as regexes.
        rows = subprocess.check_output(["samtools", "idxstats", str(bam)], text=True)
        regions = [(f[0], int(f[1])) for row in rows.splitlines()
                   if (f := row.split("\t"))[0] != "*"]
        nuclear = [(c, n) for c, n in regions if c not in organelles]
        organellar = [(c, n) for c, n in regions if c in organelles]
        with tempfile.TemporaryDirectory(prefix="tag-counts-", dir=counts.parent) as tmp:
            tmp = Path(tmp)
            build_subset(bam, directory, genome, options, nuclear, tmp / "nuclear.bed")
            if organellar:
                # Count with the SAME bam2td options (MAPQ, flags, length, -tbp,
                # etc.), not raw BAM counts. These temporary QC-only tags never
                # reach HOMER/TSS calling and are deleted before this rule finishes.
                orgdir = tmp / "organellar"
                build_subset(bam, orgdir, genome, options, organellar, tmp / "organelle.bed")
                excluded = tag_count(orgdir)
    else:
        subprocess.run([BAM2TD, str(directory), str(bam),
                        "-genome", genome, *options], check=True)

    write_length_distribution(directory)
    write_five_prime_base(directory, genome)
    retained = tag_count(directory)
    counts.write_text(f"TotalReads\t{retained + excluded}\nOrganelleReads\t{excluded}\n")
    if compress:
        compress_tags(directory)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", required=True)
    parser.add_argument("--tagdir", required=True)
    parser.add_argument("--counts", required=True)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--extra-args", default="")
    parser.add_argument("--organelle-chroms", nargs="*", default=[])
    parser.add_argument("--bam2td", default="bam2td",
                        help="bam2td executable (default: the one on PATH)")
    parser.add_argument("--compress", action="store_true",
                        help="gzip the tag files once the summaries are written")
    args = parser.parse_args()
    BAM2TD = args.bam2td
    make_tagdir(args.bam, args.tagdir, args.counts, args.genome,
                args.extra_args, args.organelle_chroms, args.compress)
