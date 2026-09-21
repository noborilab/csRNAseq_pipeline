"""Build nuclear HOMER tags while retaining pre-exclusion QC tag counts."""
import argparse
from decimal import Decimal
from pathlib import Path
import shlex
import subprocess
import tempfile


def tag_count(directory):
    with (Path(directory) / "tagInfo.txt").open() as handle:
        for line in handle:
            fields = line.rstrip("\n").split("\t")
            if fields[0].startswith("genome="):
                return Decimal(fields[2])
    raise ValueError(f"Missing total tag count in {directory}/tagInfo.txt")


def build_subset(bam, directory, genome, options, regions, bed):
    # -L with -M uses the BAM index and preserves coordinate order. An empty
    # selection must yield header-only BAM, never samtools' default of all reads.
    bed.write_text("".join(f"{chrom}\t0\t{length}\n" for chrom, length in regions))
    select = ["-M", "-L", str(bed)] if regions else ["-H"]
    command = ["samtools", "view", "-u", *select, str(bam)]
    with subprocess.Popen(command, stdout=subprocess.PIPE) as source:
        try:
            subprocess.run(["bam2td", str(directory), "/dev/stdin",
                            "-genome", genome, *options], stdin=source.stdout, check=True)
        finally:
            source.stdout.close()
        if source.wait():
            raise subprocess.CalledProcessError(source.returncode, command)


def make_tagdir(bam, directory, counts, genome, extra_args, organelles):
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
        subprocess.run(["bam2td", str(directory), str(bam),
                        "-genome", genome, *options], check=True)

    subprocess.run(["makeTagDirectory", str(directory), "-update", "-checkGC",
                    "-genome", genome], check=True)
    retained = tag_count(directory)
    counts.write_text(f"TotalReads\t{retained + excluded}\nOrganelleReads\t{excluded}\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--bam", required=True)
    parser.add_argument("--tagdir", required=True)
    parser.add_argument("--counts", required=True)
    parser.add_argument("--genome", required=True)
    parser.add_argument("--extra-args", default="")
    parser.add_argument("--organelle-chroms", nargs="*", default=[])
    args = parser.parse_args()
    make_tagdir(args.bam, args.tagdir, args.counts, args.genome,
                args.extra_args, args.organelle_chroms)
