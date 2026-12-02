"""Integration checks for pre-tag organelle exclusion and QC accounting."""
import csv
import gzip
import os
from pathlib import Path
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]


class TagdirFilterTests(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        # The pipeline's own bam2td: the vendored copy, built the way rule build_tool
        # builds it, rather than whatever is on PATH.
        cls.tools = tempfile.TemporaryDirectory(prefix="csrna_tools_")
        cls.bam2td = Path(cls.tools.name) / "bam2td"
        subprocess.run(["bash", str(ROOT / "workflow/tools/build.sh"), "bam2td",
                        str(cls.bam2td)], check=True, capture_output=True)

    @classmethod
    def tearDownClass(cls):
        cls.tools.cleanup()

    def test_partition_and_qc(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            chroms = ["chr1", "Mt", "Pt", "Mt_random", "scaffold", "chr[odd]"]
            fasta = root / "genome.fa"
            fasta.write_text("".join(f">{c}\n{'ACGT' * 250}\n" for c in chroms))
            sam = root / "reads.sam"
            # Each chromosome has two retained reads, one low-MAPQ read and one
            # duplicate-flagged read. bam2td keeps duplicates, as HOMER does (since
            # v0.3.0; the pipeline marks none, and exclude_flags can drop them), so
            # three reads per chromosome survive -mapq 30.
            sam.write_text("@HD\tVN:1.6\tSO:coordinate\n" +
                           "".join(f"@SQ\tSN:{c}\tLN:1000\n" for c in chroms) +
                           "".join(f"{c}_{i}\t{flag}\t{c}\t{pos}\t{mq}\t20M\t*\t0\t0\t"
                                   f"{'ACGT' * 5}\t{'I' * 20}\n"
                                   for c in chroms for i, (flag, pos, mq) in enumerate(
                                       [(0, 100, 60), (16, 200, 60), (0, 300, 5), (1024, 400, 60)])))
            bam = root / "reads.bam"
            subprocess.run(["samtools", "view", "-b", "-o", str(bam), str(sam)], check=True)
            subprocess.run(["samtools", "index", str(bam)], check=True)
            original = bam.read_bytes()
            # Every branch runs the real production script and bam2td.
            for index, excluded in enumerate((["Mt", "Pt"], [], ["absent"],
                                               ["chr[odd]"], chroms)):
                with self.subTest(excluded=excluded):
                    run = root / str(index)
                    run.mkdir()
                    tagdir = run / "sample"
                    counts = run / "sample.tag_counts.tsv"
                    log = run / "build.log"
                    command = ["python", str(ROOT / "workflow/scripts/make_tagdir.py"),
                               "--bam", str(bam), "--tagdir", str(tagdir),
                               "--counts", str(counts), "--genome", str(fasta),
                               "--extra-args=-mapq 30", "--bam2td", str(self.bam2td),
                               "--organelle-chroms", *excluded]
                    with log.open("w") as handle:
                        result = subprocess.run(command, stdout=handle, stderr=handle)
                    self.assertEqual(result.returncode, 0, log.read_text())
                    rows = dict(line.split("\t") for line in counts.read_text().splitlines())
                    kept = 3  # retained reads per chromosome; see the SAM above
                    expected_org = kept * len(set(excluded) & set(chroms))
                    self.assertEqual(float(rows["TotalReads"]), kept * len(chroms))
                    self.assertEqual(float(rows["OrganelleReads"]), expected_org)
                    observed = set()
                    tag_total = 0
                    for path in tagdir.glob("*.tags.tsv"):
                        for line in path.read_text().splitlines():
                            fields = line.split("\t")
                            observed.add(fields[1])
                            tag_total += float(fields[4])
                    self.assertEqual(observed, set(chroms) - set(excluded))
                    self.assertEqual(tag_total, kept * len(chroms) - expected_org)
                    self.assertEqual(bam.read_bytes(), original)
                    self.assertFalse(list(run.glob("tag-counts-*")))

                    # The stats writer must report pre-exclusion totals, so the
                    # nuclear denominator equals the tags available downstream.
                    (run / "sample.trimming.txt").write_text("Processed 24 reads\nOutput 24 reads\n")
                    (run / "sample.aln.raw.txt").write_text(
                        "PrimaryMapped\t24\nBelowMapq\t0\nFailedOtherFilters\t0\n")
                    # make_tagdir.py writes the two summaries gather_stats reads in
                    # place of makeTagDirectory -update: the length histogram, with
                    # every tag counted, and the 5' base shares, which sum to one. With
                    # every chromosome excluded there are no tags, so no shares at all.
                    lengths = (tagdir / "tagLengthDistribution.txt").read_text().splitlines()
                    self.assertTrue(lengths[0].startswith("Tag Length (Average tag length = "))
                    five = [r.split("\t") for r in
                            (tagdir / "fivePrimeBase.txt").read_text().splitlines()[1:]]
                    self.assertEqual([r[0] for r in five], list("ACGT"))
                    self.assertEqual(sum(float(r[2]) for r in five), tag_total)
                    if tag_total:
                        self.assertAlmostEqual(
                            sum(float(r.split("\t")[1]) for r in lengths[1:]), 1.0, 5)
                        self.assertAlmostEqual(sum(float(r[1]) for r in five), 1.0, 5)
                    else:
                        self.assertEqual([r[1] for r in five], ["NA"] * 4)
                    for strand in ["pos", "neg"]:
                        with gzip.open(run / f"sample.raw.{strand}.bedGraph.gz", "wt") as handle:
                            for chrom in sorted(observed):
                                handle.write(f"{chrom}\t0\t1\t1\n")
                    output = run / "stats.tsv"
                    env = dict(os.environ, OUT_PREFIX=str(run), BG_PREFIX=str(run),
                               TRIM_PREFIX=str(run), ALN_PREFIX=str(run), OUT=str(output))
                    subprocess.run(["bash", str(ROOT / "workflow/scripts/gather_stats.sh"),
                                    "sample"], env=env, check=True)
                    with output.open() as handle:
                        stats, = csv.DictReader(handle, delimiter="\t")
                    total, organelle = float(stats["TotalReads"]), float(stats["OrganelleReads"])
                    self.assertEqual(total, kept * len(chroms))
                    self.assertEqual(organelle, expected_org)
                    self.assertEqual(total - organelle, tag_total)


if __name__ == "__main__":
    unittest.main()
