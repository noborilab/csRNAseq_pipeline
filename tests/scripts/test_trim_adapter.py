#!/usr/bin/env python3
"""Exercise the production trim rule with real bfqutils and known fragments.

The rule runs the vendored bfqutils, which the pipeline builds on the first run, so each
test also exercises rule build_tool."""
import csv
import gzip
from pathlib import Path
import shutil
import subprocess
import tempfile
import unittest

import yaml

REPO = Path(__file__).resolve().parents[2]
DEFAULT_ADAPTER = "AGATCGGAAGAGCACACGTCTGAACTCCAGTCA"
CUSTOM_ADAPTER = "CTGTCTCTTATACACATCTCCGAGCCCACGAGAC"
FRAGMENT = "ACCTCATGTACAGTCATCGATGATCCTAGTACGACATCGTACCTGATCTACAGTCAGTCA"


def fastq(path, sequence, mate=""):
    with gzip.open(path, "wt") as handle:
        handle.write(f"@fragment{mate}\n{sequence}\n+\n{'I' * len(sequence)}\n")


def trimmed_sequence(path):
    with gzip.open(path, "rt") as handle:
        lines = handle.read().splitlines()
    if len(lines) != 4:
        raise AssertionError(f"Expected one retained read, got {lines!r}")
    return lines[1]


class TrimmingAdapters(unittest.TestCase):
    def setUp(self):
        self.temporary = tempfile.TemporaryDirectory(prefix="csrna_adapter_")
        self.addCleanup(self.temporary.cleanup)
        self.root = Path(self.temporary.name).resolve()
        self.r1 = self.root / "reads.r1.fq.gz"
        self.r2 = self.root / "reads.r2.fq.gz"
        self.config_path = self.root / "config/config.yaml"
        self.config_path.parent.mkdir()
        # Timing/process profiling is unrelated to this regression and can be
        # unavailable in restricted environments. Keep the production command
        # and parameters, disabling only its benchmark measurement.
        self.workflow = self.root / "Snakefile"
        self.workflow.write_text(
            f'include: {str(REPO / "workflow/Snakefile")!r}\n'
            # Snakemake's public benchmark setter does not accept None.
            'workflow.get_rule("trim")._benchmark = None\n'
        )
        self.target = self.root / "intermediate/trim/sample_csrna1.fq.gz"
        with (REPO / "tests/data/config.yaml").open() as handle:
            self.config = yaml.safe_load(handle)
        self.config["sample_table"] = str(self.root / "samples.tsv")
        self.config["files"] = dict(output_dir=str(self.root / "results"),
                                    intermediate_dir=str(self.root / "intermediate"))
        self.config["chrom_sizes"] = str(REPO / "tests/data/chrom.sizes")
        self.config["genome_fasta"] = str(REPO / "tests/data/genome.fa")
        program = self.config["program"]
        program["genome_index"] = str(self.root / "index/genome")
        program["homer"]["genome"] = str(REPO / "tests/data/genome.fa")
        program["keep_trimmed_fastq"] = True
        program["bfqutils"]["use_pigz"] = False
        self.config["filtering"]["max_read_length"] = 120
        for key in ("mirnas", "trnas", "snrnas"):
            self.config["qc"][key] = ""

    def samples(self, paired=False):
        with (self.root / "samples.tsv").open("w") as handle:
            writer = csv.writer(handle, delimiter="\t", lineterminator="\n")
            writer.writerow(["sample_name", "sample_type", "replicate", "read_r1", "read_r2"])
            for kind in ("csrna", "input"):
                writer.writerow(["sample", kind, 1, self.r1, self.r2 if paired else ""])

    def run_trim(self, adapter):
        self.config["program"]["bfqutils"]["sequencing_adapter"] = adapter
        self.config_path.write_text(yaml.safe_dump(self.config))
        command = ["snakemake", "-s", str(self.workflow),
                   "--directory", str(self.root), "--configfile", str(self.config_path),
                   "--cores", "3", "--shared-fs-usage", "input-output", "persistence",
                   "software-deployment", "sources", "storage-local-copies",
                   "--rerun-incomplete", str(self.target)]
        result = subprocess.run(command, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stdout + result.stderr)
        return trimmed_sequence(self.target)

    def test_custom_adapter_and_restart(self):
        fragment = FRAGMENT[:40]
        fastq(self.r1, fragment + CUSTOM_ADAPTER)
        self.samples()
        # A wrong adapter leaves the extra sequence. Changing only the adapter
        # must rerun trimming and recover the exact original fragment.
        self.assertNotEqual(self.run_trim(DEFAULT_ADAPTER), fragment)
        self.assertEqual(self.run_trim(CUSTOM_ADAPTER), fragment)

    def test_default_adapter(self):
        fragment = FRAGMENT[:40]
        fastq(self.r1, fragment + DEFAULT_ADAPTER)
        self.samples()
        self.assertEqual(self.run_trim(DEFAULT_ADAPTER), fragment)

    def test_paired_merge_ignores_adapter_option(self):
        reverse = FRAGMENT.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        fastq(self.r1, FRAGMENT[:45], "/1")
        fastq(self.r2, reverse[:45], "/2")
        self.samples(paired=True)
        self.assertEqual(self.run_trim(CUSTOM_ADAPTER), FRAGMENT)


if __name__ == "__main__":
    missing = [tool for tool in ("snakemake", "make") if shutil.which(tool) is None]
    if missing:
        raise SystemExit("Required test tools missing: " + ", ".join(missing))
    unittest.main()
