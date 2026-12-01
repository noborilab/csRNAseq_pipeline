"""Summits of TSS calls from a tag directory (workflow/scripts/tss_summits.sh)."""
import gzip
from pathlib import Path
import subprocess
import tempfile
import unittest

ROOT = Path(__file__).resolve().parents[2]
SCRIPT = ROOT / "workflow" / "scripts" / "tss_summits.sh"

# name, chromosome, 1-based 5' position, strand (0 = +, 1 = -), count, length
TAGS = {
    "c1": [
        ("", "c1", 100, 0, 2.0, 30),
        ("", "c1", 105, 0, 3.0, 30),
        ("", "c1", 105, 0, 1.0, 22),   # a second record at 105 adds to it: 4 there
        ("", "c1", 110, 1, 9.0, 30),   # other strand
        ("", "c1", 120, 0, 4.0, 30),   # ties with 105, which is lower
        ("", "c1", 180, 0, 6.0, 30),   # in the overlapping second call only
        ("", "c1", 300, 1, 5.0, 30),
        ("", "c1", 305, 1, 5.0, 30),
    ],
    "c2": [("", "c2", 50, 0, 1.0, 30)],
}
# BED: a + call over 100-120 sharing 120 with a second + call over 120-200, a - call,
# and a call with no reads.
BED = (
    "#tssClusterID\theader\n"
    "c1\t99\t120\tA\t10\t+\n"
    "c1\t119\t200\tB\t10\t+\n"
    "c1\t280\t320\tC\t10\t-\n"
    "c2\t500\t600\tD\t10\t+\n"
)
EXPECTED = [
    ["1", "105", "4", "core"],
    ["2", "180", "6", "core"],
    ["3", "300", "5", "core"],   # 300 and 305 tie on the - strand; the lower coordinate wins
    ["4", "550", "0", "core"],   # no reads: the centre of 501-600
]
# A caller table with csrnatss's Tier column, matched on the BED name.
TABLE = ("#tssClusterID\tchr\tstart\tend\tstrand\tTier\n"
         "B\tc1\t120\t200\t+\tsensitive\nA\tc1\t100\t120\t+\tcore\n"
         "C\tc1\t281\t320\t-\tcore\nD\tc2\t501\t600\t+\tsensitive\n")


def write_tagdir(path: Path, compress: bool) -> None:
    path.mkdir()
    (path / "tagInfo.txt").write_text("name\tUnique Positions\tTotal Tags\n")
    for chrom, rows in TAGS.items():
        text = "".join("\t".join(str(x) for x in r) + "\n" for r in rows)
        if compress:
            with gzip.open(path / f"{chrom}.tags.tsv.gz", "wt") as handle:
                handle.write(text)
        else:
            (path / f"{chrom}.tags.tsv").write_text(text)


class TssSummitTests(unittest.TestCase):
    def run_summits(self, compress: bool, table: str = None):
        with tempfile.TemporaryDirectory() as directory:
            root = Path(directory)
            write_tagdir(root / "td", compress)
            (root / "calls.bed").write_text(BED)
            args = ["bash", str(SCRIPT), str(root / "calls.bed"), str(root / "td")]
            if table is not None:
                (root / "tss.txt").write_text(table)
                args.append(str(root / "tss.txt"))
            out = subprocess.run(args, check=True, capture_output=True, text=True).stdout
            return [line.split("\t") for line in out.splitlines()]

    def test_plain(self):
        self.assertEqual(self.run_summits(False), EXPECTED)

    def test_gzipped(self):
        self.assertEqual(self.run_summits(True), EXPECTED)

    def test_tiers(self):
        got = self.run_summits(False, TABLE)
        self.assertEqual([r[3] for r in got], ["core", "sensitive", "core", "sensitive"])
        self.assertEqual([r[:3] for r in got], [r[:3] for r in EXPECTED])

    def test_table_without_tiers(self):
        table = TABLE.replace("\tTier", "\tOther")
        self.assertEqual(self.run_summits(False, table), EXPECTED)


if __name__ == "__main__":
    unittest.main()
