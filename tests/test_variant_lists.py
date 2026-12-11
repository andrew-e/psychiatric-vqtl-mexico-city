"""Unit tests for jobs/lib/variant_lists.py (no plink or R needed)."""

import os
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPT = os.path.join(HERE, "..", "jobs", "lib", "variant_lists.py")

HEADER = "alternate_ids rsid chromosome position alleleA alleleB minor_allele_frequency impute_info\n"
ROWS = [
    # chrom pos a1 a2 maf info
    ("22", 100, "G", "A", 0.2, 0.9),      # ordinary SNP: kept
    ("22", 200, "A", "C", 0.2, 0.9),      # multi-allelic site, both rows pass: both kept and flagged
    ("22", 200, "A", "T", 0.1, 0.9),
    ("22", 300, "A", "C", 0.2, 0.9),      # multi-allelic site, second row rare: one kept, still flagged
    ("22", 300, "A", "G", 0.004, 0.9),
    ("22", 400, "A", "C", 0.2, 0.9),      # multi-allelic site with an indel: SNP kept and flagged
    ("22", 400, "A", "AT", 0.3, 0.9),
    ("22", 500, "C", "T", 0.2, 0.9),      # same variant twice (either allele order): both dropped
    ("22", 500, "T", "C", 0.2, 0.9),
    ("22", 600, "G", "A", 0.2, 0.05),     # low INFO
]


def run(mode):
    d = tempfile.mkdtemp()
    stats = os.path.join(d, "snpstats.txt")
    with open(stats, "w") as fh:
        fh.write("# qctool\n" + HEADER)
        for c, p, a1, a2, maf, info in ROWS:
            vid = "%s:%d:%s:%s" % (c, p, a1, a2)
            fh.write("%s %s %s %d %s %s %g %g\n" % (vid, vid, c, p, a1, a2, maf, info))
    out = subprocess.run([sys.executable, SCRIPT, stats, d, "--info-min", "0.1", "--maf-min", "0.01",
                          "--multiallelic", mode], stdout=subprocess.PIPE, universal_newlines=True, check=True)

    def read(name):
        with open(os.path.join(d, name)) as fh:
            return [l.strip() for l in fh if l.strip()]
    return read, out.stdout


class VariantListsTest(unittest.TestCase):
    def test_keep_and_flag(self):
        read, rep = run("keep")
        self.assertEqual(read("chr22.extract"), ["chr22:100:G:A", "chr22:200:A:C", "chr22:200:A:T",
                                                 "chr22:300:A:C", "chr22:400:A:C"])
        self.assertEqual(read("multiallelic_chr22.txt"), ["SNP", "chr22:200:A:C", "chr22:200:A:T",
                                                          "chr22:300:A:C", "chr22:400:A:C"])
        self.assertEqual(len(read("INFO_chr22.txt")), 6)
        row = [l for l in rep.splitlines() if l.startswith("| 22 |")][0].split("|")[2:-1]
        # rows, multiallelic_rows, duplicate_rows, not_snp, missing, info_below, maf_below, kept, kept_multi
        self.assertEqual([int(x) for x in row], [10, 8, 2, 1, 0, 1, 1, 5, 4])

    def test_drop(self):
        read, rep = run("drop")
        self.assertEqual(read("chr22.extract"), ["chr22:100:G:A"])
        self.assertEqual(read("multiallelic_chr22.txt"), ["SNP"])
        self.assertIn("split multi-allelic sites dropped", rep)


if __name__ == "__main__":
    unittest.main()
