"""End-to-end and unit tests for dx/00_inventory.sh, run against tests/dx_stub.py.

    python3 -m unittest discover -s tests -v
"""

import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
SCRIPT = os.path.join(REPO, "dx", "00_inventory.sh")
sys.path.insert(0, os.path.join(REPO, "dx"))
import summarise_inventory as si  # noqa: E402


class InventoryScriptTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        # A `dx` executable on PATH that runs the stub
        self.bin = os.path.join(self.tmp, "bin")
        os.makedirs(self.bin)
        stub = os.path.join(self.bin, "dx")
        with open(stub, "w") as fh:
            fh.write('#!/bin/sh\nexec "%s" "%s" "$@"\n' % (sys.executable, os.path.join(HERE, "dx_stub.py")))
        os.chmod(stub, 0o755)

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def run_script(self, project="2025-087_GibranHemani", **env_extra):
        out = os.path.join(self.tmp, "inv")
        env = dict(os.environ, PATH=self.bin + os.pathsep + os.environ["PATH"], **env_extra)
        proc = subprocess.run(["bash", SCRIPT, project, out], env=env,
                              stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        return proc, out

    def read_summary(self, out):
        with open(os.path.join(out, "SUMMARY.md")) as fh:
            return fh.read()

    def test_full_run_writes_summary(self):
        proc, out = self.run_script()
        self.assertEqual(proc.returncode, 0, proc.stderr)
        s = self.read_summary(out)
        self.assertIn("project-STUB000000000000000001", s)        # exact-name match wins over *_old
        self.assertIn("Downloads are restricted", s)
        self.assertIn("Some files are archived", s)
        self.assertIn("`/Bulk/Empty` | 0 |", s)                      # empty folder still listed
        self.assertRegex(s, r"VCF/BCF \(\+index\) \| 46 \|.*\| 1-22 \+ X \|")
        self.assertRegex(s, r"Imputation INFO / R2 \| 23 \|")
        self.assertRegex(s, r"Relatedness / KING \| 1 \|")
        self.assertRegex(s, r"\| height \| 1 \| `participant.p60` Height")
        self.assertRegex(s, r"\| edu \| 1 \| `participant.p6` Educational achievement \[integer\] \(coding coding_6\)")
        self.assertRegex(s, r"\| dep \| 0 \| - \|")
        self.assertIn("MMSE total score", s)                         # flagged under other mental health
        self.assertIn("Total recorded price: 1.25", s)

    def test_never_prints_token_or_calls_dx_env(self):
        proc, out = self.run_script()
        with open(SCRIPT) as fh:
            body = fh.read()
        self.assertNotRegex(body, r'"\$DX" env\b')
        with open(os.path.join(out, "inventory.log")) as fh:
            self.assertNotIn("token", fh.read().lower())

    def test_logged_out_exits_with_instructions(self):
        proc, out = self.run_script(STUB_LOGGED_OUT="1")
        self.assertEqual(proc.returncode, 2)
        self.assertIn("dx login", proc.stderr)

    def test_fallback_without_pandas(self):
        proc, out = self.run_script(STUB_NO_PANDAS="1")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertTrue(os.path.exists(os.path.join(out, "datasets", "record-STUB000000000000000099", "fields.tsv")))
        s = self.read_summary(out)
        self.assertRegex(s, r"\| bmi \| \d+ \| `participant.p61` Weight")

    def test_project_id_skips_name_lookup(self):
        proc, out = self.run_script(project="project-STUB000000000000000001")
        self.assertEqual(proc.returncode, 0, proc.stderr)
        self.assertFalse(os.path.exists(os.path.join(out, "project_search.json")))


class HelperUnitTest(unittest.TestCase):
    def test_describe_chroms(self):
        names = ["chr%d.dose.vcf.gz" % c for c in range(1, 23)] + ["chrX.dose.vcf.gz"]
        self.assertEqual(si.describe_chroms(names), "1-22 + X")
        self.assertEqual(si.describe_chroms(["ukb22418_c5_b0_v2.bed", "ukb22418_c7_b0_v2.bed"]), "5,7")
        self.assertEqual(si.describe_chroms(["mcps_gsa_qc.bed"]), "-")
        partial = ["chr%d.bgen" % c for c in range(1, 22)]
        self.assertEqual(si.describe_chroms(partial), "21 autosomes (missing 22)")

    def test_age_pattern_does_not_match_stage_or_average(self):
        fields = [{"name": "p1", "title": "Cancer stage", "description": "", "folder": "", "entity": "p"},
                  {"name": "p2", "title": "Average sleep", "description": "", "folder": "", "entity": "p"},
                  {"name": "p3", "title": "Age at recruitment", "description": "", "folder": "", "entity": "p"}]
        hits = si.match_fields(fields, si.COVARIATE_PATTERNS["age"])
        self.assertEqual([h["name"] for h in hits], ["p3"])

    def test_human_size(self):
        self.assertEqual(si.human_size(512), "512 B")
        self.assertEqual(si.human_size(40_000_000_000), "37.3 GB")


if __name__ == "__main__":
    unittest.main()
