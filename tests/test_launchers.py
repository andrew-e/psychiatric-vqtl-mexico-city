"""Tests for the dx/ launchers (steps 10-50, status, collect, archive) with the stub dx.

Checks that each launcher asks before spending, launches exactly what it says
(instance, cost limit, destination, job command), refuses to run before its
prerequisites exist, and refuses to write over earlier outputs.

    python3 -m unittest tests.test_launchers -v
"""

import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
PROJ = "project-JFxPgBj03PvZ43bpvyzY6Q8B"

SAMPLES = ["/analysis/samples/idmap.tsv", "/analysis/samples/AMR.keep", "/analysis/samples/MCPS_pcs.tsv",
           "/analysis/samples/MCPS_sex.plink.txt", "/analysis/samples/MCPS.pairs"]
PHENO = ["/analysis/pheno/MCPS.vQTL.pheno", "/analysis/pheno/MCPS_covars.txt"]
VARIANTS = ["/analysis/variants/chr%s.extract" % c for c in list(range(1, 23)) + ["X"]]
GENO = ["/analysis/genotypes/MCPS_chr%s.bed" % c for c in list(range(1, 23)) + ["X"]]
LDAK = ["/analysis/tools/ldak6.2.drm"]


class LauncherTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, self.tmp)
        self.stub = os.path.join(self.tmp, "dx")
        with open(self.stub, "w") as fh:
            fh.write('#!/bin/sh\nexec "%s" "%s" "$@"\n' % (sys.executable, os.path.join(HERE, "dx_stub.py")))
        os.chmod(self.stub, 0o755)
        self.log = os.path.join(self.tmp, "calls.jsonl")

    def run_step(self, script, args=(), answer="y\n", existing=()):
        env = dict(os.environ, DX=self.stub, STUB_CALL_LOG=self.log, RUNS_DIR=os.path.join(self.tmp, "runs"),
                   STUB_EXISTING="\n".join(existing))
        p = subprocess.run(["bash", os.path.join(REPO, "dx", script)] + list(args), input=answer, env=env,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        calls = []
        if os.path.exists(self.log):
            with open(self.log) as fh:
                calls = [json.loads(l) for l in fh if l.strip()]
        return p, calls

    @staticmethod
    def runs(calls):
        out = []
        for c in calls:
            if c[0] == "run":
                d = {"cmd": next(x for x in c if x.startswith("-icmd="))[6:]}
                for flag in ("--instance-type", "--cost-limit", "--destination", "--name"):
                    d[flag] = c[c.index(flag) + 1]
                out.append(d)
        return out

    # ------------------------------------------------------------------ basics
    def test_declining_launches_nothing(self):
        for script in ("10_sample_qc_pca.sh", "30_variant_lists.sh"):
            p, calls = self.run_step(script, answer="n\n")
            self.assertEqual(p.returncode, 0, p.stderr)
            self.assertIn("Not launched.", p.stdout)
            self.assertFalse(self.runs(calls))
            self.assertFalse([c for c in calls if c[0] == "upload"])

    def test_step10_launch(self):
        p, calls = self.run_step("10_sample_qc_pca.sh")
        self.assertEqual(p.returncode, 0, p.stderr)
        [r] = self.runs(calls)
        self.assertEqual(r["--instance-type"], "mem2_ssd1_v2_x16")
        self.assertEqual(r["--cost-limit"], "15")
        self.assertEqual(r["--destination"], PROJ + ":/analysis/samples")
        self.assertIn("| tar -xz -C /tmp/pipeline && bash /tmp/pipeline/jobs/10_sample_qc_pca.sh", r["cmd"])
        uploads = [c for c in calls if c[0] == "upload"]
        self.assertEqual(len(uploads), 1)
        self.assertTrue(uploads[0][1].endswith(".tgz"))

    def test_bundle_contains_everything_jobs_need(self):
        import tarfile
        p, calls = self.run_step("30_variant_lists.sh")
        tgz = next(c[1] for c in calls if c[0] == "upload")
        with tarfile.open(tgz) as tf:
            names = set(tf.getnames())
        for f in ("jobs/common.sh", "jobs/lib/sample_qc.py", "jobs/lib/variant_lists.py",
                  "jobs/lib/format_results.py", "R/prepare_pheno.R", "config/mcps.env",
                  "config/long_range_ld_hg38.txt", "jobs/40_vqtl.sh"):
            self.assertIn(f, names)

    # ---------------------------------------------------------- prerequisites
    def test_step20_needs_step10(self):
        p, calls = self.run_step("20_phenotypes.sh")
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("run dx/10_sample_qc_pca.sh first", p.stderr)
        self.assertFalse(self.runs(calls))
        p, calls = self.run_step("20_phenotypes.sh", existing=SAMPLES)
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(self.runs(calls)[0]["--destination"], PROJ + ":/analysis/pheno")

    def test_step40_needs_ldak_and_genotypes(self):
        p, _ = self.run_step("40_vqtl.sh", existing=SAMPLES + PHENO + GENO)
        self.assertIn("run dx/35_upload_ldak.sh first", p.stderr)
        p, _ = self.run_step("40_vqtl.sh", existing=SAMPLES + PHENO + LDAK)
        self.assertIn("run dx/31_genotypes.sh 22 first", p.stderr)

    # ---------------------------------------------------------- overwrite guard
    def test_refuses_to_write_over_outputs(self):
        p, calls = self.run_step("10_sample_qc_pca.sh", existing=["/analysis/samples/AMR.keep"])
        self.assertNotEqual(p.returncode, 0)
        self.assertIn("bash dx/archive.sh /analysis/samples", p.stderr)
        self.assertFalse(self.runs(calls))
        p, calls = self.run_step("31_genotypes.sh", existing=SAMPLES + VARIANTS + ["/analysis/genotypes/MCPS_chr22.bed"])
        self.assertNotEqual(p.returncode, 0)
        self.assertFalse(self.runs(calls))

    # ------------------------------------------------------------- fan-out
    def test_step31_pilot_and_all(self):
        p, calls = self.run_step("31_genotypes.sh", existing=SAMPLES + VARIANTS)
        self.assertEqual(p.returncode, 0, p.stderr)
        [r] = self.runs(calls)
        self.assertTrue(r["cmd"].endswith("jobs/31_genotypes.sh '22'"))
        self.assertEqual(r["--cost-limit"], "6")
        open(self.log, "w").close()
        p, calls = self.run_step("31_genotypes.sh", ["all"], existing=SAMPLES + VARIANTS)
        self.assertEqual(p.returncode, 0, p.stderr)
        rs = self.runs(calls)
        self.assertEqual(len(rs), 23)
        self.assertIn("total cap $138", p.stdout)
        self.assertEqual(len([c for c in calls if c[0] == "upload"]), 1)   # one bundle for all jobs

    def test_step40_pilot_and_phenotype_quoting(self):
        ok = SAMPLES + PHENO + LDAK + GENO
        p, calls = self.run_step("40_vqtl.sh", existing=ok)
        self.assertEqual(p.returncode, 0, p.stderr)
        [r] = self.runs(calls)
        self.assertTrue(r["cmd"].endswith("jobs/40_vqtl.sh '22' 'bmi'"), r["cmd"])
        open(self.log, "w").close()
        p, calls = self.run_step("40_vqtl.sh", ["22", "edu height"], existing=ok)
        [r] = self.runs(calls)
        self.assertTrue(r["cmd"].endswith("jobs/40_vqtl.sh '22' 'edu height'"), r["cmd"])
        open(self.log, "w").close()
        p, calls = self.run_step("40_vqtl.sh", ["all"], existing=ok)
        rs = self.runs(calls)
        self.assertEqual(len(rs), 23)
        self.assertTrue(rs[-1]["cmd"].endswith("jobs/40_vqtl.sh 'X' 'edu height bmi'"), rs[-1]["cmd"])

    def test_step50_needs_vqtl_outputs(self):
        p, _ = self.run_step("50_format.sh")
        self.assertIn("run dx/40_vqtl.sh first", p.stderr)
        p, calls = self.run_step("50_format.sh", existing=["/analysis/vqtl/MCPS_bmi_AMR_chr22.DRM.all"])
        self.assertEqual(p.returncode, 0, p.stderr)
        self.assertEqual(self.runs(calls)[0]["--destination"], PROJ + ":/analysis/results")

    # ------------------------------------------------------------- helpers
    def test_archive_only_moves_pipeline_folders(self):
        p, calls = self.run_step("archive.sh", ["/Data/Baseline"])
        self.assertNotEqual(p.returncode, 0)
        self.assertFalse([c for c in calls if c[0] == "mv"])
        open(self.log, "w").close()
        p, calls = self.run_step("archive.sh", ["/analysis/samples"])
        self.assertEqual(p.returncode, 0, p.stderr)
        mv = [c for c in calls if c[0] == "mv"]
        self.assertEqual(len(mv), 1)
        self.assertTrue(mv[0][2].startswith(PROJ + ":/analysis/archive/"))

    def test_upload_ldak(self):
        binary = os.path.join(self.tmp, "ldak6.2.drm")
        with open(binary, "w") as fh:
            fh.write("binary")
        p, calls = self.run_step("35_upload_ldak.sh", [binary])
        self.assertEqual(p.returncode, 0, p.stderr)
        up = [c for c in calls if c[0] == "upload"]
        self.assertEqual(up[0][up[0].index("--path") + 1], PROJ + ":/analysis/tools/ldak6.2.drm")
        self.assertFalse(self.runs(calls))


if __name__ == "__main__":
    unittest.main()
