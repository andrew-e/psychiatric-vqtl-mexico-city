"""End-to-end test of jobs 10-50 on a simulated MCPS-like project (offline).

Runs every job script from an unpacked code bundle (as the DNAnexus jobs do),
with the simulated project as the mount and each job's outputs copied into the
project folder its launcher targets, as Swiss Army Knife uploads them. Uses
real plink2, PLINK 1.9 and R; LDAK is replaced by tests/fake_ldak.py.
Skips when those tools are missing (e.g. on a laptop without plink2).

    python3 -m unittest tests.test_pipeline_e2e -v
"""

import csv
import gzip
import json
import os
import re
import shutil
import subprocess
import sys
import tarfile
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
PLINK1 = shutil.which("plink1.9") or shutil.which("plink")
TOOLS = shutil.which("plink2") and PLINK1 and shutil.which("Rscript")

try:
    import numpy as np
except ImportError:      # numpy is only needed for the residual check
    np = None


@unittest.skipUnless(TOOLS, "needs plink2, PLINK 1.9 and Rscript")
class PipelineE2E(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.mnt = os.path.join(cls.tmp, "mnt")
        subprocess.run([sys.executable, os.path.join(HERE, "sim", "make_sim.py"), cls.mnt],
                       check=True, stdout=subprocess.DEVNULL)
        with open(os.path.join(cls.mnt, "sim_truth.json")) as fh:
            cls.truth = json.load(fh)
        # unpack the job code the way the job command does
        bundle = os.path.join(cls.tmp, "bundle.tgz")
        with tarfile.open(bundle, "w:gz") as tf:
            for d in ("jobs", "R", "config"):
                tf.add(os.path.join(REPO, d), arcname=d)
        cls.code = os.path.join(cls.tmp, "pipeline")
        with tarfile.open(bundle) as tf:
            tf.extractall(cls.code)
        tools = os.path.join(cls.mnt, "analysis", "tools")
        os.makedirs(tools)
        ldak = os.path.join(tools, "ldak6.2.drm")
        with open(ldak, "w") as fh:
            fh.write('#!/bin/sh\nexec "%s" "%s" "$@"\n' % (sys.executable, os.path.join(HERE, "fake_ldak.py")))
        os.chmod(ldak, 0o755)
        cls.reports = {}
        cls.run_job("10_sample_qc_pca.sh", "samples")
        cls.run_job("20_phenotypes.sh", "pheno")
        cls.run_job("30_variant_lists.sh", "variants")
        for c in ("22", "X"):
            cls.run_job("31_genotypes.sh", "genotypes", c)
        for c in ("22", "X"):
            cls.run_job("40_vqtl.sh", "vqtl", c)
        cls.run_job("50_format.sh", "results")

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    @classmethod
    def run_job(cls, script, dest, *args):
        out = os.path.join(cls.tmp, "out", script + "_".join(args))
        os.makedirs(out)
        env = dict(os.environ, MNT=cls.mnt, SCRATCH=os.path.join(cls.tmp, "scratch", script + "_".join(args)),
                   PLINK1=PLINK1, THREADS="2", MEM_MB="2000", PCA_MODE="exact")
        p = subprocess.run(["bash", os.path.join(cls.code, "jobs", script)] + list(args), cwd=out, env=env,
                           stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        if p.returncode != 0:
            raise AssertionError("%s %s failed:\n%s\n%s" % (script, args, p.stdout[-3000:], p.stderr[-3000:]))
        cls.reports[(script,) + args] = p.stdout
        target = os.path.join(cls.mnt, "analysis", dest)
        os.makedirs(target, exist_ok=True)
        for f in os.listdir(out):                       # Swiss Army Knife uploads the working dir
            shutil.copy(os.path.join(out, f), target)

    def path(self, *parts):
        return os.path.join(self.mnt, "analysis", *parts)

    def table(self, *parts, sep="\t"):
        with open(self.path(*parts)) as fh:
            return list(csv.DictReader(fh, delimiter=sep))

    # ------------------------------------------------------------------ job 10
    def test_sample_qc_waterfall(self):
        reasons = {}
        for r in self.table("samples", "sample_exclusions.tsv"):
            reasons[r["reason"]] = reasons.get(r["reason"], 0) + 1
        t = self.truth
        self.assertEqual(reasons.get("call rate below 0.95"), t["low_callrate"])
        self.assertEqual(reasons.get("genetic sex differs from reported"), t["sex_mismatch"])
        self.assertGreaterEqual(reasons.get("ambiguous genetic sex", 0), t["ambiguous"])
        self.assertEqual(reasons.get("duplicate"), t["duplicates"])
        self.assertEqual(reasons.get("no exome ancestry assignment"), t["no_exome"])
        self.assertEqual(reasons.get("ancestry class EUR", 0) + reasons.get("ancestry class AFR", 0), t["non_amr"])
        with open(self.path("samples", "AMR.keep")) as fh:
            keep = [l.split()[1] for l in fh if not l.startswith("#")]
        linked = t["n_geno"] - t["unlinked"]
        self.assertEqual(len(keep), linked - sum(reasons.values()))
        self.assertIn("| No PATID token | %d |" % t["unlinked"], self.reports[("10_sample_qc_pca.sh",)])

    def test_relaxed_female_sex_cutoff(self):
        # women with F between 0.2 and 0.5 are kept, and the report shows the F spread
        with open(self.path("samples", "AMR.keep")) as fh:
            keep = set(l.split()[1] for l in fh if not l.startswith("#"))
        for name in self.truth["high_f_female_names"]:
            self.assertIn(name, keep)
        rep = self.reports[("10_sample_qc_pca.sh",)]
        self.assertIn("female F < 0.5, male F > 0.8", rep)
        self.assertIn("| F | Reported female | Reported male |", rep)
        m = re.search(r"Reported women with 0.2 <= F < 0.5 .*: (\d+)\.", rep)
        self.assertIsNotNone(m)
        self.assertGreaterEqual(int(m.group(1)), self.truth["high_f_female"])

    def test_pcs_projection_and_pairs(self):
        rep = self.reports[("10_sample_qc_pca.sh",)]
        rs = [float(l.split("|")[2]) for l in rep.splitlines() if re.match(r"\| PC\d+ \|", l)]
        self.assertEqual(len(rs), 10)
        self.assertTrue(all(abs(r) > 0.99 for r in rs), rs)
        pcs = self.table("samples", "MCPS_pcs.tsv")
        self.assertEqual(list(pcs[0].keys())[:3], ["FID", "IID", "PC1"])
        with open(self.path("samples", "AMR.keep")) as fh:
            keep = set(l.split()[1] for l in fh if not l.startswith("#"))
        self.assertEqual(set(r["IID"] for r in pcs), keep)
        with open(self.path("samples", "MCPS.pairs")) as fh:
            pairs = [l.split() for l in fh]
        self.assertTrue(pairs)
        for f1, i1, f2, i2, rel in pairs:
            self.assertEqual((f1, f2), (i1, i2))
            self.assertIn(i1, keep)
            self.assertIn(i2, keep)
            self.assertTrue(0.1 <= float(rel) <= 0.9)

    # ------------------------------------------------------------------ job 20
    def test_phenotypes_match_independent_fit(self):
        if np is None:
            self.skipTest("numpy not installed")
        pc = self.table("pheno", "MCPS_pheno_covar.txt")
        res = {r["IID"]: r for r in self.table("pheno", "MCPS.vQTL.pheno")}
        for ph in ("edu", "height", "bmi"):
            rows = [r for r in pc if r[ph] != "NA"]
            sex = np.array([float(r["Sex"]) for r in rows])
            age = np.array([float(r["age"]) for r in rows])
            X = [np.ones(len(rows)), sex, age, age ** 2, sex * age, sex * age ** 2]
            X += [np.array([float(r["PC%d" % k]) for r in rows]) for k in range(1, 11)]
            X = np.column_stack(X)
            y = np.array([float(r[ph]) for r in rows])
            beta, *_ = np.linalg.lstsq(X, y, rcond=None)
            e = y - X @ beta
            z = (e - e.mean()) / e.std(ddof=1)
            got = np.array([float(res[r["IID"]][ph]) for r in rows])
            self.assertLess(np.max(np.abs(got - z)), 1e-6, ph)
            self.assertEqual(sum(1 for r in res.values() if r[ph] == "NA"), len(pc) - len(rows))

    def test_phenotype_rules(self):
        pc = self.table("pheno", "MCPS_pheno_covar.txt")
        heights = [float(r["height"]) for r in pc if r["height"] != "NA"]
        self.assertTrue(all(h == int(h) and 120 <= h <= 210 for h in heights))
        self.assertTrue(all(12 <= float(r["bmi"]) <= 70 for r in pc if r["bmi"] != "NA"))
        self.assertTrue(set(float(r["edu"]) for r in pc if r["edu"] != "NA") <= {1, 7, 10, 13, 15, 19, 20})
        counts = {r["item"]: int(r["n"]) for r in self.table("pheno", "phenotype_counts.tsv")}
        self.assertEqual(counts["height_implausible_excluded"], self.truth["implausible"]["height"])
        self.assertEqual(counts["weight_implausible_excluded"], self.truth["implausible"]["weight"])
        stats = self.table("pheno", "MCPS_descStats.csv", sep=",")
        self.assertEqual(list(stats[0].keys()), ["phenotype", "Data", "N", "Mean", "Var", "SD", "Min", "Max",
                                                 "Skew", "Kurtosis", "NAs", "Mean_age", "SD_age", "N_male",
                                                 "N_female"])
        covars = self.table("pheno", "MCPS_covars.txt")
        self.assertEqual(set(r["Sex"] for r in covars), {"1", "2"})

    # ------------------------------------------------------------- jobs 30-31
    def test_variant_lists_and_genotypes(self):
        for c in ("22", "X"):
            with open(self.path("variants", "chr%s.extract" % c)) as fh:
                listed = fh.read().split()
            with open(self.path("genotypes", "MCPS_chr%s.bim" % c)) as fh:
                bim = [l.split()[1] for l in fh]
            self.assertTrue(set(bim) <= set(listed))
            self.assertGreater(len(bim), 0)
            with open(self.path("genotypes", "MCPS_chr%s.fam" % c)) as fh:
                self.assertTrue(all(l.split()[4] in ("1", "2") for l in fh))
        self.assertTrue(os.path.exists(self.path("genotypes", "MCPS_chr22.hardy")))
        self.assertTrue(os.path.exists(self.path("genotypes", "MCPS_chrX.hardy.x")))
        with open(self.path("variants", "chr22.extract")) as fh:
            ids = fh.read().split()
        self.assertTrue(all(len(i.split(":")[2]) == 1 and len(i.split(":")[3]) == 1 for i in ids))

    def test_multiallelic_sites_kept_and_flagged(self):
        expected = self.truth["multiallelic_kept"]
        self.assertGreater(len(expected), 0)
        with open(self.path("variants", "multiallelic_chr22.txt")) as fh:
            listed = [l.strip() for l in fh][1:]
        self.assertEqual(sorted(listed), sorted(expected))
        with open(self.path("variants", "chr22.extract")) as fh:
            self.assertTrue(set(expected) <= set(fh.read().split()))
        with open(self.path("genotypes", "MCPS_chr22.bim")) as fh:
            bim = set(l.split()[1] for l in fh)
        positions = [i.rsplit(":", 2)[0] for i in bim]
        self.assertTrue(any(positions.count(p) > 1 for p in set(positions)))     # both rows kept somewhere
        with open(self.path("results", "MCPS_AMR.multiallelic_snps.txt")) as fh:
            flagged = [l.strip() for l in fh][1:]
        self.assertEqual(sorted(flagged), sorted(set(expected) & bim))
        self.assertIn("SNPs at split multi-allelic sites in the results", self.reports[("50_format.sh",)])
        self.assertIn("kept_multiallelic", self.reports[("30_variant_lists.sh",)])

    # ------------------------------------------------------------- jobs 40-50
    def test_ldak_covariates(self):
        for c in ("22", "X"):
            rep = self.reports[("40_vqtl.sh", c)]
            self.assertIn("LDAK covariates (--covar-numbers 1-12 of MCPS_covars.txt): Sex age PC1 PC2 PC3 "
                          "PC4 PC5 PC6 PC7 PC8 PC9 PC10.", rep)
            with open(self.path("vqtl", "MCPS_bmi_AMR_chr%s.progress" % c)) as fh:
                self.assertIn("covar-numbers=1-12", fh.read())

    def test_formatted_results(self):
        for ph in ("edu", "height", "bmi"):
            with gzip.open(self.path("results", "MCPS_%s_AMR.vqtl.txt.gz" % ph), "rt") as fh:
                rows = list(csv.DictReader(fh, delimiter="\t"))
            self.assertEqual(list(rows[0].keys())[0], "SNP")
            self.assertEqual(list(rows[0].keys())[-2:], ["HWE", "INFO"])
            self.assertTrue(all(r["HWE"] != "NA" and r["INFO"] != "NA" for r in rows))
            with gzip.open(self.path("results", "MCPS_%s_AMR.X_males.vqtl.txt.gz" % ph), "rt") as fh:
                self.assertNotIn("HWE", fh.readline().split())
            with gzip.open(self.path("results", "MCPS_%s_AMR.X_females.vqtl.txt.gz" % ph), "rt") as fh:
                self.assertIn("HWE", fh.readline().split())
        rep = self.reports[("50_format.sh",)]
        self.assertIn("BMI positive control", rep)
        self.assertIn("| P_LIN |", rep)

    def test_format_accepts_ldak7_header(self):
        # LDAK 7.01 calls the variant column "SNP" rather than 6.2's "Predictor"
        vq = os.path.join(self.tmp, "vqtl_ldak7")
        out = os.path.join(self.tmp, "results_ldak7")
        os.makedirs(vq)
        os.makedirs(out)
        for f in os.listdir(self.path("vqtl")):
            if ".DRM." in f:
                with open(self.path("vqtl", f)) as src, open(os.path.join(vq, f), "w") as dst:
                    head = src.readline().split("\t")
                    head[head.index("Predictor")] = "SNP"
                    dst.write("\t".join(head) + src.read())
        p = subprocess.run([sys.executable, os.path.join(self.code, "jobs", "lib", "format_results.py"),
                            "--vqtl-dir", vq, "--geno-dir", self.path("genotypes"),
                            "--variants-dir", self.path("variants"), "--cohort", "MCPS", "--ancestry", "AMR",
                            "--phenos", "bmi", "--chroms", "22 X", "--out-dir", out],
                           stdout=subprocess.PIPE, universal_newlines=True, check=True)
        self.assertIn("| P_LIN |", p.stdout)
        for name in ("MCPS_bmi_AMR.vqtl.txt.gz", "MCPS_bmi_AMR.X_females.vqtl.txt.gz",
                     "MCPS_bmi_AMR.X_males.vqtl.txt.gz"):
            with gzip.open(os.path.join(out, name), "rt") as a, gzip.open(self.path("results", name), "rt") as b:
                self.assertEqual(a.read(), b.read())

    # ----------------------------------------------------------------- privacy
    def test_reports_contain_no_participant_ids(self):
        with open(self.path("samples", "idmap.tsv")) as fh:
            ids = [tuple(l.split()) for l in fh][1:]
        text = "\n".join(self.reports.values())
        for f in os.listdir(self.path("results")) + os.listdir(self.path("samples")):
            if f.endswith("_report.md"):
                with open(os.path.join(self.path("results") if f.startswith("results") else self.path("samples"), f)) as fh:
                    text += fh.read()
        for name, patid in ids:
            self.assertNotIn(name, text)
            self.assertNotIn(patid, text)


if __name__ == "__main__":
    unittest.main()
