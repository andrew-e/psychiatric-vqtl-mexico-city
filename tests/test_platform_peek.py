"""Tests for dx/platform/peek_in_job.py and dx/02_platform_peek.sh, offline.

Simulated MCPS-like files are served by tests/dx_stub.py (`dx cat`). The tests
check that the report gets the numbers right and that no simulated ID ever
appears in it.

    python3 -m unittest discover -s tests -v
"""

import gzip
import os
import random
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
PEEK = os.path.join(REPO, "dx", "platform", "peek_in_job.py")
PROJ = "project-STUB000000000000000001"

N_BASE, N_GENO = 1500, 1400
PATIDS = ["%d" % (730000 + 7 * i) for i in range(N_BASE)]
RGC = ["MCPSRGN%06d" % (3000 + i) for i in range(N_BASE)]
MEXB = ["MEXB%06d" % (5000 + i) for i in range(N_BASE)]
LONG = ["MCPS_%s_%s" % (r, m) for r, m in zip(RGC, MEXB)]
PARENTS = [LONG[0], LONG[1]]

SNPSTATS_HEADER = ("alternate_ids rsid chromosome position alleleA alleleB comment HW_exact_p_value "
                   "HW_lrt_p_value alleleA_count alleleB_count alleleA_frequency alleleB_frequency "
                   "minor_allele_frequency minor_allele major_allele info impute_info missing_proportion "
                   "A B AA AB BB NULL total")
# chrom pos a b countA countB maf impute_info   ('info' column is always 0.99, so using it would be wrong)
SNPSTATS_ROWS = [
    ("1", 100, "A", "G", 2240, 560, 0.2, 0.05),     # fails all (INFO)
    ("1", 200, "C", "T", 2786, 14, 0.005, 0.5),     # MAC 14: fails all
    ("1", 300, "G", "A", 2778, 22, 0.008, 0.5),     # SOP only
    ("2", 400, "A", "C", 1960, 840, 0.3, 0.9),      # all filters
    ("2", 500, "A", "AT", 1960, 840, 0.3, 0.9),     # indel: all filters, not a SNP
    ("X", 600, "C", "G", 2660, 140, 0.05, 0.4),     # SOP, GitHub, INFO0.3
    ("X", 600, "C", "T", 2744, 56, 0.02, 0.2),      # same position (split multi-allelic): SOP, GitHub
    ("3", 700, "T", "C", 2000, 800, 0.29, "NA"),    # missing INFO
]


def write(d, fid, data, mode="w"):
    with open(os.path.join(d, fid), mode) as fh:
        fh.write(data)


def build(d):
    rng = random.Random(1)
    man = []

    def add(role, fid, name, data, mode="w"):
        write(d, fid, data, mode)
        man.append("%s\t%s\t%s" % (role, fid, name))

    add("readme_imputation", "file-readme", "imputation.README.txt", "TOPMed imputation, GRCh38.\nSamples QC2.\n")
    rows = ["PATID,YEAR_RECRUITED,MALE,AGE,COYOACAN,EDUGP,HEIGHT,WEIGHT,OTHER"]
    for i, p in enumerate(PATIDS):
        h = "" if i % 50 == 0 else ("250" if i == 7 else "%.1f" % rng.uniform(140, 185))
        rows.append("%s,%d,%d,%d,%d,%d,%s,%.1f,x" % (p, 1998 + i % 7, i % 2, 35 + i % 50, i % 2,
                                                       1 + i % 14, h, rng.uniform(45, 110)))
    add("baseline_csv", "file-baseline", "MCPS BASELINE.csv", "\n".join(rows) + "\n")
    add("resurvey_csv", "file-resurvey", "MCPS RESURVEY.csv",
        "PATID,R_MMSE\n" + "\n".join("%s,%d" % (p, 25) for p in PATIDS[:200]) + "\n")
    add("topmed_gt_pgen", "file-pgen", "x.GT.pgen", b"\x6c\x1b\x10" + struct.pack("<II", 5000, N_GENO) + b"\0" * 64, "wb")
    flags = 1 | (2 << 2) | (1 << 31)
    add("topmed_bgen", "file-bgen", "x.bgen",
        struct.pack("<IIII", 20, 20, 5000, N_GENO) + b"bgen" + struct.pack("<I", flags) + b"\0" * 64, "wb")
    add("topmed_gt_pvar", "file-pvar", "x.GT.pvar",
        "##fileformat=VCFv4.2\n##INFO=<ID=R2,Number=1,Type=Float,Description=\"Imputation R2\">\n"
        "#CHROM\tPOS\tID\tREF\tALT\tINFO\n" + "\n".join("chr1\t%d\tchr1:%d:A:G\tA\tG\tR2=0.9" % (i, i) for i in range(1, 6)) + "\n")
    add("topmed_gt_psam", "file-psam", "x.GT.COLLAB.psam",
        "#FID\tIID\tSEX\tRGCPID\n" + "\n".join("%s\t%s\t%d\t%s" % (p, p, 1 + i % 2, RGC[i])
                                                for i, p in enumerate(PATIDS[:N_GENO])) + "\n")
    add("topmed_sample", "file-sample", "x.COLLAB.sample",
        "ID_1 ID_2 missing sex\n0 0 0 D\n" + "\n".join("%s %s 0 %d" % (p, p, 1 + i % 2)
                                                        for i, p in enumerate(PATIDS[:N_GENO])) + "\n")
    snp = ["# qctool snp-stats", "# computed on QC2 samples", SNPSTATS_HEADER]
    for k, (c, pos, a, b, ca, cb, maf, info) in enumerate(SNPSTATS_ROWS):
        snp.append(" ".join(str(x) for x in [
            "id%d" % k, "rs%d" % k, c, pos, a, b, "NA", 0.5, 0.5, ca, cb, 0.5, 0.5, maf, b, a, 0.99, info,
            0.0, 0, 0, 0, 0, 0, 0, 1400]))
    add("topmed_snpstats", "file-snpstats", "x.snpstats.txt", "\n".join(snp) + "\n")
    add("gsa_bim", "file-gsabim", "gsa.bim", "1\trs1\t0\t100\tA\tG\n1\trs2\t0\t200\tC\tT\nX\trs3\t0\t300\tAT\tA\n")
    fam = []
    for i, l in enumerate(LONG[:1450]):
        pat = PARENTS[0] if i in (10, 11) else "0"
        mat = PARENTS[1] if i == 12 else "0"
        fam.append("%s %s %s %s %d -9" % (l, l, pat, mat, 1 + i % 2))
    add("gsa_fam", "file-gsafam", "gsa.fam", "\n".join(fam) + "\n")
    vcf = ("##fileformat=VCFv4.2\n##contig=<ID=chr1,length=248956422>\n"
           "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n"
           "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(LONG[:30]) + "\n"
           "chr1\t100\trs1\tA\tG\t.\tPASS\t.\tGT\t" + "\t".join(["0/0"] * 30) + "\n").encode()
    add("gsa_vcf", "file-gsavcf", "gsa.vcf.gz", b"".join(gzip.compress(vcf[i:i + 100]) for i in range(0, len(vcf), 100)), "wb")
    gh = "FID1 IID1 FID2 IID2 RT EZ Z0 Z1 Z2 PI_HAT PHE DST PPC RATIO"
    pis = [0.95, 0.5, 0.5, 0.25, 0.12, 0.05]
    genome = [gh] + ["%s %s %s %s UN NA 0 0 0 %.3f -1 0.9 1 2" % (LONG[2 * k], LONG[2 * k], LONG[2 * k + 1], LONG[2 * k + 1], v)
                     for k, v in enumerate(pis)]
    add("wes_genome_filtered", "file-genome", "x.FILTERED.genome", "\n".join(genome) + "\n")
    add("wes_genome_po", "file-genome-po", "x.parent-child.genome",
        "\n".join(genome[2:4]) + "\n")          # no header line
    add("wes_unrel_3rd", "file-unrel", "x.3rd_degree_unrelated", "\n".join("%s %s" % (l, l) for l in LONG[:1200]) + "\n")
    add("wes_fam_a", "file-wesfam", "x.FILTERED.fam", "\n".join(fam) + "\n")
    add("wes_eigenvec", "file-eigenvec", "x.eigenvec",
        "\n".join("%s %s %s" % (l, l, " ".join("%.4f" % rng.gauss(0, 1) for _ in range(20))) for l in LONG[:1300]) + "\n")
    add("wes_eigenval", "file-eigenval", "x.eigenval", "\n".join("%.2f" % (50 - i) for i in range(20)) + "\n")
    add("wes_ancestries", "file-anc", "x.samples_ancestries.txt",
        "Sample\tAncestry\n" + "\n".join("%s\t%s" % (l, "AMR" if i % 10 else "EUR") for i, l in enumerate(LONG[:1300])) + "\n")
    add("wes_pca_bim", "file-pcabim", "x.SNPs_used_for_PCA.bim", "1\trs1\t0\t100\tA\tG\n")
    add("wes_gender", "file-gender", "x.gender.txt", "sample\tgender\n" + "\n".join("%s\t%s" % (l, "M" if i % 2 else "F") for i, l in enumerate(LONG[:1300])) + "\n")
    write(d, "manifest.tsv", "# test manifest\n" + "\n".join(man) + "\n")


class PlatformPeekTest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.tmp = tempfile.mkdtemp()
        cls.data = os.path.join(cls.tmp, "data")
        os.makedirs(cls.data)
        build(cls.data)
        stub = os.path.join(cls.tmp, "dx")
        with open(stub, "w") as fh:
            fh.write('#!/bin/sh\nexec "%s" "%s" "$@"\n' % (sys.executable, os.path.join(HERE, "dx_stub.py")))
        os.chmod(stub, 0o755)
        cls.work = os.path.join(cls.tmp, "work")
        os.makedirs(cls.work)
        env = dict(os.environ, DX=stub, STUB_CAT_DIR=cls.data, PEEK_MIN_SET="100")
        cls.proc = subprocess.run([sys.executable, PEEK, PROJ, os.path.join(cls.data, "manifest.tsv")],
                                  cwd=cls.work, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                                  universal_newlines=True)
        with open(os.path.join(cls.work, "platform_peek.md")) as fh:
            cls.report = fh.read()

    @classmethod
    def tearDownClass(cls):
        shutil.rmtree(cls.tmp)

    def test_runs_cleanly(self):
        self.assertEqual(self.proc.returncode, 0, self.proc.stderr)
        self.assertNotIn("failed:**", self.report)

    def test_no_simulated_id_in_report(self):
        for ident in PATIDS + RGC + MEXB + LONG:
            self.assertNotIn(ident, self.report, "ID leaked: %s" % ident)
        self.assertEqual(self.proc.stdout.strip(), self.report.strip())   # log == saved report

    def test_headers_and_counts(self):
        r = self.report
        self.assertIn("PGEN mode 0x10; **5000 variants x 1400 samples**", r)
        self.assertIn("BGEN; **5000 variants x 1400 samples**; compression zlib; layout 2", r)
        self.assertIn("TOPMed imputation, GRCh38.", r)                     # README in full
        self.assertIn("`#CHROM` line has 39 columns (30 samples)", r)
        self.assertIn("##INFO=<ID=R2", r)
        self.assertIn("1500 rows, 9 columns", r)
        self.assertRegex(r, r"\| EDUGP \| 1: \d+, 10: \d+")
        self.assertIn("Implausible values, height <120 or >210 cm: 1", r)
        self.assertRegex(r, r"\| PATID \| ID column: 1500 values, 1500 distinct; templates `999999` \(1500\)")
        self.assertRegex(r, r"\| PAT \| ID column")                        # parent IDs never listed as levels

    def test_linkage_and_analysis_n(self):
        r = self.report
        self.assertIn("| topmed_gt_psam:IID | 1400 | 1400 |", r)
        self.assertIn("| gsa_fam:IID | 1450 | 0 | 0 |", r)
        self.assertIn("genotyped and in baseline: 1400", r)
        self.assertRegex(r, r"RGCPID.*\d+ / 1400", )                      # exome/GSA IDs embed the psam RGC ID

    def test_relationships(self):
        r = self.report
        self.assertIn("`x.FILTERED.genome`: 6 pairs, 12 distinct individuals", r)
        self.assertIn("PI_HAT 1st degree (0.354-0.9): 2 pairs", r)
        self.assertIn("PI_HAT 3rd degree (0.0884-0.177): 1 pairs", r)
        self.assertIn("`x.parent-child.genome`: 2 pairs", r)                # headerless file parsed
        self.assertRegex(r, r"\| Ancestry \| AMR: 1170, EUR: 130 \|")

    def test_snpstats_filter_counts(self):
        r = self.report
        self.assertIn("Detected: a1=alleleA, a2=alleleB, ca=alleleA_count, cb=alleleB_count, chrom=chromosome, "
                      "info=impute_info, maf=minor_allele_frequency, pos=position, total=total", r)
        self.assertIn("8 variant rows (7 SNPs); 1 rows repeat the previous chromosome:position", r)
        self.assertIn("| SOP: INFO>=0.1 and MAC>=20 | 5 | 4 | 2 |", r)
        self.assertIn("| GitHub: INFO>=0.1 and MAF>=0.01 | 4 | 3 | 2 |", r)
        self.assertIn("| INFO>=0.3 and MAF>=0.01 | 3 | 2 | 1 |", r)
        self.assertIn("| INFO>=0.8 and MAF>=0.01 | 2 | 1 | 0 |", r)
        self.assertIn("missing INFO or MAF: 1", r)


class LauncherTest(unittest.TestCase):
    def run_launcher(self, answer, **env_extra):
        tmp = tempfile.mkdtemp()
        self.addCleanup(shutil.rmtree, tmp)
        inv = os.path.join(tmp, "inventory", "20260101_000000")
        os.makedirs(inv)
        with open(os.path.join(inv, "project.json"), "w") as fh:
            fh.write('{"id": "%s"}' % PROJ)
        log = os.path.join(tmp, "calls.jsonl")
        stub = os.path.join(tmp, "dx")
        with open(stub, "w") as fh:
            fh.write('#!/bin/sh\nexec "%s" "%s" "$@"\n' % (sys.executable, os.path.join(HERE, "dx_stub.py")))
        os.chmod(stub, 0o755)
        env = dict(os.environ, DX=stub, INV_DIR=inv, STUB_CALL_LOG=log, **env_extra)
        p = subprocess.run(["bash", os.path.join(REPO, "dx", "02_platform_peek.sh")], input=answer,
                           env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        with open(log) as fh:
            calls = [__import__("json").loads(l) for l in fh if l.strip()]
        return p, inv, calls

    def test_accepting_launches_one_job_and_saves_report(self):
        p, inv, calls = self.run_launcher("y\n")
        self.assertEqual(p.returncode, 0, p.stderr)
        runs = [c for c in calls if c[0] == "run"]
        self.assertEqual(len(runs), 1)
        run = runs[0]
        self.assertNotIn("--project", run)
        self.assertEqual(run[run.index("--destination") + 1], PROJ + ":/analysis/peek")
        self.assertEqual(run[run.index("--cost-limit") + 1], "3")
        self.assertEqual(run[run.index("--instance-type") + 1], "mem1_ssd1_v2_x2")
        with open(os.path.join(inv, "platform_peek.job")) as fh:
            self.assertEqual(fh.read().strip(), "job-STUB0000000000000000001")
        with open(os.path.join(inv, "platform_peek.md")) as fh:
            self.assertIn("# MCPS platform peek", fh.read())
        self.assertIn("Job finished: done cost: 0.12", p.stdout)

    def test_declining_launches_nothing(self):
        tmp = tempfile.mkdtemp()
        try:
            inv = os.path.join(tmp, "inventory", "20260101_000000")
            os.makedirs(inv)
            with open(os.path.join(inv, "project.json"), "w") as fh:
                fh.write('{"id": "%s"}' % PROJ)
            log = os.path.join(tmp, "calls.jsonl")
            stub = os.path.join(tmp, "dx")
            with open(stub, "w") as fh:
                fh.write('#!/bin/sh\nexec "%s" "%s" "$@"\n' % (sys.executable, os.path.join(HERE, "dx_stub.py")))
            os.chmod(stub, 0o755)
            env = dict(os.environ, DX=stub, INV_DIR=inv, STUB_CALL_LOG=log)
            p = subprocess.run(["bash", os.path.join(REPO, "dx", "02_platform_peek.sh")], input="n\n",
                               env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
            self.assertEqual(p.returncode, 0, p.stderr)
            self.assertIn("Not launched.", p.stdout)
            self.assertIn("cost limit    $3", p.stdout)
            with open(log) as fh:
                calls = fh.read()
            self.assertNotIn('"run"', calls)
            self.assertNotIn('"upload"', calls)
        finally:
            shutil.rmtree(tmp)


if __name__ == "__main__":
    unittest.main()
