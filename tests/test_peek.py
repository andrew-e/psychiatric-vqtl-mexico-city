"""Tests for dx/01_peek_formats.py, run against tests/dx_stub.py and small
fixture files built here (a bgzip-style VCF, BGEN and PGEN headers, a .bim and
.bed pair, an INFO file, and participant-level files that must never be read).

    python3 -m unittest discover -s tests -v
"""

import gzip
import json
import os
import shutil
import struct
import subprocess
import sys
import tempfile
import unittest

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
sys.path.insert(0, os.path.join(REPO, "dx"))
import importlib.util  # noqa: E402

_spec = importlib.util.spec_from_file_location("peek", os.path.join(REPO, "dx", "01_peek_formats.py"))
peek = importlib.util.module_from_spec(_spec)
_spec.loader.exec_module(peek)

SECRET = "SECRET_PARTICIPANT_ID"
VCF_META = "\n".join([
    "##fileformat=VCFv4.2",
    "##filedate=2021.4.1",
    "##source=Minimac4.v1.0.2",
    "##contig=<ID=chr1,length=248956422>",
    "##contig=<ID=chr22,length=50818468>",
    '##INFO=<ID=AF,Number=1,Type=Float,Description="Estimated Alternate Allele Frequency">',
    '##INFO=<ID=R2,Number=1,Type=Float,Description="Estimated Imputation Accuracy (R-square)">',
    '##INFO=<ID=TYPED,Number=0,Type=Flag,Description="Marker was genotyped">',
    '##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">',
    '##FORMAT=<ID=DS,Number=1,Type=Float,Description="Estimated Alternate Allele Dosage">',
])


def bgzip_like(text, chunk=120):
    """Concatenated gzip members, as BGZF writes them."""
    raw = text.encode()
    return b"".join(gzip.compress(raw[i:i + chunk]) for i in range(0, len(raw), chunk))


def make_fixtures(d):
    chrom_line = "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(
        "%s_%d" % (SECRET, i) for i in range(50))
    record = "chr22\t16050075\tchr22:16050075:A:G\tA\tG\t.\tPASS\tAF=0.01;R2=0.8\tGT:DS\t" + "\t".join(["0|0:0.0"] * 50)
    with open(os.path.join(d, "chr22.dose.vcf.gz"), "wb") as fh:
        fh.write(bgzip_like(VCF_META + "\n" + chrom_line + "\n" + record + "\n"))
    with open(os.path.join(d, "chr22.info.gz"), "wb") as fh:
        fh.write(gzip.compress(b"SNP\tREF(0)\tALT(1)\tALT_Frq\tMAF\tAvgCall\tRsq\tGenotyped\n"
                               b"chr22:16050075:A:G\tA\tG\t0.01\t0.01\t0.99\t0.80\tImputed\n"))
    bim = ["1\trs%d\t0\t%d\tA\tG" % (i, 1000 + i) for i in range(6)]
    bim += ["22\trs%d\t0\t%d\tC\tT" % (i, 2000 + i) for i in range(6, 9)]
    bim += ["X\trs9\t0\t3000\tG\tA"]
    with open(os.path.join(d, "mcps_gsa_qc.bim"), "w") as fh:
        fh.write("\n".join(bim) + "\n")
    with open(os.path.join(d, "mcps_gsa_qc.bed"), "wb") as fh:   # 13 samples -> 4 bytes per variant
        fh.write(b"\x6c\x1b\x01" + b"\x00" * (4 * 10))
    with open(os.path.join(d, "mcps_gsa_qc.fam"), "w") as fh:
        fh.write("%s 1 0 0 1 -9\n" % SECRET)
    flags = 1 | (2 << 2) | (1 << 31)
    with open(os.path.join(d, "chr22.bgen"), "wb") as fh:
        fh.write(struct.pack("<IIII", 20, 20, 1234, 5678) + b"bgen" + struct.pack("<I", flags) + b"\x00" * 64)
    with open(os.path.join(d, "mcps_wes_chr22.pgen"), "wb") as fh:
        fh.write(b"\x6c\x1b\x10" + struct.pack("<II", 999, 141046) + b"\x00" * 32)
    with open(os.path.join(d, "mcps_wes_chr22.pvar"), "w") as fh:
        fh.write("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\n22\t100\tv1\tA\tC\n")
    with open(os.path.join(d, "MCPS_user_guide.pdf"), "wb") as fh:
        fh.write(b"%PDF-1.4 fake guide")


class PeekEndToEnd(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.mkdtemp()
        self.data = os.path.join(self.tmp, "data")
        os.makedirs(self.data)
        make_fixtures(self.data)
        self.bin = os.path.join(self.tmp, "bin")
        os.makedirs(self.bin)
        with open(os.path.join(self.bin, "dx"), "w") as fh:
            fh.write('#!/bin/sh\nexec "%s" "%s" "$@"\n' % (sys.executable, os.path.join(HERE, "dx_stub.py")))
        os.chmod(os.path.join(self.bin, "dx"), 0o755)
        self.log = os.path.join(self.tmp, "calls.jsonl")
        self.env = dict(os.environ, PATH=self.bin + os.pathsep + os.environ["PATH"],
                        STUB_DATA_DIR=self.data, STUB_CALL_LOG=self.log)
        self.inv = os.path.join(self.tmp, "inv")
        p = subprocess.run(["bash", os.path.join(REPO, "dx", "00_inventory.sh"), "2025-087_GibranHemani", self.inv],
                           env=self.env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)
        self.assertEqual(p.returncode, 0, p.stderr)
        open(self.log, "w").close()        # only log calls made by the peek

    def tearDown(self):
        shutil.rmtree(self.tmp)

    def run_peek(self, **extra):
        env = dict(self.env, **extra)
        return subprocess.run([sys.executable, os.path.join(REPO, "dx", "01_peek_formats.py"), self.inv],
                              env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, universal_newlines=True)

    def calls(self):
        with open(self.log) as fh:
            return [json.loads(l) for l in fh if l.strip()]

    def test_reads_formats_and_never_touches_participant_files(self):
        p = self.run_peek()
        self.assertEqual(p.returncode, 0, p.stderr)
        with open(os.path.join(self.inv, "PEEK.md")) as fh:
            report = fh.read()
        # formats decoded
        self.assertIn("header complete; build GRCh38; INFO: AF, R2, TYPED; FORMAT: GT, DS", report)
        self.assertIn("1234 variants x 5678 samples; zlib, layout 2; sample IDs in file: True", report)
        self.assertIn("999 variants x 141046 samples (mode 0x10)", report)
        self.assertIn("10 variants; chromosomes: 1 (6), X (1), 22 (3)", report)
        self.assertIn("PLINK 1 BED, variant-major; implies 13-16 samples", report)
        self.assertIn("chr22:16050075:A:G\tA\tG\t0.01", report)          # INFO head
        self.assertTrue(os.path.exists(os.path.join(self.inv, "peek", "docs", "MCPS_user_guide.pdf")))
        # chr22 chosen over other chromosomes; archived chrX never fetched
        fetched_ids = [c[1].split(":")[1] for c in self.calls() if c[0] == "make_download_url"]
        with open(os.path.join(self.inv, "files.json")) as fh:
            objs = {item["id"]: item["describe"]["name"] for item in json.load(fh)}
        fetched_names = sorted(objs[f] for f in fetched_ids)
        self.assertIn("chr22.dose.vcf.gz", fetched_names)
        self.assertNotIn("chr1.dose.vcf.gz", fetched_names)
        for n in fetched_names:
            self.assertNotRegex(n, r"\.(fam|psam|sample|kin0|tsv)$")
            self.assertFalse(n.startswith("chrX"))
        # the sample-ID line never reaches disk
        for root, _, fns in os.walk(self.inv):
            for fn in fns:
                if fn.endswith(".pdf"):
                    continue
                with open(os.path.join(root, fn), errors="replace") as fh:
                    self.assertNotIn(SECRET, fh.read(), "participant ID leaked into %s" % fn)
        # participant-level files are listed as skipped
        self.assertIn("Not read by design", report)
        self.assertRegex(report, r"\| \.fam \| 1 \|")

    def test_download_restricted_project(self):
        p = self.run_peek(STUB_DL_BLOCKED="1")
        self.assertEqual(p.returncode, 0, p.stderr)
        with open(os.path.join(self.inv, "PEEK.md")) as fh:
            report = fh.read()
        self.assertIn("not read: download URL refused (PermissionDenied", report)
        self.assertIn("Total fetched: **0 B**", report)


class PeekParsers(unittest.TestCase):
    def test_vcf_meta_stops_at_chrom(self):
        summary, meta = peek.parse_vcf_meta(VCF_META + "\n#CHROM\tPOS\tX\n" + "chr22\t1\n")
        self.assertTrue(summary["complete"])
        self.assertEqual(summary["build"], "GRCh38")
        self.assertFalse(any(l.startswith("#CHROM") for l in meta))

    def test_vcf_meta_truncated(self):
        summary, _ = peek.parse_vcf_meta(VCF_META[:150])
        self.assertFalse(summary["complete"])

    def test_gunzip_prefix_handles_truncation(self):
        data = bgzip_like("A" * 1000 + "B" * 1000)
        out = peek.gunzip_prefix(data[: len(data) // 2])
        self.assertTrue(out.startswith(b"A" * 100))

    def test_bed_sample_range(self):
        self.assertEqual(peek.bed_sample_range(3 + 10 * 4, 10), (13, 16))
        self.assertIsNone(peek.bed_sample_range(3 + 41, 10))

    def test_grch37_detected(self):
        s, _ = peek.parse_vcf_meta("##contig=<ID=1,length=249250621>\n#CHROM\n")
        self.assertEqual(s["build"], "GRCh37")


if __name__ == "__main__":
    unittest.main()
