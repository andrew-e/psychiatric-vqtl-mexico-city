#!/usr/bin/env python3
"""Stand-in for ldak6.2.drm in offline tests.

Validates the arguments the pipeline passes, against what the consortium's
2_vQTL_GWAS.sh and the LDAK DRM page require, then writes DRM output files
with one row per .bim variant (LDAK 6.2 DRM header; deterministic pseudo P values).
It is NOT LDAK: it checks orchestration and file formats, not statistics.
"""

import hashlib
import os
import sys


def fail(msg):
    sys.stderr.write("fake_ldak: %s\n" % msg)
    sys.exit(2)


def main(argv):
    if len(argv) % 2:
        fail("options must come in --flag value pairs: %r" % argv)
    opts = {}
    for k, v in zip(argv[0::2], argv[1::2]):
        if not k.startswith("--"):
            fail("unexpected token %s" % k)
        opts[k[2:]] = v
    for req in ("linear", "bfile", "keep", "pheno", "pheno-name", "DRM", "max-threads",
                "exclude-long-alleles", "relatives"):
        if req not in opts:
            fail("missing --%s" % req)
    if opts["DRM"] not in ("AUTOSOMES", "CHRX"):
        fail("--DRM must be AUTOSOMES or CHRX")
    if opts["exclude-long-alleles"] != "YES":
        fail("--exclude-long-alleles should be YES")
    for ext in ("bed", "bim", "fam"):
        if not os.path.exists(opts["bfile"] + "." + ext):
            fail("missing %s.%s" % (opts["bfile"], ext))
    with open(opts["keep"]) as fh:
        keep = [l.split() for l in fh if l.strip()]
    if any(r[0].startswith("#") for r in keep) or any(len(r) < 2 for r in keep):
        fail("--keep must be headerless FID IID")
    with open(opts["pheno"]) as fh:
        header = fh.readline().split()
    if header[:2] != ["FID", "IID"] or opts["pheno-name"] not in header:
        fail("--pheno header must be FID IID ... containing %s" % opts["pheno-name"])
    if ("covar" in opts) != ("covar-numbers" in opts):
        fail("--covar and --covar-numbers go together")
    if "covar" in opts:
        with open(opts["covar"]) as fh:
            cheader = fh.readline().split()
        if cheader[:2] != ["FID", "IID"]:
            fail("--covar header must start FID IID")
        lo, _, hi = opts["covar-numbers"].partition("-")
        if int(hi or lo) > len(cheader) - 2:
            fail("--covar-numbers %s beyond the %d covariates" % (opts["covar-numbers"], len(cheader) - 2))
    with open(opts["relatives"]) as fh:
        for line in fh:
            if len(line.split()) != 5:
                fail("--relatives rows must be FID1 IID1 FID2 IID2 relatedness")
            float(line.split()[4])
    if opts["DRM"] == "CHRX":
        if opts.get("split-par") not in ("hg19", "hg38"):
            fail("CHRX needs --split-par hg19|hg38")
        if "chr" in opts:
            fail('LDAK 6.2 refuses "--chr" with "--DRM CHRX"')
        if opts["split-par"] != "hg38":
            fail("MCPS is GRCh38: expected --split-par hg38")
        if "sexfile" not in opts:
            fail("CHRX needs --sexfile")
        with open(opts["sexfile"]) as fh:
            if "Sex" not in fh.readline().split():
                fail("--sexfile needs a Sex column")
    with open(opts["bfile"] + ".bim") as fh:
        bim = [l.split() for l in fh if l.strip()]

    def rows():
        for chrom, vid, _, pos, a1, a2 in bim:
            h = int(hashlib.md5(vid.encode()).hexdigest()[:8], 16)
            p = (h % 1000000 + 1) / 1000001.0
            yield "%s\t%s\t%s\t%.4f\t%.4f\t%.6g" % (vid, a1, a2, (h % 200 - 100) / 1000.0, 0.01, p)

    # Header as written by LDAK 6.2 (Old_Source_Code/Source_ldak6.2.zip, singleh.c), which is
    # what the consortium's 3_FormatResults.R expects. LDAK 7.01 renamed Predictor to SNP:
    # FAKE_LDAK_STYLE=ldak7 writes that header instead.
    idcol = "SNP" if os.environ.get("FAKE_LDAK_STYLE") == "ldak7" else "Predictor"
    outs = ["all"] if opts["DRM"] == "AUTOSOMES" else ["males", "females"]
    for part in outs:
        with open("%s.DRM.%s" % (opts["linear"], part), "w") as fh:
            fh.write("Chromosome\t" + idcol + "\tBasepair\tA1\tA2\tEffect_LIN\tSE_LIN\tZ_LIN\tP_LIN\t"
                     "Effect_ADD\tSE_ADD\tZ_ADD\tP_ADD\tEffect_DOM\tSE_DOM\tZ_DOM\tP_DOM\tCHISQ_GEN\tP_GEN\t"
                     "A1_Freq\tn\tn_A1A1\tn_A1A2\tn_A2A2\tn_NA\tVar_A1A1\tVar_A1A2\tVar_A2A2\n")
            for (chrom, vid, _, pos, a1, a2), r in zip(bim, rows()):
                p = r.split("\t")[5]
                fh.write("\t".join([chrom, vid, pos, a1, a2, "0.01", "0.01", "1", p, "0.01", "0.01", "1", p,
                                    "0", "0.01", "0", "1", "1", p, "0.3", "1000", "90", "420", "490", "0",
                                    "1", "1", "1"]) + "\n")
    with open(opts["linear"] + ".progress", "w") as fh:
        fh.write("fake ldak done; covar-numbers=%s\n" % opts.get("covar-numbers", "none"))


if __name__ == "__main__":
    main(sys.argv[1:])
