#!/usr/bin/env python3
"""Job 50: assemble per-chromosome LDAK DRM output into the consortium's files.

Same result as the consortium's scripts/3_FormatResults.R, done chromosome by
chromosome to keep memory low:
  * 'Predictor' renamed to 'SNP'
  * HWE  = MIDP from plink2 --hardy midp in the ancestry sample (.hardy autosomes,
           .hardy.x for chrX females; males get no HWE column, as in the R script)
  * INFO = imputation INFO (job-30 INFO_chr*.txt)
  * left joins: every DRM row kept, HWE/INFO NA when absent
Files:
  <cohort>_<pheno>_<anc>.vqtl.txt.gz
  <cohort>_<pheno>_<anc>.X_females.vqtl.txt.gz, <cohort>_<pheno>_<anc>.X_males.vqtl.txt.gz
  <cohort>_<anc>.multiallelic_snps.txt: SNPs in these files that sit at a split
           multi-allelic site (job-30 multiallelic_chr*.txt), for removal if wanted
Also prints a QC report: chromosomes present, rows, missing HWE/INFO, genomic
inflation (lambda) from the P column, P < 5e-8 counts, top variants, and the
minimum P in the FTO region (BMI positive control). Variant-level only.
"""

import argparse
import gzip
import os
from statistics import NormalDist, median

# LDAK DRM output (singleh.c in LDAK 6.2 and 7.01) has P_LIN, P_ADD, P_DOM and P_GEN;
# P_LIN (the linear DRM test) is used for QC. The variant ID column is "Predictor" in
# 6.2 and "SNP" in 7.01; both are handled below.
P_COLUMNS = ("P_LIN", "P", "Wald_P", "P_DRM", "Pvalue", "pvalue", "p")
LAMBDA_DENOM = 0.454936423119572    # median of chi-square(1)


def read_map(path, key_col, val_col):
    if not os.path.exists(path):
        return None
    out = {}
    with open(path) as fh:
        header = fh.readline().lstrip("#").split()
        k, v = header.index(key_col), header.index(val_col)
        for line in fh:
            parts = line.split()
            if parts:
                out[parts[k]] = parts[v]
    return out


def chrom_pos(snp):
    parts = snp.split(":")
    try:
        return parts[0].replace("chr", ""), int(parts[1])
    except (IndexError, ValueError):
        return None, None


class QC:
    def __init__(self, label):
        self.label, self.rows, self.no_hwe, self.no_info = label, 0, 0, 0
        self.p, self.top, self.fto_min, self.chroms = [], [], None, []
        self.p_name = None

    def add(self, snp, p, hwe, info, fto):
        self.rows += 1
        self.no_hwe += hwe == "NA"
        self.no_info += info == "NA"
        try:
            pv = float(p)
        except (TypeError, ValueError):
            return
        if not 0 < pv <= 1:
            return
        self.p.append(pv)
        self.top.append((pv, snp))
        if len(self.top) > 200:
            self.top = sorted(self.top)[:10]
        if fto:
            c, pos = chrom_pos(snp)
            if c == fto[0] and fto[1] <= pos <= fto[2]:
                self.fto_min = pv if self.fto_min is None else min(self.fto_min, pv)

    def lambda_gc(self):
        if not self.p:
            return None
        nd = NormalDist()
        chi = [nd.inv_cdf(1 - min(max(p, 1e-300), 1 - 1e-16) / 2) ** 2 for p in self.p]
        return median(chi) / LAMBDA_DENOM


def assemble(drm_files, hwe_files, info_files, out_path, qc, fto, with_hwe=True, multi=None, flagged=None):
    """drm_files etc: list of (chrom, path) in output order. SNPs in `multi` are added to `flagged`."""
    header_written = False
    pcol = None
    with gzip.open(out_path, "wt") as out:
        for (chrom, drm), hwe_path, info_path in zip(drm_files, hwe_files, info_files):
            hwe = read_map(hwe_path, "ID", "MIDP") if with_hwe else None
            if with_hwe and hwe is None:
                hwe = {}
            info = read_map(info_path, "SNP", "INFO") or {}
            qc.chroms.append(chrom)
            with open(drm) as fh:
                header = fh.readline().split()
                if "Predictor" in header:
                    header[header.index("Predictor")] = "SNP"
                if "SNP" not in header:
                    raise SystemExit("ERROR: no Predictor/SNP column in %s: %s" % (drm, header))
                si = header.index("SNP")
                pcol = next((header.index(c) for c in P_COLUMNS if c in header), None)
                qc.p_name = header[pcol] if pcol is not None else None
                cols = ["SNP"] + [h for i, h in enumerate(header) if i != si]
                if not header_written:
                    out.write("\t".join(cols + (["HWE"] if with_hwe else []) + ["INFO"]) + "\n")
                    header_written = True
                for line in fh:
                    parts = line.split()
                    if not parts:
                        continue
                    snp = parts[si]
                    rest = [x for i, x in enumerate(parts) if i != si]
                    h = hwe.get(snp, "NA") if with_hwe else None
                    i = info.get(snp, "NA")
                    out.write("\t".join([snp] + rest + ([h] if with_hwe else []) + [i]) + "\n")
                    if multi is not None and snp in multi:
                        flagged.add(snp)
                    qc.add(snp, parts[pcol] if pcol is not None else None, h if with_hwe else "", i, fto)
    return pcol is not None


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--vqtl-dir", required=True)
    ap.add_argument("--geno-dir", required=True)
    ap.add_argument("--variants-dir", required=True)
    ap.add_argument("--cohort", required=True)
    ap.add_argument("--ancestry", required=True)
    ap.add_argument("--phenos", required=True)
    ap.add_argument("--chroms", required=True)
    ap.add_argument("--fto", default="16:53701692-54158512")
    ap.add_argument("--out-dir", required=True)
    a = ap.parse_args(argv)

    fc, rng = a.fto.split(":")
    fto = (fc, int(rng.split("-")[0]), int(rng.split("-")[1]))
    autos = [c for c in a.chroms.split() if c != "X"]
    multi, multi_files = set(), 0
    for c in a.chroms.split():
        mp = os.path.join(a.variants_dir, "multiallelic_chr%s.txt" % c)
        if os.path.exists(mp):
            multi_files += 1
            with open(mp) as fh:
                multi.update(l.strip() for l in fh if l.strip() and l.strip() != "SNP")
    flagged = set()
    print("## Results files")
    print("")
    summaries = []
    for ph in a.phenos.split():
        base = "%s_%s_%s" % (a.cohort, ph, a.ancestry)
        drm = [(c, os.path.join(a.vqtl_dir, "%s_chr%s.DRM.all" % (base, c))) for c in autos]
        present = [(c, f) for c, f in drm if os.path.exists(f)]
        missing = [c for c, f in drm if not os.path.exists(f)]
        if present:
            qc = QC("%s autosomes" % ph)
            has_p = assemble(present,
                             [os.path.join(a.geno_dir, "%s_chr%s.hardy" % (a.cohort, c)) for c, _ in present],
                             [os.path.join(a.variants_dir, "INFO_chr%s.txt" % c) for c, _ in present],
                             os.path.join(a.out_dir, base + ".vqtl.txt.gz"), qc, fto,
                             multi=multi, flagged=flagged)
            summaries.append((base + ".vqtl.txt.gz", qc, missing, has_p))
        if "X" in a.chroms.split():
            for part, with_hwe in (("females", True), ("males", False)):
                f = os.path.join(a.vqtl_dir, "%s_chrX.DRM.%s" % (base, part))
                if not os.path.exists(f):
                    continue
                qc = QC("%s chrX %s" % (ph, part))
                name = "%s.X_%s.vqtl.txt.gz" % (base, part)
                has_p = assemble([("X", f)],
                                 [os.path.join(a.geno_dir, "%s_chrX.hardy.x" % a.cohort)],
                                 [os.path.join(a.variants_dir, "INFO_chrX.txt")],
                                 os.path.join(a.out_dir, name), qc, None, with_hwe=with_hwe,
                                 multi=multi, flagged=flagged)
                summaries.append((name, qc, [], has_p))

    print("| File | Chromosomes | Rows | HWE missing | INFO missing | P column | Lambda | P < 5e-8 | Min P |")
    print("|---|---|---|---|---|---|---|---|---|")
    for name, qc, missing, has_p in summaries:
        lam = qc.lambda_gc()
        print("| %s | %s%s | %d | %s | %d | %s | %s | %d | %s |" % (
            name, ",".join(qc.chroms), (" (missing %s)" % ",".join(missing)) if missing else "",
            qc.rows, "n/a" if "males" in name and "females" not in name else qc.no_hwe, qc.no_info,
            qc.p_name or "none", "%.3f" % lam if lam else "n/a", sum(1 for p in qc.p if p < 5e-8),
            "%.3g" % min(qc.p) if qc.p else "n/a"))
    print("")
    for name, qc, _, has_p in summaries:
        if not has_p:
            print("No P column recognised in %s (looked for %s)." % (name, ", ".join(P_COLUMNS)))
            continue
        top = sorted(qc.top)[:5]
        print("Top variants, %s: %s" % (name, "; ".join("%s P=%.3g" % (s, p) for p, s in top)))
        if name.startswith("%s_bmi_" % a.cohort) and ".X_" not in name:
            print("BMI positive control: minimum P in FTO (%s) = %s" % (
                a.fto, "%.3g" % qc.fto_min if qc.fto_min is not None else "no variants in region"))
    print("")
    mname = "%s_%s.multiallelic_snps.txt" % (a.cohort, a.ancestry)
    with open(os.path.join(a.out_dir, mname), "w") as fh:
        fh.write("SNP\n")
        for snp in sorted(flagged, key=lambda v: (chrom_sort(chrom_pos(v)[0]), chrom_pos(v)[1] or 0, v)):
            fh.write(snp + "\n")
    if multi_files:
        print("SNPs at split multi-allelic sites in the results (listed in %s): %d." % (mname, len(flagged)))
    else:
        print("No job-30 multiallelic_chr*.txt lists found; %s is empty." % mname)
    print("")


def chrom_sort(c):
    return (0, int(c), "") if c and c.isdigit() else (1, 0, c or "")


if __name__ == "__main__":
    main()
