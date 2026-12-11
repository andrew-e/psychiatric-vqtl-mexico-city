#!/usr/bin/env python3
"""Build a small simulated MCPS-like DNAnexus project tree for offline pipeline tests.

Mirrors the real project's paths and file formats (see config/mcps.env):
  /Data/Baseline/MCPS BASELINE.csv
  /Data/GSAv2-Chip/data/pVCF/...bed/bim/fam          (array genotypes, written directly)
  /Data/TOPMED-imputed/...GT.pgen/pvar/COLLAB.psam   (built with plink2 from a VCF)
  /Data/TOPMED-imputed/...snpstats.txt              (qctool snp-stats layout)
  /Data/WES/data/relationships/...                  (ancestry classes, PI_HAT pairs, unrelated)

Built-in quirks the pipeline must handle, with their expected effect recorded in
<root>/sim_truth.json: unlinked and non-baseline samples, low call rate, sex
mismatches, ambiguous genetic sex, a duplicate pair, samples without exome
data, non-AMR samples, implausible height/weight/BMI, multi-allelic sites,
indels and low-INFO variants. All IDs are invented.

Usage: python3 make_sim.py <root> [--seed N]   (needs plink2 on PATH)
"""

import argparse
import json
import os
import random
import subprocess
import sys

N_GENO = int(os.environ.get("SIM_N_GENO", "1200"))
N_BASELINE_ONLY = 100
CHR_SNPS = {"1": 300, "2": 300, "6": 300, "8": 300, "22": 400}
X_SNPS = 300


def name_of(i):
    return "MCPS_MCPSRGN%06d_MEXB%06d" % (100000 + i, 500000 + i)


def patid_of(i):
    return "MCPSRGN%06d" % (100000 + i)


def write_bed(prefix, samples, variants, geno):
    """PLINK 1 binary, variant-major. geno[v][s] = A1 count (0/1/2) or None."""
    code = {2: 0b00, 1: 0b10, 0: 0b11, None: 0b01}
    with open(prefix + ".bed", "wb") as fh:
        fh.write(bytes([0x6C, 0x1B, 0x01]))
        for g in geno:
            buf = bytearray((len(samples) + 3) // 4)
            for i, x in enumerate(g):
                buf[i // 4] |= code[x] << (2 * (i % 4))
            fh.write(bytes(buf))
    with open(prefix + ".bim", "w") as fh:
        for chrom, vid, pos, a1, a2 in variants:
            fh.write("%s\t%s\t0\t%d\t%s\t%s\n" % (chrom, vid, pos, a1, a2))
    with open(prefix + ".fam", "w") as fh:
        for s, sex in samples:
            fh.write("%s %s 0 0 %d -9\n" % (s, s, sex))


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("root")
    ap.add_argument("--seed", type=int, default=7)
    a = ap.parse_args(argv)
    rng = random.Random(a.seed)
    root = a.root
    truth = {}

    def path(rel):
        full = os.path.join(root, rel.lstrip("/"))
        os.makedirs(os.path.dirname(full), exist_ok=True)
        return full

    # ---- samples ---------------------------------------------------------------------
    pop = [0 if rng.random() < 0.7 else 1 for _ in range(N_GENO)]
    true_male = [rng.random() < 0.35 for _ in range(N_GENO)]
    low_callrate = set(range(10, 14))
    reported_flip = set(range(20, 25))        # baseline sex differs from genetics
    ambiguous_x = set(range(30, 32))          # ~15% heterozygous X: F about 0.65, ambiguous
    high_f_female = set(range(32, 35))        # women with F about 0.35: ambiguous at PLINK's 0.2,
                                              #   female (kept) at the 0.5 cutoff used here
    no_exome = set(range(40, 55))             # genotyped, no exome record
    non_amr = {i: ("EUR" if i < 68 else "AFR") for i in range(60, 72)}
    unlinked = {80, 81}                        # name carries a PATID not in baseline
    dup_pair = (90, 91)                        # PI_HAT 0.98
    for i in high_f_female:
        true_male[i] = False
    truth.update(high_f_female=len(high_f_female), high_f_female_names=[name_of(i) for i in sorted(high_f_female)])
    truth.update(low_callrate=len(low_callrate), sex_mismatch=len(reported_flip),
                 ambiguous=len(ambiguous_x), no_exome=len(no_exome), non_amr=len(non_amr),
                 unlinked=len(unlinked), duplicates=1)

    names = [name_of(i) for i in range(N_GENO)]
    for i in unlinked:
        names[i] = "MCPS_MCPSRGN%06d_MEXB%06d" % (900000 + i, 500000 + i)

    # ---- array genotypes ---------------------------------------------------------------
    variants, geno = [], []
    for chrom, n in CHR_SNPS.items():
        for k in range(n):
            pos = 1_000_000 + k * 50_000
            if chrom == "6":                       # first 40 SNPs inside the MHC exclusion range
                pos = 28_000_000 + k * 10_000 if k < 40 else 40_000_000 + k * 50_000
            freqs = [rng.uniform(0.05, 0.95), None]
            freqs[1] = min(0.95, max(0.05, freqs[0] + rng.choice([-0.3, 0.3]) * (k % 3 == 0)))
            g = []
            for i in range(N_GENO):
                f = freqs[pop[i]]
                x = (rng.random() < f) + (rng.random() < f)
                if i in low_callrate and rng.random() < 0.10:
                    x = None
                g.append(x)
            variants.append((chrom, "rs%s_%d" % (chrom, k), pos, "A", "G"))
            geno.append(g)
    for k in range(X_SNPS):
        f = rng.uniform(0.2, 0.8)
        g = []
        for i in range(N_GENO):
            if i in ambiguous_x:                   # ~15% heterozygous: F between 0.5 and 0.8
                x = 1 if rng.random() < 0.15 else 2 * (rng.random() < f)
            elif i in high_f_female:               # ~28% heterozygous: F between 0.2 and 0.5
                x = 1 if rng.random() < 0.28 else 2 * (rng.random() < f)
            elif true_male[i]:
                x = 2 * (rng.random() < f)
            else:
                x = (rng.random() < f) + (rng.random() < f)
            g.append(x)
        variants.append(("X", "rsX_%d" % k, 3_000_000 + k * 400_000, "C", "T"))
        geno.append(g)
    # like the real array: a few SNPs already coded XY (PAR), plus Y and MT
    for k in range(3):
        f = rng.uniform(0.2, 0.8)
        geno.append([(rng.random() < f) + (rng.random() < f) for _ in range(N_GENO)])
        variants.append(("XY", "rsXY_%d" % k, 200_000 + k * 100_000, "A", "G"))
    for k in range(5):
        geno.append([2 * (rng.random() < 0.3) if true_male[i] else None for i in range(N_GENO)])
        variants.append(("Y", "rsY_%d" % k, 3_000_000 + k * 100_000, "C", "T"))
    for k in range(3):
        geno.append([2 * (rng.random() < 0.4) for _ in range(N_GENO)])
        variants.append(("MT", "rsMT_%d" % k, 100 + k * 1000, "A", "G"))
    fam_sex = [1 if m else 2 for m in true_male]
    gsa = path("/Data/GSAv2-Chip/data/pVCF/MCPS_Freeze_150.GT_hg38.pVCF")
    write_bed(gsa, list(zip(names, fam_sex)), variants, geno)

    # ---- baseline CSV ------------------------------------------------------------------
    rows = []
    implausible = {"height": 0, "weight": 0}
    for i in list(range(N_GENO)) + list(range(N_GENO, N_GENO + N_BASELINE_ONLY)):
        if i in unlinked:
            continue
        male = true_male[i] if i < N_GENO else rng.random() < 0.35
        if i in reported_flip:
            male = not male
        h = rng.gauss(165 if male else 152, 7)
        w = rng.gauss(75, 12)
        if i in (100, 101):
            h, implausible["height"] = 101.3, implausible["height"] + 1
        if i == 102:
            w, implausible["weight"] = 18.0, implausible["weight"] + 1
        edu = "" if i % 97 == 0 else str(rng.randint(1, 14))
        height = "" if i % 61 == 0 else "%.1f" % h
        rows.append([patid_of(i), str(1998 + i % 7), "1" if male else "0", str(rng.randint(35, 90)),
                     str(i % 2), edu, height, "%.1f" % w, "x"])
    truth["implausible"] = implausible
    with open(path("/Data/Baseline/MCPS BASELINE.csv"), "w") as fh:
        fh.write("PATID,YEAR_RECRUITED,MALE,AGE,COYOACAN,EDUGP,HEIGHT,WEIGHT,OTHER\n")
        for r in rows:
            fh.write(",".join(r) + "\n")

    # ---- imputed genotypes (VCF -> pgen via plink2) and snpstats -------------------------
    tmp = path("/tmp_build/sim")
    recs = []        # (chrom, pos, ref, alt, info, freq)
    multi_kept = []  # IDs at split multi-allelic sites that pass INFO and MAF
    pos = 16_000_000
    for k in range(1500):
        pos += rng.randint(50, 400)
        kind = rng.random()
        if kind < 0.05:      # split multi-allelic site: two records at one position
            recs.append(("22", pos, "A", "C", 0.9, 0.2))
            # second allele common (both rows kept) or rare (only A>C kept, so the
            # position no longer repeats in the results: it must still be flagged)
            second = 0.1 if k % 2 else 0.004
            recs.append(("22", pos, "A", "T", 0.9, second))
            multi_kept.append("chr22:%d:A:C" % pos)
            if second >= 0.01:
                multi_kept.append("chr22:%d:A:T" % pos)
            continue
        if kind < 0.10:
            recs.append(("22", pos, "A", "AT", 0.9, 0.3))       # indel
            continue
        info = 0.05 if kind < 0.25 else rng.uniform(0.3, 1.0)
        freq = 0.004 if 0.25 <= kind < 0.35 else rng.uniform(0.02, 0.5)
        recs.append(("22", pos, "G", "A", info, freq))
    for k in range(300):
        recs.append(("X", 3_000_000 + k * 300_000, "C", "T", rng.uniform(0.3, 1.0), rng.uniform(0.05, 0.5)))
    # high-quality chr22 SNP with a large effect on BMI variance, for the format checks
    truth["records"] = len(recs)
    truth["multiallelic_kept"] = multi_kept

    vcf = tmp + ".vcf"
    with open(vcf, "w") as fh:
        fh.write("##fileformat=VCFv4.2\n##contig=<ID=22,length=50818468>\n##contig=<ID=X,length=156040895>\n")
        fh.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">\n')
        fh.write("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t" + "\t".join(names) + "\n")
        for chrom, p, ref, alt, info, f in recs:
            gts = []
            for i in range(N_GENO):
                if chrom == "X" and true_male[i]:
                    gts.append(str(int(rng.random() < f)))
                else:
                    gts.append("%d|%d" % (rng.random() < f, rng.random() < f))
            fh.write("%s\t%d\tchr%s:%d:%s:%s\t%s\t%s\t.\tPASS\t.\tGT\t%s\n" % (
                chrom, p, chrom, p, ref, alt, ref, alt, "\t".join(gts)))
    prefix = path("/Data/TOPMED-imputed/MCPS_Freeze_150.GT_hg38.pVCF.rgcpid.QC2.TOPMED_dosages")
    with open(tmp + ".sex", "w") as fh:
        fh.write("#FID\tIID\tSEX\n")
        for i, n in enumerate(names):
            fh.write("%s\t%s\t%d\n" % (n, n, fam_sex[i]))
    subprocess.run(["plink2", "--vcf", vcf, "--double-id", "--update-sex", tmp + ".sex", "--make-pgen",
                    "--out", prefix + ".GT"], check=True, stdout=subprocess.DEVNULL)
    os.rename(prefix + ".GT.psam", prefix + ".GT.COLLAB.psam")
    with open(prefix + ".GT.COLLAB.psam") as fh:
        lines = fh.read().splitlines()
    with open(prefix + ".GT.COLLAB.psam", "w") as fh:      # real file: FID IID SEX with SEX empty
        fh.write("#FID\tIID\tSEX\n")
        for l in lines[1:]:
            f = l.split()
            fh.write("%s\t%s\tNA\n" % (f[0], f[1]))
    with open(prefix + ".snpstats.txt", "w") as fh:
        fh.write("# Written by qctool (simulated)\n")
        fh.write("alternate_ids rsid chromosome position alleleA alleleB comment alleleA_count alleleB_count "
                 "alleleA_frequency alleleB_frequency minor_allele_frequency minor_allele major_allele info "
                 "impute_info missing_proportion A B AA AB BB NULL total\n")
        for chrom, p, ref, alt, info, f in recs:
            maf = min(f, 1 - f)
            nb = 2 * N_GENO * f
            vid = "%s:%d:%s:%s" % (chrom, p, ref, alt)
            fh.write("%s %s %s %d %s %s NA %.3f %.3f %.6f %.6f %.6f %s %s %.6f %.6f 0 0 0 0 0 0 0 %d\n" % (
                vid, vid, chrom, p, ref, alt, 2 * N_GENO - nb, nb, 1 - f, f, maf, alt, ref, info, info, N_GENO))

    # ---- exome-derived relationship files ----------------------------------------------
    rel = "/Data/WES/data/relationships/MCPS_Freeze_150."
    exome = [i for i in range(N_GENO) if i not in no_exome] + list(range(N_GENO, N_GENO + 20))
    with open(path(rel + "NF.splitmulti.commonsnps_samples_ancestries.txt"), "w") as fh:
        fh.write("FID\tIID\tHM3_population\tClass\tPC1\tPC2\tPC3\tPC4\tlikelihood_vector_HM3\tSOURCE_TYPE\tVERSION_ID\n")
        for i in exome:
            n = name_of(i) if i >= N_GENO else names[i]
            fh.write("%s\t%s\tMEX\t%s\t0.01\t0.02\t0.03\t0.04\tNA\tExome\tMCPS_Freeze_150\n" % (
                n, n, non_amr.get(i, "AMR")))
    gh = "FID1 IID1 FID2 IID2 RT EZ Z0 Z1 Z2 PI_HAT PHE DST PPC RATIO"
    pairs, related = [], set()
    candidates = [i for i in range(100, 700, 2)]
    for k, i in enumerate(candidates[:70]):
        pihat = 0.5 if k < 30 else 0.25 if k < 50 else 0.12 if k < 65 else 0.09
        pairs.append((i, i + 1, pihat))
        related.add(i + 1)
    pairs.append((dup_pair[0], dup_pair[1], 0.98))
    truth["pairs_written_max"] = sum(1 for _, _, v in pairs if 0.1 <= v <= 0.9)
    with open(path(rel + "NF.pVCF.genome.FILTERED.genome"), "w") as fh:
        fh.write(gh + "\n")
        for i, j, v in pairs:
            fh.write("%s %s %s %s UN NA 0 0 0 %.4f -1 0.9 1 2\n" % (names[i], names[i], names[j], names[j], v))
    with open(path(rel + "NF.pVCF.genome.FILTERED.genome.2nd_degree_unrelated"), "w") as fh:
        for i in exome:
            if i < N_GENO and i not in related:
                fh.write(names[i] + "\n")

    # ---- expected sample counts ----------------------------------------------------------
    excluded = (unlinked | low_callrate | reported_flip | ambiguous_x | {dup_pair[1]} | no_exome | set(non_amr))
    truth["final_keep"] = N_GENO - len(excluded)
    truth["n_geno"] = N_GENO
    with open(os.path.join(root, "sim_truth.json"), "w") as fh:
        json.dump(truth, fh, indent=1)
    print("simulated project at", root, "final keep expected", truth["final_keep"])


if __name__ == "__main__":
    sys.exit(main())
