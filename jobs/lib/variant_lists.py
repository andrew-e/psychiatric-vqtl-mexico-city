#!/usr/bin/env python3
"""Job 30: per-chromosome variant lists and INFO files from the qctool snpstats file.

Keeps SNPs (single-base A/C/G/T alleles) with impute_info >= --info-min and minor
allele frequency >= --maf-min. MAF is re-applied in the ancestry sample by plink2
in job 31.

Split multi-allelic sites (a position with more than one row) are kept by default
(--multiallelic keep, decision 2026-12-09): each row is filtered on its own and the
kept IDs are also listed in multiallelic_chrC.txt, so they can be removed later.
After the filters most such positions have only one row left, so the results alone
cannot show which SNPs they are. --multiallelic drop removes every row at such
positions. Rows whose ID occurs twice at a position (same alleles, either order)
are always dropped.

Writes, for each chromosome C present:
  chrC.extract          variant IDs in the TOPMed pvar format (chr<C>:<pos>:<ref>:<alt>)
  INFO_chrC.txt         "SNP INFO" table for the formatting step (consortium INFO.txt layout)
  multiallelic_chrC.txt "SNP" list of kept IDs at split multi-allelic sites
and prints an aggregate Markdown report. Variant-level data only; no samples.

Usage: variant_lists.py <snpstats.txt> <out_dir> --info-min 0.1 --maf-min 0.01 [--multiallelic keep|drop]
"""

import argparse
import os
import sys
import time
from collections import Counter, defaultdict

ACGT = set("ACGT")


def rows(path):
    with open(path) as fh:
        header = None
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.split()
            if not parts:
                continue
            if header is None:
                header = parts
                yield None, header
                continue
            yield parts, header


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("snpstats")
    ap.add_argument("out_dir")
    ap.add_argument("--info-min", type=float, required=True)
    ap.add_argument("--maf-min", type=float, required=True)
    ap.add_argument("--info-col", default="impute_info")
    ap.add_argument("--multiallelic", choices=("keep", "drop"), default="keep")
    ap.add_argument("--progress-every", type=int, default=25_000_000)
    a = ap.parse_args(argv)

    stats = defaultdict(Counter)     # chrom -> counters
    handles = {}

    def writers(chrom):
        if chrom not in handles:
            ext = open(os.path.join(a.out_dir, "chr%s.extract" % chrom), "w")
            info = open(os.path.join(a.out_dir, "INFO_chr%s.txt" % chrom), "w")
            info.write("SNP\tINFO\n")
            multi = open(os.path.join(a.out_dir, "multiallelic_chr%s.txt" % chrom), "w")
            multi.write("SNP\n")
            handles[chrom] = (ext, info, multi)
        return handles[chrom]

    group, group_key = [], None    # rows sharing chromosome:position

    def flush(group):
        if not group:
            return
        chrom = group[0][0]
        st = stats[chrom]
        st["rows"] += len(group)
        multi = len(group) > 1
        if multi:
            st["multiallelic_rows"] += len(group)
            if a.multiallelic == "drop":
                return
        seen = Counter(frozenset((r[2], r[3])) for r in group)
        for _, pos, a1, a2, info, maf in group:
            if seen[frozenset((a1, a2))] > 1:
                st["duplicate_rows"] += 1
                continue
            if not (len(a1) == 1 and len(a2) == 1 and a1 in ACGT and a2 in ACGT):
                st["not_snp"] += 1
                continue
            if info is None or maf is None:
                st["missing_info_or_maf"] += 1
                continue
            if info < a.info_min:
                st["info_below"] += 1
                continue
            if maf < a.maf_min:
                st["maf_below"] += 1
                continue
            st["kept"] += 1
            vid = "chr%s:%s:%s:%s" % (chrom, pos, a1, a2)
            ext, inf, mul = writers(chrom)
            ext.write(vid + "\n")
            inf.write("%s\t%.6g\n" % (vid, info))
            if multi:
                st["kept_multiallelic"] += 1
                mul.write(vid + "\n")

    def num(x):
        try:
            v = float(x)
        except ValueError:
            return None
        return None if v != v else v

    t0, n = time.time(), 0
    idx = None
    for parts, header in rows(a.snpstats):
        if parts is None:
            need = ["chromosome", "position", "alleleA", "alleleB", "minor_allele_frequency", a.info_col]
            missing = [c for c in need if c not in header]
            if missing:
                sys.exit("ERROR: snpstats header lacks %s" % missing)
            idx = [header.index(c) for c in need]
            continue
        n += 1
        chrom, pos, a1, a2, maf, info = (parts[i] for i in idx)
        chrom = chrom[3:] if chrom.startswith("chr") else chrom
        key = (chrom, pos)
        if key != group_key:
            flush(group)
            group, group_key = [], key
        group.append((chrom, pos, a1, a2, num(info), num(maf)))
        if n % a.progress_every == 0:
            print("progress: %d rows, %.0f s" % (n, time.time() - t0), flush=True)
    flush(group)
    for fhs in handles.values():
        for fh in fhs:
            fh.close()

    order = sorted(stats, key=lambda c: (0, int(c)) if c.isdigit() else (1, c))
    if a.multiallelic == "keep":
        cols = ["rows", "multiallelic_rows", "duplicate_rows", "not_snp", "missing_info_or_maf",
                "info_below", "maf_below", "kept", "kept_multiallelic"]
        rule = "SNPs; split multi-allelic sites kept and flagged"
    else:
        cols = ["rows", "multiallelic_rows", "not_snp", "missing_info_or_maf", "info_below", "maf_below", "kept"]
        rule = "biallelic SNPs; split multi-allelic sites dropped"
    print("## Variant lists (INFO >= %g, MAF >= %g, %s)" % (a.info_min, a.maf_min, rule))
    print("")
    if a.multiallelic == "keep":
        print("multiallelic_rows: rows at a position with more than one row (each is still filtered on its own).")
        print("kept_multiallelic: kept SNPs at such positions, listed in multiallelic_chr<C>.txt (included in kept).")
        print("")
    print("| Chromosome | " + " | ".join(cols) + " |")
    print("|---" * (len(cols) + 1) + "|")
    total = Counter()
    for c in order:
        total.update(stats[c])
        print("| %s | %s |" % (c, " | ".join(str(stats[c][k]) for k in cols)))
    print("| all | %s |" % " | ".join(str(total[k]) for k in cols))
    print("")
    print("Scanned %d rows in %.0f s." % (n, time.time() - t0))


if __name__ == "__main__":
    main()
