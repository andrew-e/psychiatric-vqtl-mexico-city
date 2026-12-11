#!/usr/bin/env python3
"""Sample-level steps for job 10 (sample QC, AMR selection, PCs, relatedness pairs).

Standard library only. Every subcommand writes participant-level files to the
job's output folder (they stay in the DNAnexus project) and prints only
aggregate counts as Markdown for the job report.

Subcommands
  idmap     genetic sample name -> PATID, by the PATID token embedded in the name
  select    sample QC waterfall -> <ANC>.keep, exclusions, sex files
  unrelated <ANC>.keep restricted to the exome unrelated list
  pairs     exome PI_HAT pairs -> LDAK .pairs (FID1 IID1 FID2 IID2 relatedness)
  pcs       projected PC scores -> PC table, plus projection sanity check
"""

import argparse
import csv
import math
import re
import sys
from collections import Counter, OrderedDict

TOKEN = re.compile(r"[A-Za-z]*\d{4,}")


def out(line=""):
    print(line, flush=True)


def read_table(path, sep=None):
    """Whitespace (default) or delimited table with a header; returns (header, rows)."""
    with open(path, newline="") as fh:
        if sep == ",":
            reader = csv.reader(fh)
            header = next(reader)
            return header, [r for r in reader]
        lines = (l.rstrip("\n") for l in fh)
        first = next(lines)
        header = first.lstrip("#").split()
        return header, [l.split() for l in lines if l.strip()]


def write_rows(path, header, rows, sep="\t"):
    with open(path, "w") as fh:
        if header:
            fh.write(sep.join(header) + "\n")
        for r in rows:
            fh.write(sep.join(str(x) for x in r) + "\n")


def col(header, *names):
    for n in names:
        if n in header:
            return header.index(n)
    raise SystemExit("ERROR: none of %s in header %s" % (names, header[:12]))


# ---------------------------------------------------------------- idmap ------


def cmd_idmap(a):
    h, rows = read_table(a.psam)
    iid_col = col(h, "IID")
    samples = [r[iid_col] for r in rows]
    bh, brows = read_table(a.baseline, sep=",")
    pcol = col(bh, "PATID")
    patids = set(r[pcol] for r in brows)
    mapped, none, multi = [], 0, 0
    for s in samples:
        hits = [t for t in TOKEN.findall(s) if t in patids]
        if len(hits) == 1:
            mapped.append((s, hits[0]))
        elif not hits:
            none += 1
        else:
            multi += 1
    write_rows(a.out, ["IID", "PATID"], mapped)
    per_patid = Counter(p for _, p in mapped)
    out("## ID linkage")
    out("")
    out("| Step | Samples |")
    out("|---|---|")
    out("| Genotyped samples (TOPMed psam) | %d |" % len(samples))
    out("| Linked to exactly one baseline PATID | %d |" % len(mapped))
    out("| No PATID token | %d |" % none)
    out("| More than one PATID token | %d |" % multi)
    out("| PATIDs with more than one genotyped sample | %d |" % sum(1 for v in per_patid.values() if v > 1))
    out("")
    out("Baseline participants: %d; genotyped and linked: %d distinct PATIDs." % (len(patids), len(per_patid)))
    out("")


# --------------------------------------------------------------- select ------


def genetic_sex(f, female_max, male_min):
    if f is None:
        return "ambiguous"
    if f > male_min:
        return "male"
    if f < female_max:
        return "female"
    return "ambiguous"


def to_float(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return None if math.isnan(v) else v


F_BIN_EDGES = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
PLINK_FEMALE_MAX = 0.2


def f_bin(f):
    if f is None:
        return "missing"
    if f < F_BIN_EDGES[0]:
        return "< %.1f" % F_BIN_EDGES[0]
    for lo, hi in zip(F_BIN_EDGES, F_BIN_EDGES[1:]):
        if f < hi:
            return "%.1f to < %.1f" % (lo, hi)
    return ">= %.1f" % F_BIN_EDGES[-1]


def quantile(sorted_vals, q):
    """Nearest-rank quantile of an already sorted list."""
    if not sorted_vals:
        return None
    k = max(0, min(len(sorted_vals) - 1, int(math.ceil(q * len(sorted_vals))) - 1))
    return sorted_vals[k]


def report_f_distribution(f_by_reported, female_max, male_min):
    """Aggregate chrX F (PLINK --check-sex) by reported sex, after the call-rate filter."""
    labels = ["missing", "< %.1f" % F_BIN_EDGES[0]] + \
        ["%.1f to < %.1f" % (lo, hi) for lo, hi in zip(F_BIN_EDGES, F_BIN_EDGES[1:])] + \
        [">= %.1f" % F_BIN_EDGES[-1]]
    counts = {r: Counter(f_bin(f) for f in v) for r, v in f_by_reported.items()}
    out("chrX F by reported sex (samples passing the call-rate filter; cutoffs used here: "
        "female F < %g, male F > %g):" % (female_max, male_min))
    out("")
    out("| F | Reported female | Reported male |")
    out("|---|---|---|")
    for lab in labels:
        nf, nm = counts["female"].get(lab, 0), counts["male"].get(lab, 0)
        if lab == "missing" and nf == 0 and nm == 0:
            continue
        out("| %s | %d | %d |" % (lab, nf, nm))
    out("")
    qs = (0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99)
    out("| Reported | N | " + " | ".join("%g%%" % (q * 100) for q in qs) + " |")
    out("|---|---|" + "---|" * len(qs))
    for r in ("female", "male"):
        v = sorted(f for f in f_by_reported[r] if f is not None)
        out("| %s | %d | " % (r, len(v)) + " | ".join(
            "%.3f" % quantile(v, q) if v else "n/a" for q in qs) + " |")
    out("")
    if female_max > PLINK_FEMALE_MAX:
        n = sum(1 for f in f_by_reported["female"] if f is not None and PLINK_FEMALE_MAX <= f < female_max)
        out("Reported women with %g <= F < %g (ambiguous under PLINK's default female cutoff, "
            "female under the cutoff used here): %d." % (PLINK_FEMALE_MAX, female_max, n))
        out("")


def cmd_select(a):
    _, idrows = read_table(a.idmap)
    idmap = OrderedDict((r[0], r[1]) for r in idrows)

    sh, srows = read_table(a.smiss)
    fmiss = {r[col(sh, "IID")]: to_float(r[col(sh, "F_MISS")]) for r in srows}

    xh, xrows = read_table(a.sexcheck)
    fstat = {r[col(xh, "IID")]: to_float(r[col(xh, "F")]) for r in xrows}

    bh, brows = read_table(a.baseline, sep=",")
    pcol, mcol = col(bh, "PATID"), col(bh, "MALE")
    reported = {r[pcol]: ("male" if r[mcol] == "1" else "female" if r[mcol] == "0" else None) for r in brows}

    ah, arows = read_table(a.ancestry)
    anc = {r[col(ah, "IID")]: r[col(ah, "Class")] for r in arows}

    excluded = []          # (IID, reason)
    steps = [("Genotyped and linked to a baseline PATID", len(idmap))]
    keep = list(idmap)

    def apply(label, reason_fn):
        nonlocal keep
        nxt = []
        for s in keep:
            reason = reason_fn(s)
            if reason:
                excluded.append((s, reason))
            else:
                nxt.append(s)
        keep = nxt
        steps.append((label, len(keep)))

    apply("Array call rate >= %g" % (1 - a.max_missing),
          lambda s: "no array genotypes" if fmiss.get(s) is None
          else ("call rate below %g" % (1 - a.max_missing) if fmiss[s] > a.max_missing else None))

    sex_counts = Counter()
    f_by_reported = {"female": [], "male": []}

    def sex_reason(s):
        g = genetic_sex(fstat.get(s), a.female_max, a.male_min)
        r = reported.get(idmap[s])
        sex_counts[(g, r)] += 1
        if r in f_by_reported:
            f_by_reported[r].append(fstat.get(s))
        if r is None:
            return "reported sex missing"
        if g == "ambiguous":
            return "ambiguous genetic sex"
        if g != r:
            return "genetic sex differs from reported"
        return None
    apply("Genetic sex matches reported sex", sex_reason)

    # duplicates: same PATID, or PI_HAT above threshold; keep the better call rate
    drop = set()
    by_patid = {}
    for s in keep:
        by_patid.setdefault(idmap[s], []).append(s)
    for group in by_patid.values():
        if len(group) > 1:
            group.sort(key=lambda s: fmiss.get(s) or 0)
            drop.update(group[1:])
    current = set(keep)
    dup_pairs = 0
    if a.genome:
        gh, grows = read_table(a.genome)
        i1, i2, ip = col(gh, "IID1"), col(gh, "IID2"), col(gh, "PI_HAT")
        for r in grows:
            v = to_float(r[ip])
            if v is not None and v > a.dup_pihat and r[i1] in current and r[i2] in current:
                dup_pairs += 1
                worse = max((r[i1], r[i2]), key=lambda s: fmiss.get(s) or 0)
                drop.add(worse)
    apply("Not a duplicate (same PATID or PI_HAT > %g)" % a.dup_pihat,
          lambda s: "duplicate" if s in drop else None)

    apply("Has exome ancestry assignment", lambda s: None if s in anc else "no exome ancestry assignment")
    apply("Ancestry class %s" % a.ancestry_class,
          lambda s: None if anc.get(s) == a.ancestry_class else "ancestry class %s" % anc.get(s))

    write_rows(a.keep_out, ["#FID", "IID"], [(s, s) for s in keep])
    write_rows(a.exclusions_out, ["IID", "reason"], excluded)
    sex_of = {s: reported[idmap[s]] for s in keep}
    write_rows(a.sex_out, ["FID", "IID", "Sex"], [(s, s, 1 if sex_of[s] == "male" else 2) for s in keep])
    write_rows(a.sex_plink_out, ["#FID", "IID", "SEX"], [(s, s, 1 if sex_of[s] == "male" else 2) for s in keep])

    out("## Sample QC waterfall")
    out("")
    out("| Step | Samples remaining |")
    out("|---|---|")
    for label, n in steps:
        out("| %s | %d |" % (label, n))
    out("")
    out("| Exclusion reason | Samples |")
    out("|---|---|")
    for reason, n in Counter(r for _, r in excluded).most_common():
        out("| %s | %d |" % (reason, n))
    out("")
    out("Genetic sex (F thresholds %g / %g) against reported sex, before exclusion:" % (a.female_max, a.male_min))
    out("")
    out("| Genetic | Reported | Samples |")
    out("|---|---|---|")
    for (g, r), n in sorted(sex_counts.items(), key=lambda kv: (str(kv[0][0]), str(kv[0][1]))):
        out("| %s | %s | %d |" % (g, r, n))
    out("")
    report_f_distribution(f_by_reported, a.female_max, a.male_min)
    out("Duplicate PI_HAT pairs among remaining samples: %d." % dup_pairs)
    out("Final %s sample: %d (%d male, %d female)." % (
        a.ancestry_class, len(keep), sum(1 for s in keep if sex_of[s] == "male"),
        sum(1 for s in keep if sex_of[s] == "female")))
    out("")


# ------------------------------------------------------------ unrelated ------


def cmd_unrelated(a):
    _, krows = read_table(a.keep)
    keep = [r[1] for r in krows]
    with open(a.unrelated) as fh:
        unrel = set(l.split()[-1] for l in fh if l.strip())
    sel = [s for s in keep if s in unrel]
    write_rows(a.out, ["#FID", "IID"], [(s, s) for s in sel])
    out("Unrelated (exome 2nd-degree unrelated list) within the %d kept samples: %d." % (len(keep), len(sel)))
    out("")


# ---------------------------------------------------------------- pairs ------


def cmd_pairs(a):
    _, krows = read_table(a.keep)
    keep = set(r[1] for r in krows)
    gh, grows = read_table(a.genome)
    f1, i1, f2, i2, ip = (col(gh, c) for c in ("FID1", "IID1", "FID2", "IID2", "PI_HAT"))
    pairs, seen, below, outside = [], set(), 0, 0
    for r in grows:
        v = to_float(r[ip])
        if v is None or v < a.min:
            below += 1
            continue
        if r[i1] not in keep or r[i2] not in keep:
            outside += 1
            continue
        key = tuple(sorted((r[i1], r[i2])))
        if key in seen:
            continue
        seen.add(key)
        pairs.append((r[i1], r[i1], r[i2], r[i2], "%.4f" % v))   # FID = IID in MCPS files
    write_rows(a.out, None, pairs, sep=" ")
    people = set(p for pr in pairs for p in (pr[1], pr[3]))
    bins = Counter("1st degree" if float(p[4]) >= 0.354 else "2nd degree" if float(p[4]) >= 0.177
                   else "3rd degree" for p in pairs)
    out("## Relatedness pairs for LDAK")
    out("")
    out("Exome PI_HAT pairs: %d in file; %d below %g; %d involve samples outside the kept set; "
        "%d written (%d people)." % (len(grows), below, a.min, outside, len(pairs), len(people)))
    out("By degree: %s." % ", ".join("%s %d" % kv for kv in sorted(bins.items())))
    out("")


# ------------------------------------------------------------------ pcs ------


def pearson(x, y):
    n = len(x)
    if n < 3:
        return float("nan")
    mx, my = sum(x) / n, sum(y) / n
    sxy = sum((a - mx) * (b - my) for a, b in zip(x, y))
    sxx = sum((a - mx) ** 2 for a in x)
    syy = sum((b - my) ** 2 for b in y)
    return sxy / math.sqrt(sxx * syy) if sxx > 0 and syy > 0 else float("nan")


def cmd_pcs(a):
    sh, srows = read_table(a.sscore)
    iid = col(sh, "IID")
    score_cols = [i for i, h in enumerate(sh) if re.match(r"PC\d+_(AVG|SUM)$", h)]
    if len(score_cols) < a.n:
        raise SystemExit("ERROR: expected %d PC score columns in %s, found %d" % (a.n, a.sscore, len(score_cols)))
    score_cols = score_cols[:a.n]
    rows = [(r[iid], r[iid]) + tuple(r[i] for i in score_cols) for r in srows]
    write_rows(a.out, ["FID", "IID"] + ["PC%d" % k for k in range(1, a.n + 1)], rows)

    eh, erows = read_table(a.eigenvec)
    eiid = col(eh, "IID")
    epc = [col(eh, "PC%d" % k) for k in range(1, a.n + 1)]
    ev = {r[eiid]: [float(r[i]) for i in epc] for r in erows}
    proj = {r[1]: [float(x) for x in r[2:]] for r in rows}
    common = [s for s in ev if s in proj]
    out("## Principal components")
    out("")
    out("PCs computed on %d unrelated samples and projected onto all %d kept samples." % (len(ev), len(proj)))
    if a.eigenval:
        with open(a.eigenval) as fh:
            vals = [float(l) for l in fh if l.strip()]
        out("Eigenvalues: %s." % ", ".join("%.3g" % v for v in vals))
    out("")
    out("Projection check (unrelated samples, correlation of projected score with PCA eigenvector; "
        "expect close to 1 in absolute value):")
    out("")
    out("| PC | r |")
    out("|---|---|")
    for k in range(min(a.n, 10)):
        r = pearson([ev[s][k] for s in common], [proj[s][k] for s in common])
        out("| PC%d | %.4f |" % (k + 1, r))
    out("")


# ------------------------------------------------------------------ main -----


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)

    s = sub.add_parser("idmap")
    s.add_argument("--psam", required=True)
    s.add_argument("--baseline", required=True)
    s.add_argument("--out", required=True)

    s = sub.add_parser("select")
    for opt in ("idmap", "smiss", "sexcheck", "baseline", "ancestry", "keep-out", "exclusions-out",
                "sex-out", "sex-plink-out"):
        s.add_argument("--" + opt, required=True)
    s.add_argument("--genome")
    s.add_argument("--ancestry-class", required=True)
    s.add_argument("--max-missing", type=float, required=True)
    s.add_argument("--female-max", type=float, required=True)
    s.add_argument("--male-min", type=float, required=True)
    s.add_argument("--dup-pihat", type=float, required=True)

    s = sub.add_parser("unrelated")
    s.add_argument("--keep", required=True)
    s.add_argument("--unrelated", required=True)
    s.add_argument("--out", required=True)

    s = sub.add_parser("pairs")
    s.add_argument("--genome", required=True)
    s.add_argument("--keep", required=True)
    s.add_argument("--min", type=float, required=True)
    s.add_argument("--out", required=True)

    s = sub.add_parser("pcs")
    s.add_argument("--sscore", required=True)
    s.add_argument("--eigenvec", required=True)
    s.add_argument("--eigenval")
    s.add_argument("--n", type=int, required=True)
    s.add_argument("--out", required=True)

    a = ap.parse_args(argv)
    {"idmap": cmd_idmap, "select": cmd_select, "unrelated": cmd_unrelated,
     "pairs": cmd_pairs, "pcs": cmd_pcs}[a.cmd](a)


if __name__ == "__main__":
    main()
