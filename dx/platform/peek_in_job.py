#!/usr/bin/env python3
"""Inspect MCPS files from INSIDE a DNAnexus job; report metadata and aggregates only.

Launched by dx/02_platform_peek.sh in one Swiss Army Knife job. The genetic
files carry a prohibitExternalDownload policy, so their headers can only be
read on the platform. This script streams each file with `dx cat` inside the
job and reports:

  * README files in full (documentation)
  * column names, row counts and ID *templates* (digits -> 9, letters -> A);
    never an ID value
  * header blocks of PGEN, BGEN and VCF files; first rows of variant-level files
  * numeric summaries (n, min, 1st/50th/99th centile, max) and category counts
    for the phenotype and covariate columns the SOP needs
  * how many IDs each file shares with BASELINE.csv PATID, exactly and by
    embedded tokens, so the genotype-phenotype linkage can be planned
  * variant counts in snpstats.txt under each candidate SOP filter

No participant-level row is printed or written. The report goes to stdout (the
job log) and to platform_peek.md, which the job saves to the project.

Usage (inside the job): python3 peek_in_job.py <project-id> <manifest.tsv>
manifest.tsv columns: role, file-id, name
"""

import csv
import gzip
import io
import os
import re
import shutil
import struct
import subprocess
import sys
import time
from collections import Counter, defaultdict

DX = os.environ.get("DX", "dx")
PROJ = None
OUT = []
MIN_SET = int(os.environ.get("PEEK_MIN_SET", "1000"))   # ID sets smaller than this are left out of the matrix
GENOME_BINS = [(0.9, "duplicate/MZ (>0.9)"), (0.354, "1st degree (0.354-0.9)"),
               (0.177, "2nd degree (0.177-0.354)"), (0.0884, "3rd degree (0.0884-0.177)"),
               (-1.0, "below 3rd degree")]


def emit(text=""):
    OUT.append(text)
    print(text, flush=True)


# ------------------------------------------------------------------ streams --


def dx_cat(fid):
    return subprocess.Popen([DX, "cat", "%s:%s" % (PROJ, fid)], stdout=subprocess.PIPE,
                            stderr=subprocess.DEVNULL)


def stop(p):
    try:
        p.kill()
    except OSError:
        pass
    p.wait()


def read_bytes(fid, n):
    p = dx_cat(fid)
    try:
        return p.stdout.read(n)
    finally:
        stop(p)


def iter_lines(fid, gz=False):
    p = dx_cat(fid)
    stream = gzip.GzipFile(fileobj=p.stdout) if gz else p.stdout
    try:
        for raw in stream:
            yield raw.decode("utf-8", errors="replace").rstrip("\r\n")
    finally:
        stop(p)


# ------------------------------------------------------------- summarising --


def template(value):
    return re.sub(r"[A-Za-z]", "A", re.sub(r"\d", "9", value))


def templates(values, k=3):
    c = Counter(template(v) for v in values)
    return ", ".join("`%s` (%d)" % kv for kv in c.most_common(k)) or "-"


def tokens(value):
    """Embedded ID-like tokens, e.g. MCPSRGN000897 or 123456 inside a longer ID."""
    return set(re.findall(r"[A-Za-z]*\d{4,}", value))


def to_float(s):
    try:
        f = float(s)
    except (TypeError, ValueError):
        return None
    return f if f == f else None          # drop NaN


def numeric_summary(values):
    v = sorted(x for x in values if x is not None)
    if not v:
        return "no numeric values"

    def q(p):
        return v[min(len(v) - 1, int(p * (len(v) - 1) + 0.5))]
    return "n=%d; min %.4g; p1 %.4g; median %.4g; p99 %.4g; max %.4g" % (
        len(v), v[0], q(0.01), q(0.5), q(0.99), v[-1])


ID_NAME = re.compile(r"id|sample|patid|subject|^pat$|^mat$|father|mother|parent|pair|^col[12]$", re.I)


def has_id_token(text):
    return bool(re.search(r"\d{4,}", text)) and bool(re.search(r"[A-Za-z]", text)) or bool(re.search(r"\d{6,}", text))


def safe_level(value):
    """Category levels are printed only if they cannot be an ID."""
    return template(value) if has_id_token(value) else value


def is_header_line(line):
    toks = line.lstrip("#").split()
    return bool(toks) and not any(has_id_token(t) for t in toks) and (
        line.startswith("#") or any(re.search(r"[A-Za-z]", t) for t in toks))


def looks_like_id_column(name, values):
    if ID_NAME.search(name):
        return True
    distinct = len(set(values))
    return distinct > 1000 and distinct > 0.9 * len(values)


def describe_table(title, header, rows, id_sets, set_prefix, max_levels=20):
    """Column-by-column summary; ID columns become templates and are kept for linkage."""
    emit("| Column | Summary |")
    emit("|---|---|")
    cols = list(zip(*rows)) if rows else [[] for _ in header]
    for name, values in zip(header, cols):
        values = [v for v in values if v not in ("", "NA", "nan", "-9")]
        if looks_like_id_column(name, values):
            id_sets["%s:%s" % (set_prefix, name)] = set(values)
            emit("| %s | ID column: %d values, %d distinct; templates %s |" % (
                name, len(values), len(set(values)), templates(values)))
            continue
        nums = [to_float(v) for v in values]
        distinct = set(values)
        if len(distinct) <= max_levels:
            levels = Counter(safe_level(v) for v in values)
            emit("| %s | %s |" % (name, ", ".join("%s: %d" % kv for kv in sorted(levels.items()))))
        elif all(n is not None for n in nums):
            emit("| %s | %s |" % (name, numeric_summary(nums)))
        else:
            emit("| %s | %d values, %d distinct (text; not shown) |" % (name, len(values), len(distinct)))
    emit("")


def section(title):
    emit("")
    emit("## %s" % title)
    emit("")


# ---------------------------------------------------------------- sections --


def tools():
    section("Tools in the job image")
    for exe, args in (("plink2", ["--version"]), ("plink", ["--version"]), ("bgenix", ["-help"]),
                      ("qctool", ["-help"]), ("bcftools", ["--version"]), ("R", ["--version"]),
                      ("python3", ["--version"]), ("dxfuse", ["-version"])):
        path = shutil.which(exe)
        if not path:
            emit("- %s: not found" % exe)
            continue
        try:
            out = subprocess.run([exe] + args, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 timeout=20).stdout.decode(errors="replace").strip().splitlines()
            emit("- %s: %s" % (exe, (out or ["(no output)"])[0][:120]))
        except (subprocess.SubprocessError, OSError) as e:
            emit("- %s: present, version check failed (%s)" % (exe, e))


def readmes(m):
    for role in sorted(r for r in m if r.startswith("readme_")):
        fid, name = m[role]
        section("README: %s" % name)
        emit("```")
        for line in iter_lines(fid):
            emit(line)
        emit("```")


def csv_table(m, role, id_sets, wanted=None):
    fid, name = m[role]
    section("Table: %s" % name)
    reader = csv.reader(io.TextIOWrapper(dx_cat(fid).stdout, encoding="utf-8", errors="replace"))
    header = next(reader)
    rows = [r for r in reader]
    emit("%d rows, %d columns. Columns: %s" % (len(rows), len(header), ", ".join("`%s`" % h for h in header)))
    emit("")
    if wanted:
        idx = [header.index(c) for c in wanted if c in header]
        describe_table(name, [header[i] for i in idx], [[r[i] if i < len(r) else "" for i in idx] for r in rows],
                       id_sets, role)
    else:
        idcol = [h for h in header if h.upper() == "PATID"]
        if idcol:
            i = header.index(idcol[0])
            id_sets["%s:%s" % (role, idcol[0])] = set(r[i] for r in rows if i < len(r))
    return header, rows


def baseline_derived(header, rows):
    """BMI and the analysis-relevant completeness counts (aggregates only)."""
    col = {h: i for i, h in enumerate(header)}
    need = ["PATID", "MALE", "AGE", "HEIGHT", "WEIGHT", "EDUGP"]
    if not all(c in col for c in need):
        emit("Baseline is missing one of %s; derived checks skipped." % need)
        return {}
    get = lambda r, c: to_float(r[col[c]]) if col[c] < len(r) else None  # noqa: E731
    bmi, implaus = [], Counter()
    complete = Counter()
    by_id = {}
    for r in rows:
        h, w, a, s, e = get(r, "HEIGHT"), get(r, "WEIGHT"), get(r, "AGE"), get(r, "MALE"), get(r, "EDUGP")
        by_id[r[col["PATID"]]] = (s, a, h, w, e)
        if h is not None and (h < 120 or h > 210):
            implaus["height <120 or >210 cm"] += 1
        if w is not None and (w < 30 or w > 250):
            implaus["weight <30 or >250 kg"] += 1
        if h and w:
            b = round(w) / (round(h) / 100.0) ** 2
            bmi.append(b)
            if b < 12 or b > 70:
                implaus["BMI <12 or >70"] += 1
        base = a is not None and s is not None
        complete["age+sex"] += base
        complete["age+sex+height"] += base and h is not None
        complete["age+sex+height+weight (BMI)"] += base and h is not None and w is not None
        complete["age+sex+education"] += base and e is not None
    section("Baseline: derived checks")
    emit("- BMI from rounded kg and cm: %s" % numeric_summary(bmi))
    for k, v in sorted(implaus.items()):
        emit("- Implausible values, %s: %d" % (k, v))
    for k, v in complete.items():
        emit("- Complete for %s: %d" % (k, v))
    return by_id


def pgen_header(m, role):
    fid, name = m[role]
    data = read_bytes(fid, 11)
    if data[:2] != b"\x6c\x1b":
        emit("- %s: not a PGEN header (%r)" % (name, data[:3]))
        return
    mode = data[2]
    if mode in (0x10, 0x11):
        nv, ns = struct.unpack("<II", data[3:11])
        emit("- %s: PGEN mode 0x%02x; **%d variants x %d samples**" % (name, mode, nv, ns))
    else:
        emit("- %s: PGEN mode 0x%02x (counts not in header)" % (name, mode))


def bgen_header(m, role):
    fid, name = m[role]
    data = read_bytes(fid, 4096)
    offset, lh, nv, ns = struct.unpack("<IIII", data[:16])
    flags = struct.unpack("<I", data[lh:lh + 4])[0]
    emit("- %s: BGEN; **%d variants x %d samples**; compression %s; layout %d; sample IDs in file: %s" % (
        name, nv, ns, {0: "none", 1: "zlib", 2: "zstd"}.get(flags & 3, "?"), (flags >> 2) & 0xF,
        bool(flags >> 31)))


def pvar_head(m, role, n_rows=3):
    fid, name = m[role]
    meta, shown = 0, 0
    emit("Header and first rows of `%s` (variant-level):" % name)
    emit("```")
    for line in iter_lines(fid):
        if line.startswith("##"):
            meta += 1
            if meta <= 25:
                emit(line[:300])
            continue
        emit(line[:300])
        if not line.startswith("#"):
            shown += 1
            if shown >= n_rows:
                break
    emit("```")
    emit("(%d ## lines seen)" % meta)


def plink_ids(m, role, id_sets, kind):
    """psam / fam / sample / eigenvec / generic whitespace tables: header, counts, templates."""
    fid, name = m[role]
    section("Sample file: %s" % name)
    lines = list(iter_lines(fid))
    if not lines:
        emit("Empty file.")
        return
    first = lines[0]
    if kind == "fam":
        header = ["FID", "IID", "PAT", "MAT", "SEX", "PHENO"]
        body = lines
    elif kind == "sample":
        header = first.split()
        body = lines[2:]
    elif is_header_line(first):
        header = first.lstrip("#").split()
        body = lines[1:]
    else:
        header = ["col%d" % (i + 1) for i in range(len(first.split()))]
        body = lines
    rows = [l.split() for l in body if l.strip()]
    width = Counter(len(r) for r in rows)
    emit("%d rows; columns per row: %s; header: %s" % (
        len(rows), dict(width), " ".join("`%s`" % h for h in header[:12]) + (" ..." if len(header) > 12 else "")))
    emit("")
    if len(header) > 12:                       # eigenvec-like: summarise the ID columns only
        sample = rows[0] if rows else []
        keep = [i for i, v in enumerate(sample) if to_float(v) is None][:3] or [0, 1]
        emit("%d numeric columns not shown." % (len(header) - len(keep)))
        header = [header[i] for i in keep]
        rows = [[r[i] for i in keep] for r in rows if len(r) > max(keep)]
    rows = [r + [""] * (len(header) - len(r)) for r in rows]
    describe_table(name, header, [r[:len(header)] for r in rows], id_sets, role)


def genome_file(m, role, id_sets, bins=False):
    fid, name = m[role]
    header, n, counts, ids = None, 0, Counter(), set()
    for line in iter_lines(fid):
        parts = line.split()
        if not parts:
            continue
        if header is None:
            if is_header_line(line):
                header = parts
            else:                                  # headerless: standard PLINK --genome columns
                header = ["FID1", "IID1", "FID2", "IID2", "RT", "EZ", "Z0", "Z1", "Z2", "PI_HAT",
                          "PHE", "DST", "PPC", "RATIO"][:len(parts)]
            ip, i1, i2 = (header.index(c) if c in header else None for c in ("PI_HAT", "IID1", "IID2"))
            if is_header_line(line):
                continue
        n += 1
        if i1 is not None and i2 is not None and len(parts) > max(i1, i2):
            ids.add(parts[i1])
            ids.add(parts[i2])
        if bins and ip is not None and len(parts) > ip:
            v = to_float(parts[ip])
            for cut, label in GENOME_BINS:
                if v is not None and v > cut:
                    counts[label] += 1
                    break
    emit("- `%s`: %d pairs, %d distinct individuals; columns: %s" % (
        name, n, len(ids), " ".join(header or [])))
    if ids:
        id_sets["%s:IID1+IID2" % role] = ids
    for _, label in GENOME_BINS:
        if counts[label]:
            emit("    - PI_HAT %s: %d pairs" % (label, counts[label]))


def vcf_header(m, role):
    fid, name = m[role]
    section("VCF header: %s" % name)
    meta = []
    for line in iter_lines(fid, gz=True):
        if line.startswith("#CHROM"):
            emit("`#CHROM` line has %d columns (%d samples); sample IDs not shown." % (
                len(line.split("\t")), len(line.split("\t")) - 9))
            break
        meta.append(line)
    contigs = [l for l in meta if l.startswith("##contig")]
    emit("%d meta lines, %d contigs (first: %s)" % (len(meta), len(contigs), "; ".join(contigs[:2])))
    emit("```")
    for l in meta:
        if not l.startswith("##contig"):
            emit(l[:300])
    emit("```")


def bim_summary(m, role):
    fid, name = m[role]
    per_chr, n, alle = Counter(), 0, Counter()
    first = []
    for line in iter_lines(fid):
        p = line.split()
        if len(p) < 6:
            continue
        n += 1
        per_chr[p[0]] += 1
        alle["SNP" if len(p[4]) == 1 and len(p[5]) == 1 else "indel/other"] += 1
        if len(first) < 3:
            first.append(line)
    order = sorted(per_chr, key=lambda c: (0, int(c)) if c.isdigit() else (1, c))
    emit("- `%s`: %d variants (%s); by chromosome: %s" % (
        name, n, ", ".join("%s %d" % kv for kv in alle.items()),
        ", ".join("%s:%d" % (c, per_chr[c]) for c in order)))
    emit("```")
    emit("\n".join(first))
    emit("```")


SNPSTATS_COLS = {
    "chrom": ["chromosome", "chrom", "chr", "#chrom", "CHROM"],
    "pos": ["position", "pos", "bp", "POS"],
    "a1": ["alleleA", "ref", "a1", "REF", "A1"],
    "a2": ["alleleB", "alt", "a2", "ALT", "A2"],
    "maf": ["minor_allele_frequency", "maf", "MAF"],
    "info": ["impute_info", "info", "INFO", "R2", "Rsq", "r2"],
    "ca": ["alleleA_count"],
    "cb": ["alleleB_count"],
    "total": ["total", "N"],
}
FILTERS = [
    ("SOP: INFO>=0.1 and MAC>=20", lambda info, maf, mac: info >= 0.1 and mac is not None and mac >= 20),
    ("GitHub: INFO>=0.1 and MAF>=0.01", lambda info, maf, mac: info >= 0.1 and maf >= 0.01),
    ("INFO>=0.3 and MAF>=0.01", lambda info, maf, mac: info >= 0.3 and maf >= 0.01),
    ("INFO>=0.8 and MAF>=0.01", lambda info, maf, mac: info >= 0.8 and maf >= 0.01),
]


def snpstats(m, role, progress_every=25_000_000):
    fid, name = m[role]
    section("Imputation statistics: %s" % name)
    header, col, n = None, {}, 0
    total = Counter()
    per_chr = Counter()
    passing = defaultdict(Counter)       # filter -> {"all", "snp", "X snp"}
    info_bins = Counter()
    multi = 0
    prev = None
    t0 = time.time()
    comments = 0
    for line in iter_lines(fid):
        if header is None:
            if line.startswith("#"):
                comments += 1
                if comments <= 15:
                    emit("    " + line[:300])
                continue
            header = line.split()
            for key, options in SNPSTATS_COLS.items():
                for o in options:
                    if o in header:
                        col[key] = header.index(o)
                        break
            emit("Columns: %s" % " ".join("`%s`" % h for h in header))
            emit("Detected: %s" % ", ".join("%s=%s" % (k, header[v]) for k, v in sorted(col.items())))
            if not all(k in col for k in ("chrom", "a1", "a2", "maf", "info")):
                emit("Could not detect the columns needed for filter counts; counting rows only.")
            continue
        p = line.split()
        if not p:
            continue
        n += 1
        if n <= 3:
            emit("    " + line[:300])
        if not all(k in col for k in ("chrom", "a1", "a2", "maf", "info")) or len(p) < len(header):
            continue
        chrom = p[col["chrom"]].replace("chr", "")
        per_chr[chrom] += 1
        snp = len(p[col["a1"]]) == 1 and len(p[col["a2"]]) == 1
        key = (chrom, p[col["pos"]]) if "pos" in col else None
        if key is not None and key == prev:
            multi += 1
        prev = key
        total["all"] += 1
        total["snp"] += snp
        info, maf = to_float(p[col["info"]]), to_float(p[col["maf"]])
        if info is None or maf is None:
            info_bins["missing INFO or MAF"] += 1
            continue
        info_bins["<0.1" if info < 0.1 else "0.1-0.3" if info < 0.3 else "0.3-0.8" if info < 0.8 else ">=0.8"] += 1
        mac = None
        if "ca" in col and "cb" in col:
            a, b = to_float(p[col["ca"]]), to_float(p[col["cb"]])
            if a is not None and b is not None:
                mac = min(a, b)
        elif "total" in col:
            t = to_float(p[col["total"]])
            mac = 2 * t * maf if t is not None else None
        for label, f in FILTERS:
            if f(info, maf, mac):
                passing[label]["all"] += 1
                if snp:
                    passing[label]["snp"] += 1
                    if chrom == "X":
                        passing[label]["X snp"] += 1
        if n % progress_every == 0:
            print("progress: %d rows, %.0f s" % (n, time.time() - t0), flush=True)
    emit("")
    emit("%d variant rows (%d SNPs); %d rows repeat the previous chromosome:position "
         "(split multi-allelic sites); scan took %.0f s." % (total["all"] or n, total["snp"], multi, time.time() - t0))
    if per_chr:
        order = sorted(per_chr, key=lambda c: (0, int(c)) if c.isdigit() else (1, c))
        emit("By chromosome: %s" % ", ".join("%s:%d" % (c, per_chr[c]) for c in order))
    emit("")
    emit("INFO distribution: %s" % ", ".join("%s: %d" % kv for kv in sorted(info_bins.items())))
    emit("")
    emit("| Filter | Variants passing | SNPs passing | chrX SNPs passing |")
    emit("|---|---|---|---|")
    for label, _ in FILTERS:
        c = passing[label]
        emit("| %s | %d | %d | %d |" % (label, c["all"], c["snp"], c["X snp"]))


def linkage(id_sets, baseline_by_id, psam_sex=None):
    section("ID linkage (counts only)")
    base_keys = [k for k in id_sets if k.startswith("baseline_csv:")]
    if not base_keys:
        emit("No baseline PATID set; linkage skipped.")
        return
    base = id_sets[base_keys[0]]
    base_tok = set().union(*(tokens(v) for v in base)) if base else set()
    emit("Baseline PATIDs: %d" % len(base))
    emit("")
    emit("| ID set | Size | Exact matches to PATID | Token matches to PATID |")
    emit("|---|---|---|---|")
    for k in sorted(id_sets):
        if k in base_keys:
            continue
        s = id_sets[k]
        tok = sum(1 for v in s if tokens(v) & base_tok)
        emit("| %s | %d | %d | %d |" % (k, len(s), len(s & base), tok))
    emit("")
    emit("Overlap between genetic ID sets, as exact / shared embedded tokens:")
    emit("")
    keys = [k for k in sorted(id_sets) if k not in base_keys and len(id_sets[k]) >= MIN_SET]
    tok = {k: set().union(*(tokens(v) for v in id_sets[k])) for k in keys}
    emit("| | " + " | ".join(str(i + 1) for i in range(len(keys))) + " |")
    emit("|---" * (len(keys) + 1) + "|")
    for i, a in enumerate(keys):
        emit("| %d %s | %s |" % (i + 1, a, " | ".join(
            "%d / %d" % (len(id_sets[a] & id_sets[b]), len(tok[a] & tok[b])) for b in keys)))


def genotyped_phenotype_counts(id_sets, by_id):
    """Phenotype completeness among genotyped samples, for the ID set that links best."""
    if not by_id:
        return
    best, best_n = None, 0
    for k, s in id_sets.items():
        if k.startswith("topmed_gt_psam:"):
            n = len(s & set(by_id))
            if n > best_n:
                best, best_n = k, n
    if not best:
        emit("")
        emit("No TOPMed psam column matches PATID exactly; analysis N cannot be counted yet.")
        return
    section("Analysis N: genotyped (%s) with phenotypes" % best)
    ids = id_sets[best] & set(by_id)
    c = Counter()
    for i in ids:
        s, a, h, w, e = by_id[i]
        base = s is not None and a is not None
        c["genotyped and in baseline"] += 1
        c["height (with age, sex)"] += base and h is not None
        c["BMI (with age, sex)"] += base and h is not None and w is not None
        c["education (with age, sex)"] += base and e is not None
    for k, v in c.items():
        emit("- %s: %d" % (k, v))


# -------------------------------------------------------------------- main --


def main(argv):
    global PROJ
    PROJ, manifest = argv[1], argv[2]
    m = {}
    with open(manifest) as fh:
        for line in fh:
            if line.strip() and not line.startswith("#"):
                role, fid, name = line.rstrip("\n").split("\t")[:3]
                m[role] = (fid, name)
    emit("# MCPS platform peek")
    emit("")
    emit("Project %s. Metadata and aggregate counts only; no participant-level rows." % PROJ)
    id_sets, by_id = {}, {}

    def run(label, fn, *a, **k):
        try:
            return fn(*a, **k)
        except Exception as e:            # keep going: one bad file must not lose the rest
            emit("")
            emit("**%s failed:** %s: %s" % (label, type(e).__name__, e))

    run("tools", tools)
    run("readmes", readmes, m)
    if "baseline_csv" in m:
        res = run("baseline", csv_table, m, "baseline_csv", id_sets,
                  wanted=["PATID", "YEAR_RECRUITED", "MALE", "AGE", "COYOACAN", "EDUGP", "HEIGHT", "WEIGHT"])
        if res:
            by_id = run("baseline derived", baseline_derived, *res) or {}
    if "resurvey_csv" in m:
        run("resurvey", csv_table, m, "resurvey_csv", id_sets)
    section("TOPMed imputed genotypes")
    for role in ("topmed_gt_pgen", "topmed_hds_pgen"):
        if role in m:
            run(role, pgen_header, m, role)
    if "topmed_bgen" in m:
        run("bgen", bgen_header, m, "topmed_bgen")
    if "topmed_gt_pvar" in m:
        run("pvar", pvar_head, m, "topmed_gt_pvar")
    for role, kind in (("topmed_gt_psam", "psam"), ("topmed_sample", "sample")):
        if role in m:
            run(role, plink_ids, m, role, id_sets, kind)
    section("GSA array")
    if "gsa_bim" in m:
        run("gsa bim", bim_summary, m, "gsa_bim")
    if "gsa_fam" in m:
        run("gsa fam", plink_ids, m, "gsa_fam", id_sets, "fam")
    if "gsa_vcf" in m:
        run("gsa vcf", vcf_header, m, "gsa_vcf")
    section("Exome-derived relationships, PCs and ancestry")
    for role in sorted(r for r in m if r.startswith("wes_genome")):
        run(role, genome_file, m, role, id_sets, bins=(role == "wes_genome_filtered"))
    for role in sorted(r for r in m if r.startswith(("wes_unrel", "wes_fam", "wes_eigenvec", "wes_ancestries",
                                                     "wes_num_rels", "wes_gender", "wes_missingness"))):
        run(role, plink_ids, m, role, id_sets, "fam" if role.startswith("wes_fam") else "table")
    if "wes_eigenval" in m:
        fid, name = m["wes_eigenval"]
        emit("- `%s`: %s" % (name, " ".join(run("eigenval", lambda: list(iter_lines(fid))) or [])))
    if "wes_pca_bim" in m:
        run("pca bim", bim_summary, m, "wes_pca_bim")
    run("linkage", linkage, id_sets, by_id)
    run("analysis N", genotyped_phenotype_counts, id_sets, by_id)
    if "topmed_snpstats" in m:
        run("snpstats", snpstats, m, "topmed_snpstats")
    with open("platform_peek.md", "w") as fh:
        fh.write("\n".join(OUT) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
