#!/usr/bin/env python3
"""Helpers for dx/00_inventory.sh: parse dx JSON/CSV output and write SUMMARY.md.

Standard library only, Python >= 3.6, so it runs wherever dx runs.

Subcommands
    resolve-project <project_search.json> <name>   print the single matching project ID
    count-objects   <files.json>                   print the number of data objects
    list-datasets   <files.json>                   print "<record-id>\t<name>" per Dataset
    summarise       <inventory_dir>                print SUMMARY.md to stdout
"""

import csv
import json
import os
import re
import sys
from collections import Counter, OrderedDict, defaultdict
from datetime import datetime, timezone

# --------------------------------------------------------------------------
# What to look for
# --------------------------------------------------------------------------

# SOP phenotypes (codes from the consortium repo) and covariates we need.
# Patterns are matched case-insensitively against field name, title,
# description and folder path.
PHENOTYPE_PATTERNS = OrderedDict([
    ("dep",    r"depress|\bphq|ces-?d\b|\bmood\b|\bsad(ness)?\b|\bhads\b|\bmfq\b|\bbdi\b"),
    ("anx",    r"anxi|\bgad-?7?\b|\bnerv|\bworr|\bpanic"),
    ("adhd",   r"\badhd\b|attention|hyperactiv|impulsiv"),
    ("asd",    r"autis|\baq-?\d*\b"),
    ("ple",    r"psychos|psychot|hallucin|paranoi|delusion"),
    ("neuro",  r"neurotic|personality|eysenck|\bneo\b"),
    ("well",   r"well-?being|happi|satisf|quality of life"),
    ("edu",    r"educat|school|qualif|\bliterate|illiterate"),
    ("height", r"height|stature|estatura|\btalla\b"),
    ("bmi",    r"\bbmi\b|body mass|\bweight\b|\bpeso\b"),
])
OTHER_MENTAL_PATTERN = r"mental|psychiatr|cognit|mmse|mini.mental|sleep|stress|emotion"

COVARIATE_PATTERNS = OrderedDict([
    ("age",           r"\bage\b|age at|date of birth|year of birth|birth"),
    ("sex",           r"\bsex\b|gender"),
    ("genetic PCs",   r"principal comp|\bpc ?\d+\b|\bpca\b|eigenvec"),
    ("ancestry",      r"ancestr|admix"),
    ("relatedness",   r"related|kinship|\bking\b|\bibd\b|famil"),
    ("genotype QC",   r"genotyp|sample qc|\bqc\b|batch|array|call rate|heterozyg|sequenc|exome"),
])

# File classification for genetic resources. Order matters: first match wins.
FILE_CATEGORIES = [
    ("Docs / PDFs",                r"\.(pdf|docx?|html?|md)$"),
    ("PLINK1 (bed/bim/fam)",       r"\.(bed|bim|fam)$"),
    ("PLINK2 (pgen/pvar/psam)",    r"\.(pgen|pvar|pvar\.zst|psam)$"),
    ("BGEN (+bgi/sample)",         r"\.(bgen|bgen\.bgi|sample)$"),
    ("VCF/BCF (+index)",           r"\.(vcf|vcf\.gz|vcf\.bgz|bcf)(\.(tbi|csi))?$"),
    ("Imputation INFO / R2",       r"(\.info(\.gz)?$|info|r2|rsq)"),
    ("Relatedness / KING",         r"(\.kin0?$|king|\.pairs$|related|kinship|\.genome$|ibd)"),
    ("PCs / ancestry",             r"(eigenvec|eigenval|\bpcs?\b|_pc|pca|ancestr|admix|\.Q$|\.P$)"),
    ("Sample / variant lists",     r"(\.keep$|\.remove$|\.snplist$|\.extract$|exclu|inclu|\bqc)"),
    ("LD scores",                  r"(l2\.ldscore|ldscore|\.l2\.)"),
    ("Phenotype tables",           r"(pheno|\.csv(\.gz)?$|\.tsv(\.gz)?$|\.txt(\.gz)?$)"),
]

CHROM_RE = re.compile(r"(?:^|[^a-z0-9])(?:chr|c|chrom)_?(\d{1,2}|x|y|mt|xy)(?:[^a-z0-9]|$)", re.I)

# --------------------------------------------------------------------------
# Small utilities
# --------------------------------------------------------------------------


def load_json(path, default=None):
    if not os.path.exists(path):
        return default
    with open(path) as fh:
        txt = fh.read().strip()
    if not txt:
        return default
    return json.loads(txt)


def human_size(n):
    if n is None:
        return "?"
    n = float(n)
    for unit in ["B", "KB", "MB", "GB", "TB", "PB"]:
        if abs(n) < 1024 or unit == "PB":
            return ("%.0f %s" if unit == "B" else "%.1f %s") % (n, unit)
        n /= 1024.0
    return "%.1f PB" % n


def md_escape(text):
    return str(text).replace("|", "\\|").replace("\n", " ")


def chrom_sort_key(c):
    c = c.upper()
    if c.isdigit():
        return (0, int(c))
    return (1, {"X": 23, "Y": 24, "XY": 25, "MT": 26}.get(c, 99))


def describe_chroms(names):
    found = set()
    for n in names:
        for m in CHROM_RE.finditer(n):
            found.add(m.group(1).upper())
    if not found:
        return "-"
    autos = sorted(int(c) for c in found if c.isdigit())
    other = sorted((c for c in found if not c.isdigit()), key=chrom_sort_key)
    parts = []
    if autos:
        missing = [str(i) for i in range(1, 23) if i not in autos]
        if autos == list(range(1, 23)):
            parts.append("1-22")
        elif len(autos) > 3 and missing:
            parts.append("%d autosomes (missing %s)" % (len(autos), ",".join(missing)))
        else:
            parts.append(",".join(str(a) for a in autos))
    parts.extend(other)
    return " + ".join(parts)


def objects(files_json):
    """Normalise dx find data --json output to a list of describe dicts."""
    out = []
    for item in files_json or []:
        d = item.get("describe") or {}
        d.setdefault("id", item.get("id"))
        d.setdefault("project", item.get("project"))
        out.append(d)
    return out


def is_dataset(d):
    types = d.get("types") or []
    return d.get("class") == "record" and ("Dataset" in types or "CohortBrowser" in types)


# --------------------------------------------------------------------------
# Subcommands used by the bash script
# --------------------------------------------------------------------------


def cmd_resolve_project(search_path, name):
    results = load_json(search_path, default=[]) or []
    exact = [r for r in results if (r.get("describe") or {}).get("name") == name]
    pool = exact or results
    if len(pool) == 1:
        print(pool[0]["id"])
        return 0
    sys.stderr.write("Found %d projects matching '%s'\n" % (len(pool), name))
    for r in pool:
        sys.stderr.write("  %s  %s\n" % (r.get("id"), (r.get("describe") or {}).get("name")))
    return 1


def cmd_count_objects(files_path):
    print(len(load_json(files_path, default=[]) or []))
    return 0


def cmd_list_datasets(files_path):
    for d in objects(load_json(files_path, default=[])):
        if is_dataset(d):
            print("%s\t%s" % (d["id"], d.get("name", "")))
    return 0


# --------------------------------------------------------------------------
# Data dictionary reading
# --------------------------------------------------------------------------


def read_dataset_fields(ddir):
    """Return list of field dicts for one dataset directory.

    Handles both `-ddd` output (*.data_dictionary.csv, *.codings.csv) and the
    fallback `--list-fields` output (fields.tsv: "entity.field<TAB>title").
    """
    fields = []
    codings = defaultdict(int)
    if not os.path.isdir(ddir):
        return fields, codings
    for fn in sorted(os.listdir(ddir)):
        path = os.path.join(ddir, fn)
        if fn.endswith(".data_dictionary.csv"):
            with open(path, newline="") as fh:
                for row in csv.DictReader(fh):
                    fields.append({
                        "entity": row.get("entity", ""),
                        "name": row.get("name", ""),
                        "title": row.get("title", ""),
                        "type": row.get("type", ""),
                        "coding": row.get("coding_name", ""),
                        "units": row.get("units", ""),
                        "folder": row.get("folder_path", ""),
                        "description": row.get("description", ""),
                    })
        elif fn.endswith(".codings.csv"):
            with open(path, newline="") as fh:
                for row in csv.DictReader(fh):
                    codings[row.get("coding_name", "")] += 1
    if not fields and os.path.exists(os.path.join(ddir, "fields.tsv")):
        with open(os.path.join(ddir, "fields.tsv")) as fh:
            for line in fh:
                line = line.rstrip("\n")
                if not line:
                    continue
                full, _, title = line.partition("\t")
                ent, _, name = full.partition(".")
                fields.append({"entity": ent, "name": name, "title": title, "type": "",
                               "coding": "", "units": "", "folder": "", "description": ""})
    return fields, codings


def match_fields(fields, pattern):
    rx = re.compile(pattern, re.I)
    hits = []
    for f in fields:
        hay = " ".join([f["name"], f["title"], f["description"], f["folder"]])
        if rx.search(hay):
            hits.append(f)
    return hits


# --------------------------------------------------------------------------
# Summary
# --------------------------------------------------------------------------


def section_project(lines, inv):
    proj = load_json(os.path.join(inv, "project.json"), default={}) or {}
    who = ""
    if os.path.exists(os.path.join(inv, "whoami.txt")):
        with open(os.path.join(inv, "whoami.txt")) as fh:
            who = fh.read().strip()
    lines.append("## Project\n")
    lines.append("| Property | Value |")
    lines.append("|---|---|")
    rows = [
        ("Name", proj.get("name")),
        ("ID", proj.get("id")),
        ("Region", proj.get("region")),
        ("Billed to", proj.get("billTo")),
        ("Your access level", proj.get("level")),
        ("Logged in as", who),
        ("Data usage (GB)", proj.get("dataUsage")),
        ("Sponsored data (GB)", proj.get("sponsoredDataUsage")),
        ("Archived data (GB)", proj.get("archivedDataUsage")),
        ("Download restricted", proj.get("downloadRestricted")),
        ("External upload restricted", proj.get("externalUploadRestricted")),
        ("Protected", proj.get("protected")),
        ("Restricted", proj.get("restricted")),
        ("Contains PHI", proj.get("containsPHI")),
        ("Database UI view only", proj.get("databaseUIViewOnly")),
        ("Default instance type", proj.get("defaultInstanceType")),
    ]
    for k, v in rows:
        if v is not None and v != "":
            lines.append("| %s | %s |" % (k, md_escape(v)))
    lines.append("")
    if proj.get("downloadRestricted"):
        lines.append("> **Downloads are restricted in this project.** Results will need the "
                     "platform's approved egress route. Check this before planning the upload "
                     "of summary statistics.\n")


def section_overview(lines, objs):
    total = sum((d.get("size") or 0) for d in objs)
    lines.append("## Objects overview\n")
    lines.append("Total objects: **%d**; total file size: **%s**\n" % (len(objs), human_size(total)))
    by_class = Counter(d.get("class") for d in objs)
    by_arch = Counter(d.get("archivalState") or "n/a" for d in objs if d.get("class") == "file")
    by_state = Counter(d.get("state") for d in objs)
    lines.append("| Class | Count |")
    lines.append("|---|---|")
    for k, v in by_class.most_common():
        lines.append("| %s | %d |" % (k, v))
    lines.append("")
    if by_arch:
        lines.append("| File archival state | Count |")
        lines.append("|---|---|")
        for k, v in by_arch.most_common():
            lines.append("| %s | %d |" % (k, v))
        lines.append("")
        if any(k in ("archived", "archival", "unarchiving") for k in by_arch):
            lines.append("> Some files are archived: reading them needs an unarchive request, "
                         "which is charged. Check which ones before using them.\n")
    non_closed = {k: v for k, v in by_state.items() if k != "closed"}
    if non_closed:
        lines.append("Objects not in 'closed' state: %s\n" % ", ".join(
            "%s=%d" % kv for kv in sorted(non_closed.items())))


def section_folders(lines, inv, objs, max_depth=4):
    folders_json = load_json(os.path.join(inv, "folders.json"), default={}) or {}
    all_folders = set(folders_json.get("folders") or [])
    agg = defaultdict(lambda: {"n": 0, "size": 0, "ext": Counter(), "examples": []})
    for d in objs:
        folder = d.get("folder") or "/"
        parts = [p for p in folder.split("/") if p]
        key = "/" + "/".join(parts[:max_depth])
        a = agg[key]
        a["n"] += 1
        a["size"] += d.get("size") or 0
        name = d.get("name") or ""
        m = re.search(r"(\.[A-Za-z0-9]+(\.(gz|bgz|zst|bgi|tbi|csi))?)$", name)
        a["ext"][m.group(1) if m else "(none)"] += 1
        if len(a["examples"]) < 3:
            a["examples"].append(name)
    for f in all_folders:
        parts = [p for p in f.split("/") if p]
        key = "/" + "/".join(parts[:max_depth])
        agg.setdefault(key, {"n": 0, "size": 0, "ext": Counter(), "examples": []})
    lines.append("## Folder tree (aggregated to depth %d)\n" % max_depth)
    lines.append("| Folder | Objects | Size | Main extensions | Examples |")
    lines.append("|---|---|---|---|---|")
    for key in sorted(agg):
        a = agg[key]
        exts = ", ".join("%s (%d)" % kv for kv in a["ext"].most_common(4)) or "-"
        ex = "<br>".join(md_escape(e) for e in a["examples"]) or "(empty)"
        lines.append("| `%s` | %d | %s | %s | %s |" % (
            md_escape(key), a["n"], human_size(a["size"]), exts, ex))
    lines.append("")


def section_genetic_files(lines, objs):
    cats = OrderedDict((c, []) for c, _ in FILE_CATEGORIES)
    for d in objs:
        if d.get("class") != "file":
            continue
        name = d.get("name") or ""
        for cat, pat in FILE_CATEGORIES:
            if re.search(pat, name, re.I):
                cats[cat].append(d)
                break
    lines.append("## Genetic and analysis-relevant files\n")
    lines.append("| Category | Files | Size | Chromosomes | Folders | Example |")
    lines.append("|---|---|---|---|---|---|")
    for cat, items in cats.items():
        if not items:
            lines.append("| %s | 0 | - | - | - | - |" % cat)
            continue
        size = sum(d.get("size") or 0 for d in items)
        folders = sorted(set(d.get("folder") or "/" for d in items))
        folder_txt = "<br>".join("`%s`" % md_escape(f) for f in folders[:4])
        if len(folders) > 4:
            folder_txt += "<br>(+%d more)" % (len(folders) - 4)
        lines.append("| %s | %d | %s | %s | %s | %s |" % (
            cat, len(items), human_size(size), describe_chroms([d.get("name", "") for d in items]),
            folder_txt, md_escape(items[0].get("name", ""))))
    lines.append("")
    # Largest files: where the cost of reading data will sit
    files = sorted((d for d in objs if d.get("class") == "file"),
                   key=lambda d: d.get("size") or 0, reverse=True)[:15]
    if files:
        lines.append("### 15 largest files\n")
        lines.append("| File | Folder | Size | Archival |")
        lines.append("|---|---|---|---|")
        for d in files:
            lines.append("| %s | `%s` | %s | %s |" % (
                md_escape(d.get("name")), md_escape(d.get("folder")), human_size(d.get("size")),
                d.get("archivalState") or "-"))
        lines.append("")


def field_rows(hits, limit=12):
    rows = []
    for f in hits[:limit]:
        rows.append("`%s.%s` %s%s%s" % (
            md_escape(f["entity"]), md_escape(f["name"]),
            md_escape(f["title"]) if f["title"] else "",
            (" [%s]" % md_escape(f["type"])) if f["type"] else "",
            (" (coding %s)" % md_escape(f["coding"])) if f["coding"] else ""))
    if len(hits) > limit:
        rows.append("... +%d more" % (len(hits) - limit))
    return "<br>".join(rows) if rows else "-"


def section_datasets(lines, inv, objs):
    datasets = [d for d in objs if is_dataset(d)]
    lines.append("## Datasets (phenotype databases)\n")
    if not datasets:
        lines.append("No Dataset records found. Phenotypes may be delivered as files instead: "
                     "see the 'Phenotype tables' row above.\n")
        return
    for d in datasets:
        ddir = os.path.join(inv, "datasets", d["id"])
        fields, codings = read_dataset_fields(ddir)
        lines.append("### %s (`%s`, folder `%s`)\n" % (
            md_escape(d.get("name")), d["id"], md_escape(d.get("folder"))))
        if not fields:
            lines.append("Dictionary not available (see inventory.log).\n")
            continue
        per_entity = Counter(f["entity"] for f in fields)
        lines.append("%d fields across %d entities; %d codings.\n" % (
            len(fields), len(per_entity), len(codings)))
        lines.append("| Entity | Fields |")
        lines.append("|---|---|")
        for ent, n in per_entity.most_common():
            lines.append("| %s | %d |" % (md_escape(ent), n))
        lines.append("")

        lines.append("#### SOP phenotypes: candidate fields\n")
        lines.append("| Code | Matches | Candidate fields |")
        lines.append("|---|---|---|")
        for code, pat in PHENOTYPE_PATTERNS.items():
            hits = match_fields(fields, pat)
            lines.append("| %s | %d | %s |" % (code, len(hits), field_rows(hits)))
        other = match_fields(fields, OTHER_MENTAL_PATTERN)
        lines.append("| (other mental health / cognition / sleep) | %d | %s |" % (
            len(other), field_rows(other)))
        lines.append("")

        lines.append("#### Covariates and genetic metadata: candidate fields\n")
        lines.append("| Need | Matches | Candidate fields |")
        lines.append("|---|---|---|")
        for need, pat in COVARIATE_PATTERNS.items():
            hits = match_fields(fields, pat)
            lines.append("| %s | %d | %s |" % (need, len(hits), field_rows(hits)))
        lines.append("")
        lines.append("Keyword matching is deliberately broad: treat these as leads to check, "
                     "not confirmed definitions.\n")


def section_executions(lines, inv):
    ex = load_json(os.path.join(inv, "executions.json"), default=[]) or []
    lines.append("## Executions already run in this project\n")
    if not ex:
        lines.append("None found.\n")
        return
    descs = [e.get("describe") or e for e in ex]
    states = Counter(d.get("state") for d in descs)
    names = Counter(d.get("executableName") or d.get("name") for d in descs)
    prices = [d.get("totalPrice") for d in descs if isinstance(d.get("totalPrice"), (int, float))]
    lines.append("%d executions; states: %s\n" % (
        len(descs), ", ".join("%s=%d" % kv for kv in states.most_common())))
    if prices:
        lines.append("Total recorded price: %.2f (billing currency)\n" % sum(prices))
    lines.append("| Executable | Runs |")
    lines.append("|---|---|")
    for k, v in names.most_common(15):
        lines.append("| %s | %d |" % (md_escape(k), v))
    lines.append("")


def cmd_summarise(inv):
    objs = objects(load_json(os.path.join(inv, "files.json"), default=[]))
    lines = ["# DNAnexus inventory\n",
             "Generated %s from metadata only (no jobs run, no participant data downloaded).\n"
             % datetime.now(timezone.utc).strftime("%Y-%m-%d %H:%M UTC")]
    section_project(lines, inv)
    section_overview(lines, objs)
    section_folders(lines, inv, objs)
    section_genetic_files(lines, objs)
    section_datasets(lines, inv, objs)
    section_executions(lines, inv)
    print("\n".join(lines))
    return 0


def main(argv):
    if len(argv) < 2:
        sys.stderr.write(__doc__)
        return 64
    cmd, args = argv[1], argv[2:]
    if cmd == "resolve-project" and len(args) == 2:
        return cmd_resolve_project(*args)
    if cmd == "count-objects" and len(args) == 1:
        return cmd_count_objects(*args)
    if cmd == "list-datasets" and len(args) == 1:
        return cmd_list_datasets(*args)
    if cmd == "summarise" and len(args) == 1:
        return cmd_summarise(*args)
    sys.stderr.write(__doc__)
    return 64


if __name__ == "__main__":
    sys.exit(main(sys.argv))
