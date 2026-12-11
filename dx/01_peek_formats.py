#!/usr/bin/env python3
"""Peek inside representative DNAnexus files without downloading them.

Run after dx/00_inventory.sh. For one representative file per format and
folder (chromosome 22 where there is one, else the smallest), it reads only
what is needed to learn the format:

    VCF / BCF   the ## meta-header (build, imputation INFO fields, FORMAT
                fields); stops before the #CHROM sample-ID line, which is
                discarded and never written
    BGEN        the header block: variant count, sample count, compression,
                layout, whether sample IDs are embedded
    PGEN        the 11-byte header: variant and sample counts
    BED         the 3-byte magic; sample count estimated from file size and
                the matching .bim
    BIM / PVAR  the first lines (variant-level only); a .bim under 64 MB is
                read whole to count variants per chromosome
    INFO / R2   the header and first five variants
    Docs        PDFs, Markdown, HTML and Word files under 25 MB, read whole

Files with one row per participant (.fam, .psam, .sample, KING tables, PC
and phenotype tables, keep/remove lists) are never read. Reads use HTTP byte
ranges on short-lived download URLs; URLs are never printed or saved. No jobs
are run. The script reports the total bytes fetched.

Usage:
    python3 dx/01_peek_formats.py                  # latest inventory/<stamp>/
    python3 dx/01_peek_formats.py inventory/<stamp>
Writes <inventory>/peek/ and <inventory>/PEEK.md.
"""

import json
import os
import re
import shutil
import struct
import subprocess
import sys
import zlib
from collections import defaultdict

DX = os.environ.get("DX", "dx")
MAX_READS = 30
DOC_MAX_BYTES = 25 * 1024 * 1024
BIM_COUNT_MAX_BYTES = 64 * 1024 * 1024

# kind -> (filename regex, bytes to fetch or None for whole file)
READABLE = [
    ("vcf",   r"\.(vcf\.gz|vcf\.bgz)$", 256 * 1024),
    ("bcf",   r"\.bcf$",                256 * 1024),
    ("bgen",  r"\.bgen$",               4 * 1024),
    ("pgen",  r"\.pgen$",               16),
    ("bed",   r"\.bed$",                3),
    ("bim",   r"\.bim$",                16 * 1024),
    ("pvar",  r"\.pvar(\.zst)?$",       64 * 1024),
    ("info",  r"\.info(\.gz)?$",        64 * 1024),
    ("doc",   r"\.(pdf|md|html?|docx?)$", None),
]
# Never read: one row per participant
PARTICIPANT_LEVEL = (r"\.(fam|psam|sample|kin0|king|pairs|eigenvec|keep|remove|csv|tsv|txt|"
                     r"csv\.gz|tsv\.gz|txt\.gz|tab|tab\.gz|parquet|Q)$")
CHR22 = re.compile(r"(?:^|[^a-z0-9])(?:chr|c)_?22(?:[^0-9]|$)", re.I)
GRCH38_CHR1 = 248956422
GRCH37_CHR1 = 249250621

FETCHED = {"bytes": 0}


# --------------------------------------------------------------------------
# dx and HTTP helpers
# --------------------------------------------------------------------------


def run_dx(args):
    p = subprocess.run([DX] + args, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       universal_newlines=True)
    return p.returncode, p.stdout, p.stderr


def download_url(proj, fid):
    """Short-lived pre-authenticated URL, or (None, reason)."""
    rc, out, err = run_dx(["make_download_url", "%s:%s" % (proj, fid), "--duration", "10m"])
    if rc != 0:
        reason = (err.strip().splitlines() or ["unknown error"])[-1]
        return None, reason[:200]
    return out.strip(), None


def fetch(url, start=0, end=None):
    """Fetch a byte range (inclusive end) or the whole file. URL passed on stdin."""
    args = ["curl", "-sS", "-f", "-L", "--max-time", "120", "-K", "-"]
    if end is not None:
        args[1:1] = ["-r", "%d-%d" % (start, end)]
    p = subprocess.run(args, input=('url = "%s"\n' % url).encode(),
                       stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    if p.returncode != 0:
        raise IOError("curl failed: %s" % p.stderr.decode(errors="replace").strip()[:200])
    data = p.stdout
    if end is not None and len(data) > end - start + 1:
        data = data[: end - start + 1]      # server ignored Range: keep only what we asked for
    FETCHED["bytes"] += len(data)
    return data


def gunzip_prefix(data):
    """Decompress as much of a (multi-member, possibly truncated) gzip stream as possible."""
    out = []
    while data:
        d = zlib.decompressobj(16 + zlib.MAX_WBITS)
        try:
            out.append(d.decompress(data))
        except zlib.error:
            break
        data = d.unused_data
        if not d.eof:
            break
    return b"".join(out)


# --------------------------------------------------------------------------
# Format parsers (pure functions; unit-tested)
# --------------------------------------------------------------------------


def parse_vcf_meta(text):
    """Parse ## lines; stop at #CHROM. Returns (summary dict, meta lines)."""
    meta, complete = [], False
    for line in text.split("\n"):
        if line.startswith("#CHROM"):
            complete = True
            break
        if line.startswith("##"):
            meta.append(line)
        elif line:
            break
    info = re.findall(r"^##INFO=<ID=([^,>]+)(?:.*?Description=\"([^\"]*)\")?", "\n".join(meta), re.M)
    fmt = re.findall(r"^##FORMAT=<ID=([^,>]+)(?:.*?Description=\"([^\"]*)\")?", "\n".join(meta), re.M)
    contigs = re.findall(r"^##contig=<ID=([^,>]+)(?:,length=(\d+))?", "\n".join(meta), re.M)
    keys = sorted(set(re.findall(r"^##([A-Za-z_]+)=", "\n".join(meta), re.M)))
    build = "unknown"
    for cid, length in contigs:
        if cid in ("chr1", "1") and length:
            build = {GRCH38_CHR1: "GRCh38", GRCH37_CHR1: "GRCh37"}.get(int(length), "other")
    if build == "unknown" and contigs:
        build = "GRCh38 (chr-prefixed contigs)" if contigs[0][0].startswith("chr") else "unknown (no chr1 length)"
    simple = {}
    for line in meta:
        m = re.match(r"^##(fileformat|filedate|source|reference|imputation|phasing|minimac\w*|"
                     r"pipeline\w*|ref\w*panel\w*)=(.*)$", line, re.I)
        if m:
            simple[m.group(1)] = m.group(2)[:200]
    return {"complete": complete, "n_meta_lines": len(meta), "info": info, "format": fmt,
            "contigs": [c for c, _ in contigs], "build": build, "keys": keys,
            "simple": simple}, meta


def parse_bcf(raw):
    data = gunzip_prefix(raw)
    if not data.startswith(b"BCF\x02"):
        return None, "not a BCF2 file"
    l_text = struct.unpack("<I", data[5:9])[0]
    return data[9:9 + l_text].decode(errors="replace"), None


def parse_bgen_header(data):
    if len(data) < 24:
        return {"error": "too few bytes"}
    offset, lh, m, n = struct.unpack("<IIII", data[0:16])
    magic = data[16:20]
    if magic not in (b"bgen", b"\x00\x00\x00\x00"):
        return {"error": "bad magic %r" % magic}
    flags = struct.unpack("<I", data[4 + lh - 4: 4 + lh])[0]
    comp = {0: "none", 1: "zlib", 2: "zstd"}.get(flags & 3, "unknown")
    layout = (flags >> 2) & 0xF
    return {"variants": m, "samples": n, "compression": comp, "layout": layout,
            "sample_ids_in_file": bool(flags >> 31), "free_data_bytes": lh - 20,
            "offset": offset}


def parse_pgen_header(data):
    if len(data) < 3 or data[0:2] != b"\x6c\x1b":
        return {"error": "not a PGEN file"}
    mode = data[2]
    out = {"storage_mode": "0x%02x" % mode}
    if mode in (0x10, 0x11) and len(data) >= 11:
        out["variants"], out["samples"] = struct.unpack("<II", data[3:11])
    elif mode == 0x01:
        out["note"] = "PLINK 1 .bed-compatible mode; counts come from .pvar/.psam"
    return out


def parse_bed_magic(data):
    if data[:3] == b"\x6c\x1b\x01":
        return "PLINK 1 BED, variant-major"
    if data[:3] == b"\x6c\x1b\x00":
        return "PLINK 1 BED, sample-major (unusual)"
    return "unexpected magic %r" % data[:3]


def bed_sample_range(bed_size, n_variants):
    """Samples implied by .bed size: bytes per variant = ceil(N/4)."""
    if not n_variants or (bed_size - 3) % n_variants:
        return None
    per = (bed_size - 3) // n_variants
    return (4 * (per - 1) + 1, 4 * per)


def summarise_bim(text):
    counts = defaultdict(int)
    n = 0
    for line in text.splitlines():
        if not line.strip():
            continue
        n += 1
        counts[line.split()[0]] += 1
    return n, dict(counts)


def first_lines(text, k):
    return [l for l in text.splitlines() if l.strip()][:k]


# --------------------------------------------------------------------------
# Selection
# --------------------------------------------------------------------------


def kind_of(name):
    if re.search(PARTICIPANT_LEVEL, name, re.I):
        return "participant"
    for kind, pat, _ in READABLE:
        if re.search(pat, name, re.I):
            return kind
    return None


def choose(objs):
    groups = defaultdict(list)
    skipped = defaultdict(int)
    for d in objs:
        if d.get("class") != "file":
            continue
        k = kind_of(d.get("name", ""))
        if k == "participant":
            skipped[os.path.splitext(d["name"])[1] or d["name"]] += 1
            continue
        if k is None:
            continue
        if k == "doc" and (d.get("size") or 0) > DOC_MAX_BYTES:
            continue
        groups[(d.get("folder", "/"), k)].append(d)
    picks = []
    for (folder, k), items in sorted(groups.items()):
        if k == "doc":
            picks.extend(items)          # every small doc
            continue
        items.sort(key=lambda d: (0 if CHR22.search(d.get("name", "")) else 1, d.get("size") or 0))
        picks.append(items[0])
    order = {k: i for i, (k, _, _) in enumerate(READABLE)}
    picks.sort(key=lambda d: (order[kind_of(d["name"])], d.get("folder", ""), d.get("name", "")))
    return picks[:MAX_READS], dict(skipped), len(picks)


# --------------------------------------------------------------------------
# Main
# --------------------------------------------------------------------------


def latest_inventory(repo):
    base = os.path.join(repo, "inventory")
    dirs = sorted(d for d in os.listdir(base) if os.path.isdir(os.path.join(base, d))) if os.path.isdir(base) else []
    if not dirs:
        sys.exit("No inventory found. Run: bash dx/00_inventory.sh")
    return os.path.join(base, dirs[-1])


def human(n):
    for u in ["B", "KB", "MB", "GB"]:
        if n < 1024 or u == "GB":
            return ("%d %s" if u == "B" else "%.1f %s") % (n, u)
        n /= 1024.0


def peek_one(proj, d, outdir, bim_counts):
    name, kind, size = d["name"], kind_of(d["name"]), d.get("size") or 0
    rec = {"name": name, "folder": d.get("folder"), "id": d["id"], "kind": kind, "size": size,
           "archival": d.get("archivalState")}
    rc, out, _ = run_dx(["describe", "%s:%s" % (proj, d["id"]), "--json", "--details"])
    if rc == 0:
        desc = json.loads(out)
        rec["details"] = desc.get("details") or {}
        rec["properties"] = desc.get("properties") or {}
        rec["media"] = desc.get("media")
    if d.get("archivalState") not in (None, "live"):
        rec["status"] = "not read: file is %s" % d.get("archivalState")
        return rec
    url, err = download_url(proj, d["id"])
    if not url:
        rec["status"] = "not read: download URL refused (%s)" % err
        return rec
    nbytes = dict((k, b) for k, _, b in READABLE)[kind]
    try:
        if kind == "vcf":
            text = gunzip_prefix(fetch(url, 0, nbytes - 1)).decode(errors="replace")
            rec["vcf"], meta = parse_vcf_meta(text)
            with open(os.path.join(outdir, name + ".meta_header.txt"), "w") as fh:
                fh.write("\n".join(meta) + "\n")
        elif kind == "bcf":
            text, e = parse_bcf(fetch(url, 0, nbytes - 1))
            if e:
                rec["status"] = e
            else:
                rec["vcf"], meta = parse_vcf_meta(text)
                with open(os.path.join(outdir, name + ".meta_header.txt"), "w") as fh:
                    fh.write("\n".join(meta) + "\n")
        elif kind == "bgen":
            rec["bgen"] = parse_bgen_header(fetch(url, 0, nbytes - 1))
        elif kind == "pgen":
            rec["pgen"] = parse_pgen_header(fetch(url, 0, nbytes - 1))
        elif kind == "bed":
            rec["bed"] = {"magic": parse_bed_magic(fetch(url, 0, nbytes - 1))}
        elif kind == "bim":
            if size <= BIM_COUNT_MAX_BYTES:
                text = fetch(url).decode(errors="replace")
                n, per_chr = summarise_bim(text)
                rec["bim"] = {"variants": n, "per_chrom": per_chr}
                bim_counts[(d.get("folder"), name[:-4])] = n
            else:
                text = fetch(url, 0, nbytes - 1).decode(errors="replace")
                rec["bim"] = {"variants": None}
            rec["head"] = first_lines(text, 5)
        elif kind == "pvar":
            raw = fetch(url, 0, nbytes - 1)
            if name.endswith(".zst"):
                if not shutil.which("zstd"):
                    rec["status"] = "fetched but not decoded: zstd not installed"
                    return rec
                p = subprocess.run(["zstd", "-dc"], input=raw, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                raw = p.stdout
            text = raw.decode(errors="replace")
            rec["head"] = [l for l in first_lines(text, 40) if not l.startswith("##")][:6]
        elif kind == "info":
            raw = fetch(url, 0, nbytes - 1)
            text = (gunzip_prefix(raw) if name.endswith(".gz") else raw).decode(errors="replace")
            rec["head"] = first_lines(text, 6)
        elif kind == "doc":
            data = fetch(url)
            docdir = os.path.join(outdir, "docs")
            os.makedirs(docdir, exist_ok=True)
            with open(os.path.join(docdir, name), "wb") as fh:
                fh.write(data)
            rec["status"] = "saved to peek/docs/"
        rec.setdefault("status", "read")
    except (IOError, OSError, ValueError, struct.error) as e:
        rec["status"] = "error: %s" % e
    return rec


def write_report(inv, recs, skipped, n_candidates):
    L = ["# Format peek\n",
         "Headers and byte ranges only; no participant-level rows read. "
         "Total fetched: **%s**.\n" % human(FETCHED["bytes"])]
    if n_candidates > len(recs):
        L.append("Read %d of %d candidate files (cap %d).\n" % (len(recs), n_candidates, MAX_READS))
    L.append("| File | Folder | Kind | Size | Result |")
    L.append("|---|---|---|---|---|")
    for r in recs:
        res = r.get("status", "")
        if "vcf" in r:
            v = r["vcf"]
            res = "%s; build %s; INFO: %s; FORMAT: %s" % (
                "header complete" if v["complete"] else "header truncated", v["build"],
                ", ".join(i for i, _ in v["info"]) or "-", ", ".join(f for f, _ in v["format"]) or "-")
        elif "bgen" in r:
            b = r["bgen"]
            res = b.get("error") or "%s variants x %s samples; %s, layout %s; sample IDs in file: %s" % (
                b["variants"], b["samples"], b["compression"], b["layout"], b["sample_ids_in_file"])
        elif "pgen" in r:
            p = r["pgen"]
            res = p.get("error") or ("%s variants x %s samples (mode %s)" % (
                p.get("variants", "?"), p.get("samples", "?"), p["storage_mode"]))
        elif "bed" in r:
            res = r["bed"]["magic"]
            if r["bed"].get("samples"):
                res += "; implies %s samples" % r["bed"]["samples"]
        elif "bim" in r and r["bim"].get("variants"):
            res = "%d variants; chromosomes: %s" % (r["bim"]["variants"], ", ".join(
                "%s (%d)" % kv for kv in sorted(r["bim"]["per_chrom"].items(),
                                               key=lambda kv: (len(kv[0]), kv[0]))))
        L.append("| %s | `%s` | %s | %s | %s |" % (r["name"], r["folder"], r["kind"], human(r["size"]),
                                                    res.replace("|", "\\|")))
    L.append("")
    for r in recs:
        extras = []
        if r.get("head"):
            extras.append("First lines:\n\n```\n%s\n```" % "\n".join(l[:300] for l in r["head"]))
        if "vcf" in r:
            v = r["vcf"]
            extras.append("Meta keys: %s; %d contigs (%s%s)" % (
                ", ".join(v["keys"]), len(v["contigs"]), ", ".join(v["contigs"][:5]),
                ", ..." if len(v["contigs"]) > 5 else ""))
            for k, val in v["simple"].items():
                extras.append("- `%s` = %s" % (k, val))
            for i, desc in v["info"]:
                extras.append("- INFO `%s`: %s" % (i, desc))
            for f, desc in v["format"]:
                extras.append("- FORMAT `%s`: %s" % (f, desc))
        if r.get("details") or r.get("properties"):
            extras.append("Details/properties:\n\n```json\n%s\n```" % json.dumps(
                {"details": r.get("details"), "properties": r.get("properties")}, indent=1)[:2000])
        if extras:
            L.append("### %s\n" % r["name"])
            L.extend(extras)
            L.append("")
    if skipped:
        L.append("## Not read by design (participant-level)\n")
        L.append("| Extension | Files |")
        L.append("|---|---|")
        for ext, n in sorted(skipped.items()):
            L.append("| %s | %d |" % (ext, n))
        L.append("")
    with open(os.path.join(inv, "PEEK.md"), "w") as fh:
        fh.write("\n".join(L))


def main(argv):
    repo = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    inv = argv[1] if len(argv) > 1 else latest_inventory(repo)
    with open(os.path.join(inv, "project.json")) as fh:
        proj = json.load(fh)["id"]
    with open(os.path.join(inv, "files.json")) as fh:
        objs = [dict(item.get("describe") or {}, id=item["id"]) for item in json.load(fh)]
    picks, skipped, n_candidates = choose(objs)
    outdir = os.path.join(inv, "peek")
    os.makedirs(outdir, exist_ok=True)
    recs, bim_counts = [], {}
    # bims first so .bed sample counts can use them
    for d in sorted(picks, key=lambda d: 0 if kind_of(d["name"]) == "bim" else 1):
        sys.stderr.write("peek: %s%s\n" % (d.get("folder", "/").rstrip("/") + "/", d["name"]))
        recs.append(peek_one(proj, d, outdir, bim_counts))
    for r in recs:
        if r["kind"] == "bed" and "bed" in r:
            n = bim_counts.get((r["folder"], r["name"][:-4]))
            rng = bed_sample_range(r["size"], n) if n else None
            if rng:
                r["bed"]["samples"] = str(rng[1]) if rng[0] == rng[1] else "%d-%d" % rng
    order = {d["id"]: i for i, d in enumerate(picks)}
    recs.sort(key=lambda r: order[r["id"]])
    with open(os.path.join(outdir, "peek.json"), "w") as fh:
        json.dump({"fetched_bytes": FETCHED["bytes"], "files": recs}, fh, indent=1)
    write_report(inv, recs, skipped, n_candidates)
    sys.stderr.write("peek: done; fetched %s; see %s\n" % (human(FETCHED["bytes"]), os.path.join(inv, "PEEK.md")))
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
