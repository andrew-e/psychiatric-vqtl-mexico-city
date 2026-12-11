#!/usr/bin/env python3
"""Offline stand-in for the `dx` CLI, used by tests/test_inventory.py.

Returns made-up metadata shaped like real dx output (dx find data --verbose
--json, dx describe --json, extract_dataset -ddd CSVs) for a project laid out
roughly as a dispensed MCPS project might be. No real file names or IDs.

Environment switches:
    STUB_LOGGED_OUT=1   make `dx whoami` fail
    STUB_NO_PANDAS=1    make `extract_dataset -ddd` fail (forces the fallback)
    STUB_DL_BLOCKED=1   make `make_download_url` fail (download-restricted project)
    STUB_DATA_DIR=dir   serve file contents from dir/<name> as file:// URLs, and
                        report the real size of any file present there
    STUB_CALL_LOG=path  append each call's arguments to path (one JSON per line)
    STUB_CAT_DIR=dir    `dx cat project:<file-id>` streams dir/<file-id>
    STUB_EXISTING=paths newline-separated project paths that `dx describe`/`dx ls` report as present
"""

import csv
import json
import os
import sys

PROJ = "project-STUB000000000000000001"
DATASET = "record-STUB000000000000000099"


def f(fid, name, folder, size, archival="live", cls="file", types=None):
    d = {"id": fid, "project": PROJ, "class": cls, "name": name, "folder": folder,
         "size": size, "state": "closed", "archivalState": archival, "types": types or [],
         "hidden": False, "created": 0, "modified": 0}
    if cls != "file":
        d.pop("size")
        d.pop("archivalState")
    else:
        real = os.path.join(os.environ.get("STUB_DATA_DIR", "/nonexistent"), name)
        if os.path.exists(real):
            d["size"] = os.path.getsize(real)
    return {"project": PROJ, "id": fid, "describe": d}


def files():
    out, i = [], 0
    geno = "/Bulk/Genotype Results/Genotype calls"
    for ext, size in (("bed", 9_000_000_000), ("bim", 25_000_000), ("fam", 3_000_000)):
        i += 1
        out.append(f("file-%04d" % i, "mcps_gsa_qc.%s" % ext, geno, size))
    imp = "/Bulk/Imputation/TOPMed"
    for c in list(range(1, 23)) + ["X"]:
        for ext, size in (("dose.vcf.gz", 40_000_000_000), ("dose.vcf.gz.tbi", 2_000_000),
                          ("info.gz", 800_000_000)):
            i += 1
            out.append(f("file-%04d" % i, "chr%s.%s" % (c, ext), imp, size,
                         archival="archived" if c == "X" else "live"))
    i += 1
    out.append(f("file-%04d" % i, "mcps_king.kin0", "/Bulk/Derived/Relatedness", 120_000_000))
    for name, folder, size in (
            ("chr22.bgen", "/Bulk/Imputation/MCPS10k", 5_000_000_000),
            ("chr22.bgen.bgi", "/Bulk/Imputation/MCPS10k", 50_000_000),
            ("chr22.sample", "/Bulk/Imputation/MCPS10k", 300_000),
            ("mcps_wes_chr22.pgen", "/Bulk/Exome", 2_000_000_000),
            ("mcps_wes_chr22.pvar", "/Bulk/Exome", 30_000_000),
            ("mcps_wes_chr22.psam", "/Bulk/Exome", 3_000_000),
            ("mcps_pcs.tsv", "/Bulk/Derived/PCs", 40_000_000)):
        i += 1
        out.append(f("file-%04d" % i, name, folder, size))
    i += 1
    out.append(f("file-%04d" % i, "MCPS_user_guide.pdf", "/Documentation", 2_000_000))
    out.append(f(DATASET, "mcps_baseline.dataset", "/", None, cls="record", types=["Dataset"]))
    out.append(f("database-STUB00000000000000000007", "mcps_db", "/", None, cls="database"))
    return out


FIELDS = [
    # entity, name, type, primary_key_type, coding_name, title, units, folder_path
    ("participant", "eid", "string", "global", "", "Participant ID", "", "Baseline"),
    ("participant", "p2", "integer", "", "", "Age at recruitment", "years", "Baseline > Socio-demographic characteristics"),
    ("participant", "p3", "integer", "", "coding_3", "Sex", "", "Baseline > Socio-demographic characteristics"),
    ("participant", "p6", "integer", "", "coding_6", "Educational achievement", "", "Baseline > Socio-demographic characteristics"),
    ("participant", "p60", "double", "", "", "Height", "cm", "Baseline > Physical measurements"),
    ("participant", "p61", "double", "", "", "Weight", "kg", "Baseline > Physical measurements"),
    ("participant", "p70", "double", "", "", "Body mass index (BMI)", "kg/m2", "Baseline > Physical measurements"),
    ("participant", "p1216", "double", "", "", "Indigenous American (AMR) - inferred proportion", "", "Genomics > Genomic ancestry"),
    ("participant", "p1220", "double", "", "", "PC 1", "", "Genomics > Population structure: genetic principal components"),
    ("participant", "p1218", "integer", "", "", "Set of participants unrelated to the 3rd degree", "", "Genomics > Relatedness"),
    ("participant", "p20020", "integer", "", "", "MMSE total score", "", "Resurvey > Mini Mental State Examination"),
]


def write_ddd(outdir):
    os.makedirs(outdir, exist_ok=True)
    with open(os.path.join(outdir, "mcps_baseline.data_dictionary.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["entity", "name", "type", "primary_key_type", "coding_name", "concept",
                    "description", "folder_path", "is_multi_select", "is_sparse_coding",
                    "linkout", "longitudinal_axis_type", "referenced_entity_field",
                    "relationship", "title", "units"])
        for ent, name, typ, pk, coding, title, units, folder in FIELDS:
            w.writerow([ent, name, typ, pk, coding, "", "", folder, "", "", "", "", "", "",
                        title, units])
    with open(os.path.join(outdir, "mcps_baseline.codings.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["coding_name", "code", "meaning", "concept", "display_order", "parent_code"])
        w.writerow(["coding_3", "1", "Male", "", "", ""])
        w.writerow(["coding_3", "2", "Female", "", "", ""])
        for code, meaning in (("251", "Illiterate"), ("2513", "Complete university")):
            w.writerow(["coding_6", code, meaning, "", "", ""])
    with open(os.path.join(outdir, "mcps_baseline.entity_dictionary.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["entity", "entity_title"])
        w.writerow(["participant", "Participant"])


def by_id(fid):
    for item in files():
        if item["id"] == fid:
            return item["describe"]
    return None


def main(argv):
    a = argv[1:]
    if os.environ.get("STUB_CALL_LOG"):
        with open(os.environ["STUB_CALL_LOG"], "a") as fh:
            fh.write(json.dumps(a) + "\n")
    if a[:1] == ["cat"]:
        path = os.path.join(os.environ["STUB_CAT_DIR"], a[1].split(":", 1)[1])
        try:
            with open(path, "rb") as fh:
                while True:
                    chunk = fh.read(65536)
                    if not chunk:
                        break
                    sys.stdout.buffer.write(chunk)
            sys.stdout.buffer.flush()
        except BrokenPipeError:
            pass
        return 0
    existing = [x for x in os.environ.get("STUB_EXISTING", "").splitlines() if x.strip()]
    if a[:1] == ["describe"] and ":" in a[1] and a[1].split(":", 1)[1].startswith("/"):
        path = a[1].split(":", 1)[1]
        if path in existing:
            print(os.path.basename(path))
            return 0
        sys.stderr.write("ResolutionError: could not resolve %s\n" % path)
        return 3
    if a[:1] == ["ls"]:
        folder = a[1].split(":", 1)[1].rstrip("/")
        for x in existing:
            if os.path.dirname(x) == folder:
                print(os.path.basename(x))
        return 0
    if a[:1] in (["mkdir"], ["mv"]):
        return 0
    if a[:1] == ["upload"]:
        print("file-UPLOADED%04d" % (abs(hash(a[1])) % 10000))
        return 0
    if a[:1] == ["run"]:
        # mirror real dx argument checks that the launcher must satisfy
        if "--project" in a and ("--destination" in a or "--folder" in a):
            sys.stderr.write("dxpy.exceptions.DXCLIError: Options --project and --folder/--destination "
                             "cannot be specified together.\n")
            return 3
        dest = a[a.index("--destination") + 1] if "--destination" in a else ""
        if not dest.startswith("project-") or ":" not in dest:
            sys.stderr.write("stub: --destination must be project-qualified\n")
            return 3
        if not any(x.startswith("-icmd=") for x in a) or "--cost-limit" not in a:
            sys.stderr.write("stub: launcher must pass -icmd= and --cost-limit\n")
            return 3
        print("job-STUB0000000000000000001")
        return 0
    if a[:1] == ["watch"]:
        print("# MCPS platform peek")
        print("stub report")
        return 0
    if a[:1] == ["describe"] and a[1].startswith("job-"):
        print(json.dumps({"id": a[1], "state": "done", "totalPrice": 0.12}))
        return 0
    if a[:1] == ["make_download_url"]:
        d = by_id(a[1].split(":", 1)[1])
        if os.environ.get("STUB_DL_BLOCKED"):
            sys.stderr.write("PermissionDenied: download of data from this project is restricted\n")
            return 3
        print("file://" + os.path.join(os.environ["STUB_DATA_DIR"], d["name"]))
        return 0
    if a[:1] == ["describe"] and a[1].startswith(PROJ + ":"):
        d = dict(by_id(a[1].split(":", 1)[1]))
        d["details"] = {"build": "GRCh38"} if d["name"].endswith(".bgen") else {}
        d["properties"] = {}
        print(json.dumps(d))
        return 0
    if a[:1] == ["--version"]:
        print("dx v0.000.0-stub")
        return 0
    if a[:1] == ["whoami"]:
        if os.environ.get("STUB_LOGGED_OUT"):
            sys.stderr.write("InvalidAuthentication: the token could not be found\n")
            return 3
        print("stub-user")
        return 0
    if a[:2] == ["find", "projects"]:
        if "--json" in a:
            print(json.dumps([{"id": PROJ, "describe": {"name": "2025-087_GibranHemani"}},
                              {"id": "project-OTHER", "describe": {"name": "2025-087_GibranHemani_old"}}]))
        else:
            print("%s : 2025-087_GibranHemani (VIEW)" % PROJ)
        return 0
    if a[:1] == ["describe"] and a[1] == PROJ:
        print(json.dumps({"id": PROJ, "name": "2025-087_GibranHemani", "region": "aws:eu-west-2",
                          "billTo": "org-stub", "level": "CONTRIBUTE", "dataUsage": 4321.5,
                          "archivedDataUsage": 40.0, "downloadRestricted": True,
                          "protected": True}))
        return 0
    if a[:1] == ["api"] and a[2] == "describe":
        print(json.dumps({"id": PROJ, "folders": ["/", "/Bulk", "/Bulk/Imputation",
                                                  "/Bulk/Imputation/TOPMed", "/Bulk/Empty"]}))
        return 0
    if a[:2] == ["find", "data"]:
        assert "--json" in a and "--verbose" in a, "inventory must request verbose JSON"
        print(json.dumps(files()))
        return 0
    if a[:1] == ["extract_dataset"]:
        if "-ddd" in a:
            if os.environ.get("STUB_NO_PANDAS"):
                sys.stderr.write("ModuleNotFoundError: No module named 'pandas'\n")
                return 1
            write_ddd(a[a.index("-o") + 1])
            return 0
        if "--list-entities" in a:
            print("participant\tParticipant")
            return 0
        if "--list-fields" in a:
            for ent, name, _t, _pk, _c, title, _u, _fp in FIELDS:
                print("%s.%s\t%s" % (ent, name, title))
            return 0
    if a[:2] == ["find", "executions"]:
        print(json.dumps([{"id": "job-1", "describe": {"state": "done",
                                                       "executableName": "swiss-army-knife",
                                                       "totalPrice": 1.25}}]))
        return 0
    sys.stderr.write("dx_stub: unhandled arguments %r\n" % (a,))
    return 99


if __name__ == "__main__":
    sys.exit(main(sys.argv))
