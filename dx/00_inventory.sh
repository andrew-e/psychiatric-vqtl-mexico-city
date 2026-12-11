#!/usr/bin/env bash
# =============================================================================
# 00_inventory.sh  -  read-only inventory of the MCPS DNAnexus project
# =============================================================================
#
# Builds a picture of what is in the DNAnexus project before any analysis is
# planned or paid for. Everything here is a platform API metadata call:
#
#   * NO jobs are launched (no compute charges)
#   * NO participant-level data are downloaded. The only file read is each
#     dataset's descriptor (field names, titles and codings; no values)
#   * nothing in the project is created, changed or deleted
#   * your auth token is never printed or written to disk
#
# Steps
#   1. check dx is installed and logged in
#   2. resolve the project ID from its name
#   3. describe the project (region, billing account, download restrictions)
#   4. list every folder and data object (name, folder, size, type, archival)
#   5. dump the data dictionary of each Dataset record (fields, codings)
#   6. list executions already run in the project
#   7. write SUMMARY.md
#
# Usage (run on your own machine, where dx is installed):
#   bash dx/00_inventory.sh                          # default project name
#   bash dx/00_inventory.sh 2025-087_GibranHemani    # explicit name
#   bash dx/00_inventory.sh project-XXXXXXXXXXXX     # or a project ID
#   bash dx/00_inventory.sh <project> <outdir>       # custom output folder
#
# Output: inventory/<timestamp>/ in this repo (ignored by git), containing raw
# JSON/CSV and SUMMARY.md.
# =============================================================================

set -euo pipefail

PROJECT="${1:-2025-087_GibranHemani}"
STAMP="$(date +%Y%m%d_%H%M%S)"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
OUTDIR="${2:-$REPO_DIR/inventory/$STAMP}"
HELPER="$SCRIPT_DIR/summarise_inventory.py"
DX="${DX:-dx}"          # overridable so the tests can use a stub

mkdir -p "$OUTDIR"
LOG="$OUTDIR/inventory.log"
: > "$LOG"

log() { printf '[%s] %s\n' "$(date +%H:%M:%S)" "$*" | tee -a "$LOG" >&2; }
die() { log "ERROR: $*"; exit "${2:-1}"; }

# ---------------------------------------------------------------- 1. auth ----
command -v "$DX" >/dev/null 2>&1 || die "dx not found on PATH. Install with: python3 -m pip install dxpy"
command -v python3 >/dev/null 2>&1 || die "python3 not found on PATH"

log "dx version: $("$DX" --version 2>&1 | head -n 1)"
if ! "$DX" whoami > "$OUTDIR/whoami.txt" 2>>"$LOG"; then
    die "dx is not logged in, or the token has expired. Run 'dx login' (or 'dx login --token <token>') and re-run." 2
fi
log "Logged in as: $(cat "$OUTDIR/whoami.txt")"

# ------------------------------------------------------ 2. resolve project ----
case "$PROJECT" in
    project-*) PROJ_ID="$PROJECT" ;;
    *)
        log "Resolving project name '$PROJECT'"
        "$DX" find projects --name "$PROJECT" --json > "$OUTDIR/project_search.json" 2>>"$LOG" \
            || die "dx find projects failed (see $LOG)"
        if ! PROJ_ID="$(python3 "$HELPER" resolve-project "$OUTDIR/project_search.json" "$PROJECT")"; then
            log "Projects you can see:"
            "$DX" find projects --level VIEW 2>>"$LOG" | tee -a "$LOG" >&2 || true
            die "could not resolve a single project called '$PROJECT'. Re-run with the project ID."
        fi
        ;;
esac
log "Project ID: $PROJ_ID"

# ----------------------------------------------------- 3. describe project ----
"$DX" describe "$PROJ_ID" --json > "$OUTDIR/project.json" 2>>"$LOG" \
    || die "dx describe $PROJ_ID failed (see $LOG)"

# Full folder list (includes empty folders, which find data does not show)
"$DX" api "$PROJ_ID" describe '{"fields": {"folders": true}}' > "$OUTDIR/folders.json" 2>>"$LOG" \
    || log "WARN: could not list folders; continuing"

# ------------------------------------------------------ 4. list all objects ----
log "Listing all data objects (metadata only)"
"$DX" find data --path "$PROJ_ID:/" --visibility either --verbose --json \
    > "$OUTDIR/files.json" 2>>"$LOG" \
    || die "dx find data failed (see $LOG)"
log "Objects found: $(python3 "$HELPER" count-objects "$OUTDIR/files.json")"

# ------------------------------------------------- 5. dataset dictionaries ----
python3 "$HELPER" list-datasets "$OUTDIR/files.json" > "$OUTDIR/datasets.tsv"
if [ -s "$OUTDIR/datasets.tsv" ]; then
    while IFS="$(printf '\t')" read -r rec_id rec_name; do
        [ -n "$rec_id" ] || continue
        ddir="$OUTDIR/datasets/$rec_id"
        mkdir -p "$ddir"
        log "Dataset $rec_name ($rec_id): dumping dictionary"
        if "$DX" extract_dataset "$PROJ_ID:$rec_id" -ddd -o "$ddir" </dev/null >>"$LOG" 2>&1; then
            log "  dictionary written"
        else
            # -ddd needs pandas; fall back to plain field listings
            log "  -ddd failed (often missing pandas); falling back to --list-fields"
            "$DX" extract_dataset "$PROJ_ID:$rec_id" --list-entities </dev/null \
                > "$ddir/entities.tsv" 2>>"$LOG" || { log "  WARN: --list-entities failed"; continue; }
            : > "$ddir/fields.tsv"
            while IFS="$(printf '\t')" read -r ent _title; do
                [ -n "$ent" ] || continue
                "$DX" extract_dataset "$PROJ_ID:$rec_id" --list-fields --entities "$ent" </dev/null \
                    >> "$ddir/fields.tsv" 2>>"$LOG" || log "  WARN: --list-fields failed for $ent"
            done < "$ddir/entities.tsv"
        fi
    done < "$OUTDIR/datasets.tsv"
else
    log "No Dataset records found"
fi

# ------------------------------------------------------ 6. past executions ----
"$DX" find executions --project "$PROJ_ID" -n 500 --json > "$OUTDIR/executions.json" 2>>"$LOG" \
    || { log "WARN: could not list executions"; echo "[]" > "$OUTDIR/executions.json"; }

# -------------------------------------------------------------- 7. summary ----
python3 "$HELPER" summarise "$OUTDIR" > "$OUTDIR/SUMMARY.md"
log "Done. Summary: $OUTDIR/SUMMARY.md"
