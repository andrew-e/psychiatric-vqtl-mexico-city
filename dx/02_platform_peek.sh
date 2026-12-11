#!/usr/bin/env bash
# =============================================================================
# 02_platform_peek.sh  -  one small DNAnexus job to inspect files that cannot
#                         be downloaded (prohibitExternalDownload policy)
# =============================================================================
#
# Launches ONE Swiss Army Knife job that runs dx/platform/peek_in_job.py on the
# platform. The job streams the files listed in dx/platform/peek_manifest.tsv
# and reports metadata and aggregate counts only (README text, column names,
# row counts, ID templates, numeric summaries, ID-overlap counts, variant
# counts under the candidate SOP filters). No participant-level rows are
# printed or saved.
#
# Cost: one small instance (default mem1_ssd1_v2_x2) for roughly 30-60
# minutes, most of it scanning the 51 GB snpstats file. A hard --cost-limit
# (default $3) stops the job if it ever exceeds that. Asks before launching.
#
# Usage:
#   bash dx/02_platform_peek.sh                     # project from latest inventory
#   INSTANCE=mem1_ssd1_v2_x4 COST_LIMIT=5 bash dx/02_platform_peek.sh
#
# Output: the job's report is saved from its log to
#   inventory/<latest>/platform_peek.md
# and also written to /analysis/peek/platform_peek.md in the project.
# =============================================================================

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
DX="${DX:-dx}"
INSTANCE="${INSTANCE:-mem1_ssd1_v2_x2}"
COST_LIMIT="${COST_LIMIT:-3}"
DEST_FOLDER="/analysis/peek"
SCRIPT_FOLDER="/analysis/scripts"

INV_DIR="${INV_DIR:-$(ls -d "$REPO_DIR"/inventory/*/ 2>/dev/null | sort | tail -n 1)}"
[ -n "$INV_DIR" ] || { echo "No inventory found; run dx/00_inventory.sh first." >&2; exit 1; }
INV_DIR="${INV_DIR%/}"
PROJ="${1:-$(python3 -c 'import json,sys; print(json.load(open(sys.argv[1]))["id"])' "$INV_DIR/project.json")}"

"$DX" whoami >/dev/null 2>&1 || { echo "dx is not logged in. Run: dx login" >&2; exit 2; }

cat <<EOF
About to launch ONE DNAnexus job:
  project       $PROJ
  app           swiss-army-knife
  instance      $INSTANCE
  cost limit    \$$COST_LIMIT (job is stopped if it reaches this)
  reads         $(grep -c '^[a-z]' "$SCRIPT_DIR/platform/peek_manifest.tsv") files listed in dx/platform/peek_manifest.tsv (streamed inside the platform)
  writes        $DEST_FOLDER/platform_peek.md in the project; report saved locally to
                $INV_DIR/platform_peek.md
EOF
if [ "${ASSUME_YES:-}" != "1" ]; then
    printf "Launch this job? [y/N] "
    read -r answer
    case "$answer" in y|Y|yes|YES) ;; *) echo "Not launched."; exit 0 ;; esac
fi

"$DX" mkdir -p "$PROJ:$DEST_FOLDER" "$PROJ:$SCRIPT_FOLDER"
SCRIPT_ID="$("$DX" upload "$SCRIPT_DIR/platform/peek_in_job.py" --path "$PROJ:$SCRIPT_FOLDER/" --brief)"
MANIFEST_ID="$("$DX" upload "$SCRIPT_DIR/platform/peek_manifest.tsv" --path "$PROJ:$SCRIPT_FOLDER/" --brief)"

CMD="dx cat $PROJ:$SCRIPT_ID > /tmp/peek_in_job.py && dx cat $PROJ:$MANIFEST_ID > /tmp/peek_manifest.tsv && python3 /tmp/peek_in_job.py $PROJ /tmp/peek_manifest.tsv"

# The project comes from --destination; dx refuses --project alongside it.
JOB="$("$DX" run app-swiss-army-knife \
        -icmd="$CMD" \
        --instance-type "$INSTANCE" \
        --cost-limit "$COST_LIMIT" \
        --priority normal \
        --destination "$PROJ:$DEST_FOLDER" \
        --name "vqtl-platform-peek" \
        --brief -y)"
echo "$JOB" > "$INV_DIR/platform_peek.job"
echo "Launched $JOB (id saved to $INV_DIR/platform_peek.job)."
echo "Following its log; this can take 30-60 minutes. Ctrl-C is safe: the job keeps running,"
echo "and you can collect the report later with:"
echo "  dx watch $JOB --get-stdout --no-timestamps -q > \"$INV_DIR/platform_peek.md\""

"$DX" watch "$JOB" --get-stdout --no-timestamps -q > "$INV_DIR/platform_peek.md"
echo "Job finished: $("$DX" describe "$JOB" --json | python3 -c 'import json,sys; d=json.load(sys.stdin); print(d.get("state"), "cost:", d.get("totalPrice", "n/a"))')"
echo "Report: $INV_DIR/platform_peek.md"
