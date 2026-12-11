# shellcheck shell=bash
# =============================================================================
# jobs/common.sh  -  sourced by every job script; runs INSIDE a DNAnexus job
# =============================================================================
#
# Conventions
#   * Inputs are read from the project mount ($MNT, /mnt/project in Swiss Army
#     Knife). Paths in config/mcps.env are project paths, so "$MNT$PATH".
#   * Outputs are written to $OUT (the job's working directory). Swiss Army
#     Knife uploads everything there to the launcher's --destination.
#   * Large scratch files go to $SCRATCH, which is not uploaded.
#   * The report (stdout and $OUT/<name>_report.md) holds counts, summaries and
#     variant-level rows only; never participant IDs or values.
# =============================================================================

set -euo pipefail

JOBS_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BUNDLE_DIR="$(cd "$JOBS_DIR/.." && pwd)"
# shellcheck source=../config/mcps.env
. "$BUNDLE_DIR/config/mcps.env"

OUT="${OUT:-$PWD}"
SCRATCH="${SCRATCH:-$HOME/scratch}"
mkdir -p "$OUT" "$SCRATCH"
THREADS="${THREADS:-$(nproc)}"
# Leave 10% of RAM for the OS; plink2 takes MiB.
MEM_MB="${MEM_MB:-$(awk '/MemTotal/ {printf "%d", $2/1024*0.9}' /proc/meminfo)}"
PY="${PY:-python3}"

PLINK2="${PLINK2:-plink2}"
PLINK1="${PLINK1:-$(command -v plink1.9 || command -v plink || echo plink)}"

REPORT=""
report_init() {
    REPORT="$OUT/$1_report.md"
    : > "$REPORT"
    report "# $1"
    report ""
    report "Started $(date -u +%Y-%m-%dT%H:%M:%SZ) on $(nproc) CPUs; config: ancestry $ANCESTRY, phenotypes $PHENOS."
    report ""
}
report() { printf '%s\n' "$*" | tee -a "$REPORT"; }

# in-project path -> mounted path
p() { printf '%s%s' "$MNT" "$1"; }

need() {
    local f
    for f in "$@"; do
        [ -e "$f" ] || { echo "ERROR: missing input $f (is the project mounted at $MNT?)" >&2; exit 2; }
    done
}

# count data lines (skipping one header line if $2 = header)
nlines() { if [ "${2:-}" = header ]; then tail -n +2 "$1" | wc -l | tr -d ' '; else wc -l < "$1" | tr -d ' '; fi; }

# run a command, keep its log in scratch, fail loudly with the tail of the log
run_logged() {
    local name="$1"; shift
    local log="$SCRATCH/$name.cmd.log"
    if ! "$@" > "$log" 2>&1; then
        echo "ERROR: step '$name' failed; last lines of its log:" >&2
        tail -n 30 "$log" >&2
        exit 3
    fi
}

# plink log line helper: first line of a plink .log matching a pattern
plink_log_line() { grep -m1 -E "$2" "$1" 2>/dev/null || echo "(not found in log)"; }
