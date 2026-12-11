# shellcheck shell=bash
# =============================================================================
# dx/lib.sh  -  shared helpers for the pipeline launchers (run on your machine)
# =============================================================================
#
# Each launcher:
#   1. shows exactly what it will launch and the cost cap, and asks y/N
#   2. uploads a tarball of jobs/, R/ and config/ (the code the job runs)
#   3. starts Swiss Army Knife job(s) with --cost-limit on a fixed instance type
#   4. records job IDs in runs/, and can follow the log into runs/<job>.log
#
# Nothing participant-level is ever downloaded: jobs print only aggregate
# reports, which are read from the job log.
# =============================================================================

set -euo pipefail

LIB_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
REPO_DIR="$(cd "$LIB_DIR/.." && pwd)"
DX="${DX:-dx}"
RUNS_DIR="${RUNS_DIR:-$REPO_DIR/runs}"
mkdir -p "$RUNS_DIR"

# shellcheck source=../config/mcps.env
. "$REPO_DIR/config/mcps.env"
PROJ="${PROJ:-$PROJECT_ID}"

die() { echo "ERROR: $*" >&2; exit 1; }

require_login() {
    "$DX" whoami >/dev/null 2>&1 || die "dx is not logged in. Run: dx login"
}

# confirm "<summary text>"  - prints the plan, asks y/N (ASSUME_YES=1 skips)
confirm() {
    printf '%s\n' "$1"
    if [ "${ASSUME_YES:-}" = "1" ]; then return 0; fi
    printf "Launch? [y/N] "
    read -r answer || answer=""
    case "$answer" in y|Y|yes|YES) return 0 ;; *) echo "Not launched."; exit 0 ;; esac
}

# upload_bundle  - tar the job code and upload it; prints the file ID
upload_bundle() {
    local stamp sha tarball
    stamp="$(date +%Y%m%d_%H%M%S)"
    sha="$(git -C "$REPO_DIR" rev-parse --short HEAD 2>/dev/null || echo nogit)"
    tarball="$RUNS_DIR/bundle_${stamp}_${sha}.tgz"
    tar -czf "$tarball" -C "$REPO_DIR" jobs R config
    "$DX" mkdir -p "$PROJ:$OUT_ROOT/code" >/dev/null
    "$DX" upload "$tarball" --path "$PROJ:$OUT_ROOT/code/" --brief
}

# job_cmd <bundle-id> <job script> [args...]  - the command run inside the job
# (each non-empty argument is single-quoted, so "edu height" stays one argument)
job_cmd() {
    local bundle="$1"; shift
    local script="$1"; shift
    local quoted="" arg
    for arg in "$@"; do [ -n "$arg" ] && quoted="$quoted '$arg'"; done
    printf 'mkdir -p /tmp/pipeline && dx cat %s:%s | tar -xz -C /tmp/pipeline && bash /tmp/pipeline/jobs/%s%s' \
        "$PROJ" "$bundle" "$script" "$quoted"
}

# launch <name> <instance> <cost-limit> <dest-folder> <cmd>  - prints the job ID
launch() {
    local name="$1" instance="$2" cost="$3" dest="$4" cmd="$5" job
    "$DX" mkdir -p "$PROJ:$dest" >/dev/null
    job="$("$DX" run app-swiss-army-knife \
            -icmd="$cmd" \
            --instance-type "$instance" \
            --cost-limit "$cost" \
            --priority normal \
            --destination "$PROJ:$dest" \
            --name "$name" \
            --brief -y)"
    printf '%s\t%s\t%s\n' "$(date +%Y-%m-%dT%H:%M:%S)" "$name" "$job" >> "$RUNS_DIR/jobs.tsv"
    echo "$job"
}

# follow <job-id>  - stream the job's stdout (its aggregate report) to runs/<job>.log
follow() {
    local job="$1" log="$RUNS_DIR/$1.log"
    echo "Following $job; Ctrl-C is safe (the job keeps running). Re-fetch later with:"
    echo "  bash dx/collect.sh $job"
    "$DX" watch "$job" --get-stdout --no-timestamps -q > "$log" || true
    "$DX" describe "$job" --json | python3 -c 'import json,sys; d=json.load(sys.stdin); print("Job", d["id"], d.get("state"), "cost:", d.get("totalPrice", "n/a"))'
    echo "Log: $log"
}

# require_outputs "<step that makes them>" <project path>...  - stop early if a prerequisite is missing
require_outputs() {
    local step="$1"; shift
    local f
    for f in "$@"; do
        "$DX" describe "$PROJ:$f" --name >/dev/null 2>&1 \
            || die "missing $f in the project; run $step first (and wait for it to finish)."
    done
}

# require_folder "<step>" <project folder>  - stop early if the folder is missing or empty
require_folder() {
    "$DX" ls "$PROJ:$2" 2>/dev/null | grep -q . || die "no outputs in $2 yet; run $1 first."
}

# guard_dest <folder> <grep-pattern>  - refuse to write over earlier outputs (dx keeps duplicates)
guard_dest() {
    local folder="$1" pattern="$2" hits
    hits="$("$DX" ls "$PROJ:$folder" 2>/dev/null | grep -E "$pattern" || true)"
    if [ -n "$hits" ]; then
        echo "$folder already holds outputs matching '$pattern':" >&2
        printf '%s\n' "$hits" | head -n 5 >&2
        die "move them aside first with: bash dx/archive.sh $folder"
    fi
}

# start_jobs <name-prefix> <instance> <cost-per-job> <dest> <job script> <arg>...
#   launches one job per arg (one job with no extra arg if none given); prints job IDs
start_jobs() {
    local prefix="$1" instance="$2" cost="$3" dest="$4" script="$5"; shift 5
    local bundle job arg
    bundle="$(upload_bundle)"
    echo "Code bundle: $bundle"
    if [ "$#" -eq 0 ]; then
        job="$(launch "$prefix" "$instance" "$cost" "$dest" "$(job_cmd "$bundle" "$script")")"
        echo "Launched $job"
        LAST_JOBS="$job"
        return
    fi
    LAST_JOBS=""
    for arg in "$@"; do
        job="$(launch "$prefix-$arg" "$instance" "$cost" "$dest" "$(job_cmd "$bundle" "$script" "$arg" "${EXTRA_ARG:-}")")"
        echo "Launched $job ($arg)"
        LAST_JOBS="$LAST_JOBS $job"
    done
}

expand_chroms() { if [ "$1" = "all" ]; then echo "$CHROMS_ALL"; else echo "$1"; fi; }
