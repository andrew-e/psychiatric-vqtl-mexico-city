#!/usr/bin/env bash
# Show the state and cost of every pipeline job launched from this repo (runs/jobs.tsv).
# Usage: bash dx/status.sh
. "$(dirname "$0")/lib.sh"
require_login
[ -s "$RUNS_DIR/jobs.tsv" ] || { echo "No jobs launched from this repo yet."; exit 0; }
printf '%-20s %-26s %-28s %-11s %s\n' "launched" "name" "job" "state" "cost"
while IFS="$(printf '\t')" read -r when name job; do
    "$DX" describe "$job" --json 2>/dev/null | python3 -c '
import json, sys
d = json.load(sys.stdin)
print("%-20s %-26s %-28s %-11s %s" % (sys.argv[1], sys.argv[2], d["id"], d.get("state"), d.get("totalPrice", "n/a")))
' "$when" "$name" || printf '%-20s %-26s %-28s %s\n' "$when" "$name" "$job" "(describe failed)"
done < "$RUNS_DIR/jobs.tsv"
