#!/usr/bin/env bash
# Save a job's report (its stdout: aggregate counts only) to runs/<job>.log.
# Usage: bash dx/collect.sh job-XXXX
. "$(dirname "$0")/lib.sh"
JOB="${1:?usage: dx/collect.sh <job-id>}"
require_login
follow "$JOB"
