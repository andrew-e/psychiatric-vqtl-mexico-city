#!/usr/bin/env bash
# Step 30: variant lists and INFO files from snpstats - one job, ~30 minutes.
# Independent of steps 10 and 20, so it can run at the same time.
# Usage: bash dx/30_variant_lists.sh
. "$(dirname "$0")/lib.sh"
INSTANCE="${INSTANCE:-mem1_ssd1_v2_x2}"; COST="${COST:-3}"; DEST="$OUT_ROOT/variants"
require_login
guard_dest "$DEST" "\.extract$|INFO_chr"
confirm "Step 30: variant lists (INFO >= $INFO_MIN, MAF >= $MAF_MIN, biallelic SNPs)
  one job on $INSTANCE, cost limit \$$COST (the platform peek scanned this file for \$0.07)
  reads snpstats.txt (51 GB, streamed)
  writes $DEST: chr<C>.extract and INFO_chr<C>.txt for each chromosome, report"
start_jobs vqtl-30-variants "$INSTANCE" "$COST" "$DEST" 30_variant_lists.sh
follow "$LAST_JOBS"
