#!/usr/bin/env bash
# Step 35: upload the LDAK DRM binary (from Elham) to the project, once.
# Usage: bash dx/35_upload_ldak.sh /path/to/ldak6.2.drm
. "$(dirname "$0")/lib.sh"
SRC="${1:?usage: dx/35_upload_ldak.sh /path/to/ldak6.2.drm}"
[ -f "$SRC" ] || die "$SRC not found (if it is in OneDrive, make it available offline first)"
require_login
folder="$(dirname "$LDAK_PATH")"
guard_dest "$folder" "^$(basename "$LDAK_PATH")$"
confirm "Upload $SRC ($(wc -c < "$SRC" | tr -d ' ') bytes) to $PROJ:$LDAK_PATH (no job, no compute cost)"
"$DX" mkdir -p "$PROJ:$folder"
"$DX" upload "$SRC" --path "$PROJ:$LDAK_PATH" --brief
