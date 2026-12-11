#!/usr/bin/env bash
# Move a pipeline output folder aside (non-destructive) so a step can be re-run.
# DNAnexus allows duplicate file names, so re-running into a folder that already has
# outputs would leave two copies; moving the old folder to /analysis/archive avoids that.
# Usage: bash dx/archive.sh /analysis/samples
. "$(dirname "$0")/lib.sh"
SRC="${1:?usage: dx/archive.sh <project folder, e.g. /analysis/samples>}"
case "$SRC" in "$OUT_ROOT"/*) ;; *) die "only folders under $OUT_ROOT can be archived" ;; esac
require_login
DEST="$OUT_ROOT/archive/$(date +%Y%m%d_%H%M%S)"
confirm "Move $PROJ:$SRC to $PROJ:$DEST/ (nothing is deleted; move it back with dx mv if needed)"
"$DX" mkdir -p "$PROJ:$DEST"
"$DX" mv "$PROJ:$SRC" "$PROJ:$DEST/"
echo "Moved. $SRC is now free for a re-run."
