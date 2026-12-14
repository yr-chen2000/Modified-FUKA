#!/bin/bash
set -euo pipefail
case "$1" in cold-N11|cold-N11-same-excision) case_dir=$1 ;; *) exit 2 ;; esac
cd /sakura/ptmp/yche/test_tilted/validation/rotation-20261127
for f in "$case_dir"/{isolated.sources,isolated.log,fixed-profile.log,tilted.log,check.log,sample.log,fields.csv,rays.log,infinity.log,data.id/fields.dat,rotated-init.id/fields.dat}; do test -s "$f"; done
find "$case_dir" -type f -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > "$case_dir.sha256"
tar czf - "$case_dir" "$case_dir.sha256"
