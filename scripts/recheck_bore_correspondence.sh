#!/usr/bin/env bash
# Run on a release extension with both native opening diagnostics built.
set -euo pipefail
out=${1:?Supply a new directory under target/}
mkdir -p "$(dirname "$out")"
mkdir "$out"
python scripts/validate_bore_correspondence.py "$out/dev.json"
# Complete the remaining diagnostics even when an ordered stock fails.
status=0
python scripts/validate_bore_correspondence.py --reserved "$out/reserved.json" || status=$?
if ((status)); then
    python scripts/probe_unequal_replay.py --failures "$out/failures.json"
fi
python scripts/validate_bore_correspondence.py --native "$out/native.json"
python scripts/probe_rim_layouts.py "$out/layouts.json"
prior="$out/diagonal"
bash scripts/recheck_diagonal_bores.sh "$prior"
python scripts/probe_diagonal_mesh.py "$prior/ordinary.json"
python scripts/check_bore_stress.py "$prior/stress.json"
python scripts/check_bore_stress.py --reserved "$prior/stress-independent.json"
python scripts/probe_unequal_motion.py "$prior/unequal-motion.json"
python scripts/probe_unequal_replay.py "$prior/unequal-replay.json"
python scripts/check_bore_correspondence.py "$out"
exit "$status"
