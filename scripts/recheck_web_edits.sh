#!/usr/bin/env bash
# Reproduce the 3,216-edit matrix on the active release extension.
set -euo pipefail
out=${1:?Specify a directory for regenerated raw reports}
mkdir -p "$out"
python scripts/probe_three_bore_replay.py docs/results/three-bores/spacing.json "$out/after.json"
python scripts/validate_divider.py "$out/reserved.json" --mode reserved
python scripts/validate_divider.py "$out/confirmation.json" --mode confirmation
python scripts/validate_narrow_web.py "$out/sweep.json"
# The last seed has known switches. Preserve nonzero output for comparison.
python scripts/validate_narrow_web.py "$out/independent.json" --mode independent || test "$?" = 1
python scripts/validate_divider.py "$out/motion.json"
