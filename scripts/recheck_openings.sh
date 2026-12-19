#!/usr/bin/env bash
# Recreate all 49 historical reports with current single-bore subdivision.
# Use a new output directory with the candidate release extension loaded.
set -euo pipefail
out=${1:?Supply a fresh output directory under target/}
bash scripts/recheck_kernel.sh "$out"
mkdir "$out"/{block,steep,replay}

b="$out/block"
python scripts/validate_bicubic_block.py "$b/grid-dev.json"
python scripts/validate_bicubic_block.py "$b/grid-regression.json" --reserved
python scripts/validate_bicubic_block.py "$b/confirmation.json" --confirmation
python scripts/probe_bicubic_boundary.py "$b/boundary-after.json"

s="$out/steep"
python scripts/validate_steep_cuts.py "$s/regression.json"
python scripts/validate_steep_cuts.py "$s/reserved.json" --reserved
python scripts/validate_roof_cuts.py "$s/dev.json"
python scripts/validate_roof_cuts.py "$s/offsets.json" --reserved
python scripts/validate_roof_cuts.py "$s/confirmation.json" --confirmation
python scripts/probe_bicubic_cuts.py "$out/controls.json"
python scripts/probe_bicubic_cuts.py "$out/clearance.json" --clearance

r="$out/replay"
python scripts/validate_opening_replay.py "$r/dev.json"
python scripts/validate_opening_replay.py "$r/reserved.json" --reserved
python scripts/probe_clearance_transitions.py "$r/transitions.json"
python scripts/probe_opening_widths.py "$r/widths.json"
python scripts/validate_roof_clearance.py "$r/lateral-dev.json"
python scripts/validate_roof_clearance.py "$r/lateral-reserved.json" --reserved
python scripts/validate_roof_clearance.py "$r/lateral-confirmation.json" --confirmation

python scripts/check_bore_row_history.py "$out"
python scripts/verify_kernel_rechecks.py docs/results/bore-rows/regressions.json --compare "$out"
