#!/usr/bin/env bash
# Rebuild the matched release examples and extension before invoking this script.
set -euo pipefail
out=${1:?Specify a fresh output directory}
source_report="$out/initial/reserved-motion.json"
if [[ ! -f "$source_report" ]]; then source_report=docs/results/staggered-roofs/initial/reserved-motion.json; fi
mkdir -p "$out"
python scripts/probe_staggered_roofs.py "$out/static.json"
python scripts/validate_staggered_motion.py "$out/motion.json"
for set_name in reserved confirmation; do
    python scripts/probe_staggered_roofs.py "$out/$set_name.json" "--$set_name"
    python scripts/validate_staggered_motion.py "$out/$set_name-motion.json" "--$set_name"
done
python scripts/validate_base_anchors.py "$out/anchors.json"
python scripts/validate_divider_guard.py "$source_report" "$out/guard.json" --crossings-only --expect-stable
bash scripts/recheck_three_bore_base.sh "$out/web" --controls-only
python scripts/verify_kernel_rechecks.py docs/results/staggered-roofs/controls.json --compare "$out/web"
