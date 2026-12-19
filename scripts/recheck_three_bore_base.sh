#!/usr/bin/env bash
# Run the current three-bore study on the installed release and matching examples.
# Keep the staggered roof reports even when capture is unsupported.
set -euo pipefail
out=${1:?Specify a new output directory}
old=docs/results/narrow-web
extra=docs/results/three-bore-base/extra-before.json
if [[ -f "$out/extra-before.json" ]]; then extra="$out/extra-before.json"; fi
mkdir -p "$out/orders"
bash scripts/recheck_web_edits.sh "$out"
for mode in base extra; do
    python scripts/validate_narrow_web.py "$out/$mode.json" --mode "$mode"
done
python scripts/probe_three_bore_spacing.py "$out/spacing.json"
python scripts/validate_narrow_web.py "$out/static.json" --mode static
python scripts/validate_divider_guard.py "$old/independent.json" "$out/guard.json" --crossings-only --expect-stable
python scripts/validate_divider_guard.py docs/results/moving-divider/confirmation.json "$out/old-guard.json" --expect-stable
python scripts/validate_divider_guard.py "$extra" "$out/extra-guard.json" --crossings-only --expect-stable
python scripts/inspect_base_strips.py "$out/strips.json"
for mode in dev reserved controls flat; do
    python scripts/validate_three_bores.py "$out/orders/$mode.json" --mode "$mode"
done
python scripts/inspect_three_bores.py "$out/orders/native-dev.json"
python scripts/inspect_three_bores.py "$out/orders/native-reserved.json" --reserved
python scripts/check_three_bores.py "$out/orders"
if [[ ${2:-} == --controls-only ]]; then exit 0; fi
python scripts/validate_base_anchors.py "$out/anchors.json" || test $? = 1
python scripts/probe_staggered_roofs.py "$out/stagger.json" || test $? = 1
python scripts/probe_staggered_roofs.py "$out/stagger-after.json" --captures || test $? = 1
python scripts/validate_staggered_motion.py "$out/stagger-motion.json" || test $? = 1
