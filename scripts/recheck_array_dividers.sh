#!/usr/bin/env bash
# Run each named comparison once on the matching release build.
set -euo pipefail
out=${1:?Provide an empty scratch directory}
group=${2:?Select stagger, web, orders, guards, or arrays}
web="$out/web"
mkdir -p "$web/orders"
case "$group" in
    stagger)
        directory="$out/stagger"
        mkdir -p "$directory"
        for mode in "" reserved confirmation; do
            python scripts/probe_staggered_roofs.py "$directory/${mode:-static}.json" ${mode:+"--$mode"}
            python scripts/validate_staggered_motion.py "$directory/${mode:+$mode-}motion.json" ${mode:+"--$mode"}
        done
        python scripts/validate_base_anchors.py "$directory/anchors.json"
        python scripts/validate_divider_guard.py docs/results/staggered-roofs/initial/reserved-motion.json "$directory/guard.json" --crossings-only --expect-stable
        ;;
    web)
        bash scripts/recheck_web_edits.sh "$web"
        for mode in base extra; do
            python scripts/validate_narrow_web.py "$web/$mode.json" --mode "$mode"
        done
        ;;
    orders)
        for mode in dev reserved controls flat; do
            python scripts/validate_three_bores.py "$web/orders/$mode.json" --mode "$mode"
        done
        python scripts/inspect_three_bores.py "$web/orders/native-dev.json"
        python scripts/inspect_three_bores.py "$web/orders/native-reserved.json" --reserved
        python scripts/check_three_bores.py "$web/orders"
        ;;
    guards)
        python scripts/probe_three_bore_spacing.py "$web/spacing.json"
        python scripts/validate_narrow_web.py "$web/static.json" --mode static
        python scripts/validate_divider_guard.py docs/results/three-bore-base/extra-before.json "$web/extra-guard.json" --crossings-only --expect-stable
        python scripts/validate_divider_guard.py docs/results/narrow-web/independent.json "$web/guard.json" --crossings-only --expect-stable
        python scripts/validate_divider_guard.py docs/results/moving-divider/confirmation.json "$web/old-guard.json" --expect-stable
        python scripts/inspect_base_strips.py "$web/strips.json"
        ;;
    arrays)
        mkdir -p "$out/arrays"
        for mode in static native; do
            python scripts/validate_bore_arrays.py "$out/arrays/$mode.json" --mode "$mode"
            python scripts/validate_bore_arrays.py "$out/arrays/$mode-reserved.json" --mode "$mode" --reserved
        done
        python scripts/validate_bore_arrays.py "$out/arrays/controls.json" --mode controls
        ;;
    *) echo "Unknown comparison $group" >&2; exit 2 ;;
esac
