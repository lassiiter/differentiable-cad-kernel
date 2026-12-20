#!/usr/bin/env bash
# Recreate the 31 earlier reports compared in the bicubic block study.
# Run from the repository root with the release extension installed.
set -euo pipefail
out=${1:?Supply a fresh output directory under target/}
mkdir -p "$(dirname "$out")"
mkdir "$out"
out=$(cd "$out" && pwd)
mkdir "$out"/{bore,lofts,loft-motion,spline,step}

python scripts/validate_torus_planes.py "$out/planes.json"
python scripts/check_axial_edits.py "$out/edits.json"
python scripts/stress_axial_limits.py "$out/stress.json"
for group in dev held
do
    flags=()
    if [[ $group == held ]]; then flags=(--held-out); fi
    python scripts/validate_axial_torus.py "$out/$group-intersection.json" "${flags[@]}"
    python scripts/validate_axial_gradients.py "$out/$group-grad.json" "${flags[@]}"
    python scripts/validate_torus_difference.py "$out/$group-difference.json" "${flags[@]}"
done
python scripts/validate_revolved_solids.py "$out/revolved.json"
for mode in intersection difference
do
    d=$out
    flags=()
    if [[ $mode == difference ]]; then
        d=$out/bore
        flags=(--subtract)
    fi
    python scripts/validate_coaxial_torus.py "$d/dev.json" "${flags[@]}"
    python scripts/validate_coaxial_torus.py "$d/held.json" "${flags[@]}" --held-out
    python scripts/stress_coaxial_limits.py "$d/limits.json" "${flags[@]}"
    python scripts/recover_coaxial_radius.py "$d/recovery.json" "${flags[@]}"
    python scripts/recover_coaxial_radius.py "$d/recovery-held.json" "${flags[@]}" --reserved
done

d=$out/spline
python scripts/validate_spline_scales.py "$d/dev.json"
python scripts/validate_spline_scales.py "$d/reserved.json" --reserved
python scripts/validate_spline_exchange.py "$d/exchange.json"
python scripts/validate_spline_exchange.py "$d/exchange-reserved.json" --reserved
SOLIDGRAD_RATIONAL_DIR="$out/step" cargo test --release --locked -p solidgrad-diff \
    --test rational parameter_units_preserve_bicubic_roof_motion
python scripts/validate_spline_step.py "$out/step" "$d/step-after.json"

d=$out/lofts
python scripts/validate_loft_sections.py "$d/controls.json"
python scripts/validate_loft_intervals.py "$d/intervals.json"
python scripts/validate_loft_intervals.py "$d/reserved.json" --reserved
d=$out/loft-motion
python scripts/probe_loft_motion.py "$d/probes.json"
python scripts/validate_loft_motion.py "$d/dev.json"
python scripts/validate_loft_motion.py "$d/reserved.json" --reserved
python scripts/verify_kernel_rechecks.py docs/results/bicubic-block/regressions.json --compare "$out"
