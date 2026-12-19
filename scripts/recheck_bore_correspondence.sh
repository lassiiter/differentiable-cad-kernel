#!/usr/bin/env bash
# Run on a release extension with both native opening diagnostics built.
set -euo pipefail
out=${1:?Supply a new directory under target/}
flags=()
native=--native
groups=()
case ${2:-} in
    "") ;;
    --confirmation) native=--native-all; groups=(confirmation) ;;
    --audit) native=--native-audit; groups=(confirmation audit) ;;
    --verification) native=--native-verification; groups=(confirmation audit verification) ;;
    *) echo "Expected a directory and optional --confirmation, --audit or --verification" >&2; exit 2 ;;
esac
if [[ $native != --native ]]; then flags=("$2"); fi
mkdir -p "$(dirname "$out")"
mkdir "$out"
python scripts/validate_bore_correspondence.py "$out/dev.json"
# Complete the remaining diagnostics even when an ordered stock fails.
status=0
python scripts/validate_bore_correspondence.py --reserved "$out/reserved.json" || status=$?
if ((status)); then
    python scripts/probe_unequal_replay.py --failures "$out/failures.json"
fi
for group in "${groups[@]}"; do
    if python scripts/validate_bore_correspondence.py "--$group" "$out/$group.json"; then
        echo "$group complete"
    else
        status=$?
        python scripts/probe_unequal_replay.py --failures --group "$group" "$out/$group-failures.json"
    fi
    python scripts/summarize_bore_motion.py "$out" "$out/$group-summary.json" --group "$group"
done
if [[ $native != --native ]]; then
    python scripts/probe_rim_transitions.py "$out/transitions.json"
fi
if ((${#groups[@]} >= 2)); then
    python scripts/probe_bore_cost_boundary.py "$out/boundary.json" || status=$?
    python scripts/probe_bore_neighborhood.py "$out/sweep.json"
fi
python scripts/validate_bore_correspondence.py "$native" "$out/native.json"
python scripts/probe_rim_layouts.py "$out/layouts.json"
prior="$out/diagonal"
bash scripts/recheck_diagonal_bores.sh "$prior"
python scripts/probe_diagonal_mesh.py "$prior/ordinary.json"
python scripts/check_bore_stress.py "$prior/stress.json"
python scripts/check_bore_stress.py --reserved "$prior/stress-independent.json"
python scripts/probe_unequal_motion.py "$prior/unequal-motion.json"
python scripts/probe_unequal_replay.py "$prior/unequal-replay.json"
if ((${#groups[@]} >= 2)); then
    python scripts/check_bore_cost_boundary.py "$out/boundary.json" || status=$?
fi
python scripts/check_bore_correspondence.py "$out" "${flags[@]}"
exit "$status"
