#!/usr/bin/env bash
# Compare release wheels on the two fresh-index screens and the published meshes.
# Example: bash scripts/recheck_bore_switches.sh target/screens previous:/abs/a trial:/abs/b
set -euo pipefail
out=${1:?Supply a new output directory}
shift
if (( $# < 2 )); then
    echo "Supply at least two name:package-directory pairs, baseline first" >&2
    exit 2
fi
mkdir -p "$(dirname "$out")"
mkdir "$out"
status=0
baseline=
for pair in "$@"; do
    name=${pair%%:*}
    pkg=${pair#*:}
    if [[ ! $name =~ ^[a-zA-Z0-9_-]+$ || ! -d $pkg/solidgrad || -e $out/$name.json ]]; then
        echo "Invalid or repeated package: $pair" >&2
        exit 2
    fi
    export PYTHONPATH="$pkg"
    python scripts/probe_bore_switches.py "$out/$name.json"
    python scripts/probe_bore_switches.py "$out/oblique-$name.json" --oblique --count 8
    if [[ -z $baseline ]]; then
        baseline=$name
        python scripts/compare_bore_triangle_quality.py "$out/meshes"
        continue
    fi
    python scripts/compare_bore_triangle_quality.py "$out/meshes" --compare "$out/$name-quality.json"
    python scripts/check_bore_switches.py "$out/$baseline.json" "$out/$name.json" || status=$?
    python scripts/check_bore_switches.py --oblique "$out/oblique-$baseline.json" "$out/oblique-$name.json" || status=$?
    for seed in 627841 516293 934817 74109; do
        python scripts/probe_bore_switches.py "$out/$name-$seed.json" --first "$seed" --count 1
    done
done
exit "$status"
