#!/usr/bin/env bash
# Run on a release extension with the matching inspect_square_pair binary.
set -euo pipefail
out=${1:?Supply a new directory under target/}
mkdir -p "$(dirname "$out")"
mkdir "$out"
for group in dev reserved spacing crossing; do
    flags=()
    if [[ $group != dev ]]; then flags=("--$group"); fi
    python scripts/validate_diagonal_bores.py "$out/$group.json" "${flags[@]}"
done
python scripts/probe_paired_native.py --bores "$out/native.json"
python scripts/probe_bore_angles.py "$out/angles.json"
python scripts/check_diagonal_bores.py "$out"
