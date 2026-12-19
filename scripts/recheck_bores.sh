#!/usr/bin/env bash
# Recreate the two-bore evaluation on a loaded release extension.
# Build the matching native diagnostic before running this script.
set -euo pipefail
out=${1:?Supply a new directory under target/}
mkdir -p "$(dirname "$out")"
mkdir "$out"
python scripts/probe_paired_openings.py "$out/paired.json"
python scripts/validate_mixed_openings.py --bores "$out/dev.json"
python scripts/validate_mixed_openings.py --bores --reserved "$out/reserved.json"
python scripts/probe_flat_bore.py --bores "$out/flat.json"
python scripts/probe_square_separation.py --bores "$out/spacing.json"
python scripts/probe_paired_native.py --bores "$out/native.json"
python scripts/probe_bore_angles.py "$out/angles.json"
python scripts/check_bore_study.py "$out"
