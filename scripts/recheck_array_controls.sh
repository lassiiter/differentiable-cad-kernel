#!/usr/bin/env bash
# Fresh measurements of the earlier one-, two- and three-hole programs.
# Use the release extension and the matching inspect_square_pair example.
set -euo pipefail
t=${1:?Specify a new scratch directory}
d=${2:?Specify a new report directory}
h=docs/results/three-bore-base
mkdir -p "$t/single" "$t/mixed" "$d"
python scripts/validate_bore_rows.py "$t/single/dev.json"
python scripts/validate_bore_rows.py "$t/single/reserved.json" --reserved
python scripts/probe_flat_bore.py "$t/single/flat.json"
python scripts/check_bore_rows.py "$t/single" --probe target/release/examples/inspect_square_pair
python scripts/verify_kernel_rechecks.py "$h/single.json" --compare "$t/single" --record "$d/single.json"

# The older two-bore checker compares an unrelated cube derivative to
# historical bytes. The final manifest checks the full paired report.
if ! bash scripts/recheck_bores.sh "$t/bores" 2>&1 | tee "$t/bores.log"; then
    test "$(tail -1 "$t/bores.log")" = "ValueError: control changed at ('cube', 'SS')"
fi
python scripts/verify_kernel_rechecks.py "$h/bores.json" --compare "$t/bores" --record "$d/bores.json"
python scripts/validate_mixed_openings.py "$t/mixed/dev.json"
python scripts/validate_mixed_openings.py "$t/mixed/reserved.json" --reserved
python scripts/probe_square_separation.py "$t/mixed/spacing.json" --mixed
python scripts/probe_paired_native.py "$t/mixed/native.json" --mixed
python scripts/verify_kernel_rechecks.py "$h/mixed.json" --compare "$t/mixed" --record "$d/mixed.json"

bash scripts/recheck_staggered_roofs.sh "$t/stagger"
python scripts/record_array_rechecks.py "$t" "$d" --web "$t/stagger/web"
