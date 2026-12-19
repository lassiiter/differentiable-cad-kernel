#!/usr/bin/env bash
# Run with a release extension and the matching native diagnostic.
# Each validator writes one incremental report under the new directory.
set -euo pipefail
out=${1:?Supply a new directory under target/}
mkdir -p "$(dirname "$out")"
mkdir "$out" "$out/squares"

python scripts/probe_paired_openings.py "$out/paired.json"
python scripts/validate_mixed_openings.py "$out/dev.json"
python scripts/validate_mixed_openings.py "$out/reserved.json" --reserved
python scripts/probe_square_separation.py "$out/spacing.json" --mixed
python scripts/probe_paired_native.py "$out/native.json" --mixed
python scripts/probe_flat_bore.py "$out/flat.json"

s=$out/squares
python scripts/validate_paired_squares.py "$s/dev.json"
python scripts/validate_paired_squares.py "$s/reserved.json" --reserved
python scripts/probe_square_separation.py "$s/spacing.json"
python scripts/probe_square_separation.py "$s/web.json" --sweep
python scripts/probe_paired_native.py "$s/native.json"
python scripts/verify_kernel_rechecks.py docs/results/mixed-openings/squares.json --compare "$s"
