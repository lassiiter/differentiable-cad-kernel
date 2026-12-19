#!/usr/bin/env bash
# Regenerate one group per invocation. Use a separate output directory per build.
set -euo pipefail
out=${1:?Choose an output folder}
group=${2:?Select static, 0, 1, 2, reserved, confirmation, verification, or spaced}
binary=${3:-target/release/examples/inspect_square_pair}
mkdir -p "$out"
case "$group" in
    static)
        for set in "" reserved confirmation verification; do
            for mode in static controls; do
                python scripts/validate_array_dividers.py "$out/$mode${set:+-$set}.json" \
                    --mode "$mode" --binary "$binary" ${set:+"--$set"}
            done
        done
        ;;
    0|1|2)
        python scripts/validate_array_dividers.py "$out/motion-$group.json" --mode motion --shard "$group" 3
        ;;
    reserved|confirmation|verification)
        python scripts/validate_array_dividers.py "$out/motion-$group.json" --mode motion "--$group"
        ;;
    spaced)
        mkdir -p "$out/spaced"
        for mode in static native motion; do
            for set in "" reserved; do
                python scripts/validate_bore_arrays.py "$out/spaced/$mode${set:+-$set}.json" \
                    --mode "$mode" --binary "$binary" ${set:+"--$set"}
            done
        done
        python scripts/validate_bore_arrays.py "$out/spaced/controls.json" --mode controls
        ;;
    *) echo "Unknown group $group" >&2; exit 2 ;;
esac
