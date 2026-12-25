# Comparison with adOCCT

An optional Linux benchmark against adOCCT, the version of Open CASCADE with automatic gradients.
A Python driver builds slots, clipped circles and shallow cones in SolidGrad, and sends the same
dimensions to a C++ program that uses adOCCT. SolidGrad itself never links to adOCCT.

For a newer and broader comparison, see [Results](../../docs/results.md#volume-area-and-centroid-against-adocct).

## Check the saved results

Get the [archived data](../README.md#archived-data) first. Then, from the repository root:

```bash
results=${SOLIDGRAD_RESULTS:-"$PWD/../solidgrad-benchmarks/historical/0ddbd2714/docs/results"}
D="$PWD" python validation/adocct/report.py "$results"/adocct/{run,fresh,cones,after}.jsonl.gz
```

## Run it again

This needs Git, uv, a C++17 compiler, internet access and several GB of disk space. Set `JOBS=2`
if memory is short. If the archive is not next to this repository, set `SOLIDGRAD_RESULTS` to the
full path of its `historical/0ddbd2714/docs/results` folder.

```bash
export D="$PWD"
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
work=$(mktemp -d)
cp validation/adocct/*.{py,sh,cpp,md} "$work/"
cd "$work"
bash build.sh
cpu=$(python -c 'import os;print(min(os.sched_getaffinity(0)))')   # one core for both
unset ADOCCT_PLACE_AFTER
taskset -c "$cpu" python bench.py run.jsonl --repeats 5
ADOCCT_PLACE_AFTER=1 taskset -c "$cpu" python bench.py after.jsonl --only adocct --repeats 0
taskset -c "$cpu" python fresh.py > fresh.jsonl
taskset -c "$cpu" python cones.py > cones.jsonl
python report.py run.jsonl fresh.jsonl cones.jsonl after.jsonl
```

For a quick run, use `python bench.py spot.jsonl --ids original-0 wall-12 --repeats 0`. The output
file must be new.

## What each file does

| File | Purpose |
| --- | --- |
| `bench.py` | Runs the slot and clip cases in both kernels, with timings |
| `moments.cpp`, `cone.cpp` | The adOCCT side |
| `fresh.py` | Checks gradients against rebuilt parts for 36 cases |
| `cones.py` | Compares positions and normals on shallow cones |
| `report.py` | Checks the saved numbers against formulas and summarises them. Passing means an error below 1e-8. |

`ADOCCT_PLACE_AFTER=1` places the adOCCT tool after extruding it instead of before.
