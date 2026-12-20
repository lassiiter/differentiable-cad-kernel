# Comparing SolidGrad with reverse-mode adOCCT

This optional Linux benchmark reuses the SolidGrad slot and clip studies, inertia
diagnostic and shallow cone regressions. The Python driver runs the existing
SolidGrad models and sends the same dimensions to a C++ port using adOCCT's active
`Standard_Real`. Neither SolidGrad nor its test environment links to adOCCT.

## Build and run

First obtain the [pinned benchmark archive](../README.md) as a sibling checkout.
Set `SOLIDGRAD_RESULTS` to its absolute `historical/0ddbd2714/docs/results` path
if it lives elsewhere. Start in the SolidGrad checkout with the release extension and CPU validation
dependencies active. On the Cloud machine use `source /workspace/activate.sh`.
The separate build needs Git, uv, a C++17 compiler, internet access for the
pinned public sources and tools, and several GB of scratch space. The build
script checks existing source revisions. Set `JOBS=2` on memory-limited hosts.
Copy the harness outside the checkout to keep generated files out of Git.

```bash
export D="$PWD"
export RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python -m pytest -q tests/geometry/test_slot_moments.py tests/geometry/test_clip_moments.py tests/differentiation/test_shallow_cones.py
work=$(mktemp -d)
cp validation/adocct/*.{py,sh,cpp,md} "$work/"
cd "$work"
bash build.sh
# Select one available CPU. Use the same CPU for both processes.
cpu=$(python -c 'import os;print(min(os.sched_getaffinity(0)))')
unset ADOCCT_PLACE_AFTER
taskset -c "$cpu" python bench.py run.jsonl --repeats 5
ADOCCT_PLACE_AFTER=1 taskset -c "$cpu" python bench.py after.jsonl --only adocct --repeats 0
taskset -c "$cpu" python fresh.py > fresh.jsonl
taskset -c "$cpu" python cones.py > cones.jsonl
python report.py run.jsonl fresh.jsonl cones.jsonl after.jsonl
```

To replay saved evidence without building adOCCT, run the following in the
SolidGrad checkout with the same CPU dependencies.

```bash
results=${SOLIDGRAD_RESULTS:-"$PWD/../solidgrad-benchmarks/historical/0ddbd2714/docs/results"}
D="$PWD" python validation/adocct/report.py "$results"/adocct/{run,fresh,cones,after}.jsonl.gz
```

## What each check covers

- `bench.py` loads the committed `original`, `confirmation`, `taper`,
  `posed135`, `inertia136` and `wall136` cases. It checks parameter order
  before using the saved analytical targets. Wall volumes and derivatives
  use the area of the part of a circular end outside the box. Eight extra
  positive-clearance cases pair with the eight larger crossings.
- `moments.cpp` builds planar lines and circular arcs, extrudes, performs
  booleans and applies the final rigid placement. The in-plane placement
  is applied to the sketch before extrusion, which commutes with the axial
  extrusion. Set `ADOCCT_PLACE_AFTER=1` to instead rotate and translate the extruded tool before any boolean. The reversed clip uses the same arcs with reversed wire orientation.
  Volume integration requests 1e-14 accuracy. Each active run starts with a
  reset tape, registers all design inputs, evaluates one weighted reverse
  sweep and optionally sweeps each output separately. The line protocol uses
  mode 0 for passive moments, 1 for timing, 2 for all moment derivatives,
  3 for all inertia derivatives and 4 for passive inertia.
- `fresh.py` checks central differences from new builds at both displacements
  for 36 predetermined cases. The actual perturbations are recorded in each
  row. These are diagnostic and never replace a missing native gradient.
- `cones.py` uses the same six inputs as `tests/differentiation/test_shallow_cones.py`.
  Both sides sample 63 interior angular stations at three heights. It checks
  positions, normals, their tilt derivatives and gradients of the six means.
  SolidGrad uses matched mesh corners, its velocity API, centered replay of normals
  at ±1e-5 radians and PyTorch reverse mode for the means. `cone.cpp` uses
  the exact conical face and reverse sweeps for each coordinate.
- `report.py` verifies case identities, input parameters, analytical references,
  recorded errors and SolidGrad seeding counters. Numeric pass counts use the
  existing maximum component error scaled by `max(1, abs(reference))` with
  a strict 1e-8 threshold. Null derivatives flag a nonfinite component. Solid validity and timing coverage are separate. Timing summaries use only cases that pass numerical checks and have one valid solid on both sides.

For a quick rerun use `python bench.py spot.jsonl --ids original-0 original-8
posed135-0 wall-12 --repeats 0`. The output file must be new. Use
`--only solidgrad` or `--only adocct` to isolate a path. `report.py` expects a
full paired run. The driver writes each case immediately so individual
failures can be inspected without waiting for the whole suite.

Saved JSON uses the historical keys `dcad` and `dcad128` for SolidGrad so the same validator can read earlier results.
