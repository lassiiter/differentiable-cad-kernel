# Round 81 · Bounded edge selection after drilling

The previous release could accept a point on a bore, blend an
outside edge, then supply both a valid STEP solid and a gradient
for that unintended change. This round prevents that failure in
the [plate study](helix-layout.md#finishing-a-bore-after-drilling).
**None of the 16 requested bore finishes is supported yet.**

| Capture and direct STEP | Prior 33b48bed | Candidate e4046bd5 |
| --- | --- | --- |
| Original eight bore finishes | 4 wrong, 4 refused | 8 refused |
| Eight displaced bore finishes | 4 wrong, 4 refused | 8 refused |
| Unfinished plates | 2 correct | 2 correct |
| Exterior edge on drilled plates | 2 faceted, 2 refused | 2 faceted, 2 refused |

## Selection

The [program](../../crates/solidgrad-core/src/program.rs) used to
convert a near point into a planar endpoint pair whenever a
straight edge existed. The lower-level Rust query independently
ranked planar edges by endpoint distance. Both now use the
[same calculation](../../crates/solidgrad-fillet/src/near.rs)
before building a planar blend. Project onto the bounded segment
for straight edges. For plane–cylinder sections perpendicular to
the axis, project onto the circle and use the nearest endpoint
if that projection lies outside the short arc. Parallel cuts
can trace straight generators. Ignore periodic seams within
one face. The separate revolved profile path still handles
cylinder and cup rims.

A curved boundary within 10⁻⁹ mm of the nearest planar
distance or closer blocks the planar operation. This is a
conservative change. Unpaired boundaries, unresolved semicircles,
oblique cuts and unsupported surface pairs can also block a
planar pick even when the desired edge is straight. The
short-arc assumption follows the drilled plates' topology,
which records each rim as a chain. General major arcs would
need explicit trim information. Ties between planar edges
retain deterministic ordering. Avoid picking at corners.
No new derivative rule is needed for a refused operation.

The [Rust regressions](../../crates/solidgrad/tests/bore_rims.rs)
test four rays at both caps on both plates, including points
between rim samples. Of 48 picks, 16 on the planar side select
the intended straight edge and 32 on the bore side or tied
do not resolve to a planar edge. Also check the unused
continuation of a quarter arc and a tangent generator.
[Python tests](../../tests/test_bore_rim_selection.py) require
refusal on both capture and direct STEP with no new file.

## Independent checks

The [driver](../../scripts/probe_bore_rims.py) uses CadQuery
2.8.0 and OCCT on the same dimensions. It chooses the intended
rim by circumference and height, builds the finish, and checks
the reference volume against the analytic profile integral.
Seed 811303 changes the center, radius, finish size, cap and
pick point. See the [original](bore-rims/baseline.json.gz)
and [displaced](bore-rims/old-draw.json.gz) baselines and their
[original](bore-rims/guard.json.gz) and [displaced](bore-rims/draw.json.gz)
reruns. The eight erroneous exports were valid single solids,
all lacking the requested cone or torus. Their finish-size
slope errors ranged from 17.6% to 53.0%. The replacement
refuses before the solver receives a misleading derivative.

Picking (8, 0, 10) on the outside edge with a 0.25 mm finish
retains [previous](bore-rims/old-outer.json.gz)
[behavior](bore-rims/outer.json.gz). On sharp stock the two
exports match OCCT to 1.38 × 10⁻⁷ relative volume and
1.23 × 10⁻⁶ mm centroid distance. Both mesh slopes per case
are within 1%. Both STEP solids contain 1,542 planar faces and
one cylinder. OCCT uses seven planes and one cylinder for the
chamfer, six planes and two cylinders for the fillet. These
dcad blends still use local numerical probes. On rounded
stock both exterior finishes refuse. OCCT propagates around
the tangent chain, so that reference uses OCCT volume alone.

## Reproduction

Use Python 3.12.14, CPU Torch 2.16.0 and Rust 1.100.1.
[Manifest](bore-rims/manifest.json) records source revisions,
extension hashes and compressed artifact hashes. For the
paired run keep a copy of the Python package built at
`33b48bed` in `$prior/dcad` outside the source tree. Use the
common driver at `62e36048` with each binary. The JSON
revision identifies the driver. Start a fresh interpreter
for each command.

```bash
source /workspace/activate.sh
cd /workspace/differentiable-cad-kernel
export RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
maturin develop --release --locked --uv
t=target/check-rims
mkdir -p "$t"
PYTHONPATH="$prior" python scripts/probe_bore_rims.py "$t/baseline.json"
PYTHONPATH="$prior" python scripts/probe_bore_rims.py "$t/old-draw.json" --seed 811303
PYTHONPATH="$prior" python scripts/probe_bore_rims.py "$t/old-outer.json" --outside
python scripts/probe_bore_rims.py "$t/guard.json"
python scripts/probe_bore_rims.py "$t/draw.json" --seed 811303
python scripts/probe_bore_rims.py "$t/outer.json" --outside
python scripts/check_bore_rims.py "$t"
python scripts/check_bore_rims.py docs/results/bore-rims
cargo test --release --locked --no-fail-fast -j 2
python -m pytest -q -rs tests
```

The [paired audit](bore-rims/finalcheck.log.gz) passed.
[Rust](bore-rims/rust.log.gz) passed 1,194 tests with four
ignored. The [focused Python run](bore-rims/selection.log.gz)
passed 56. [Full Python](bore-rims/python.log.gz) passed 516
with 13 optional joined-study and five GPU skips. No GPU or
commercial-kernel comparison was performed. The next gate is
[actual bore finishing](../kernel-targets.md#exact-through-bore-finishing).
