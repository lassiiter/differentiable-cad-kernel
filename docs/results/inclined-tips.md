# Preserving the cap connections of an inclined blind hole

`stock.blind_drill(tool)` now uses the model's initial cylinder
dimensions to choose which stock cap vertices join the opening
during local edits. The tool still cuts at the actual inputs.
The [previous study](blind-sampling.md#remaining-switch) found
one layout switch in 24 inclined lateral probes. Its two vertices
appeared when the opening moved past a stock sample.

## Local correspondence

Each cap and the adjacent wall must use exactly the same
boundary vertices. Otherwise a triangle can end in the middle
of its neighbour's edge. The [wall splitter](../../crates/vcad-kernel-booleans/src/cyl_band.rs)
selects the nearest cap samples outside the opening, with a
small setback. On an inclined cut the opening can cross one
of those samples in a single optimizer step. The underlying
solid can stay regular throughout.

The [compiler](../../crates/dcad-core/src/program.rs) computes
a reference once from transformed cylinders. This uses the
parameters saved in the Python program's `reference` field.
Compilation walks just the two cylinder subtrees. It skips
unreachable nodes and does not run a Boolean to get the reference.
Existing JSON without the field still loads. Missing or unusable
initial supports leave the physical partition active. Actual
construction must still certify a single blind cut.

Let `R` be the stock radius, `o` the signed lateral offset divided
by `R` and `r` the cutter radius divided by `R`. In this study
the refined stock pitch `p` is `2π/(24n)`, where `n` is the base
stock circle count at 0.001 mm sag and at least 48 segments.
The [ordering guide](../../crates/vcad-kernel-geom/src/transverse.rs)
uses `m = p/32`. With unchanged angular frame and
`|o − o₀| + |r − r₀| ≤ m`, the initial interval
`[o₀ − r₀ − m, o₀ + r₀ + m]` contains both current extrema.
It must also stay strictly inside the stock. Use that interval
for choosing the cap stations. The intersection, physical
visibility tests, normals and native derivatives all use the
edited surfaces. The interval reserves a small fraction of a
refined chord and scales with the stock.

This rule describes the partition decision. It cannot guarantee
that all tessellation decisions are stable. A change of circle
resolution, the stock seam or the drill azimuth can change the
mesh. Recheck the signature and `same_mesh_layout` before reusing
a loss that depends on array indices. A new compiled program
owns new handles, even if it reproduces exactly the same geometry.

## Results

The [v1.88 protocol](../kernel-targets.md#inclined-tip-correspondence)
uses 24 inclined cuts. For each, move the lower or upper opening
tip onto the nearest refined stock station. Test both entrances,
both directions of the tool axis and ±10⁻⁶ and ±5 × 10⁻⁵ mm
lateral edits. Both endpoints must be closed and oriented, use
the same signature, triangle indices, corner indices and face
assignments, and match frozen positions and normals within 10⁻⁷
in both directions. Compare central volume differences and
autograd slopes against the [integrated chord reference](blind-sampling.md#evidence)
within 1%. Use f64, 48 circle segments and one height interval.

| Lateral pairs | Previous | Anchored | Anchored maximum central rate error |
| --- | ---: | ---: | ---: |
| At a station, `h = 10⁻⁶` mm | 192/192 | 192/192 | 0.694% |
| At a station, `h = 5 × 10⁻⁵` mm | 0/192 | 192/192 | 0.694% |
| Earlier inclined screen | 23/24 | 24/24 | 0.681% |
| Earlier smaller steps | 48/48 | 48/48 | 0.681% |
| Reserved inclined offsets | Unmeasured | 64/64 | 0.382% |

Only after the development checks passed, seed 893009 generated
32 additional cuts at the same two step sizes. Median central
rate error was 0.057%. Peak replay errors were 8.89 × 10⁻¹⁵ mm
in position and 1.31 × 10⁻¹⁵ in normals. This is a local
confirmation on one feature family. The seed is now regression
data. It is excluded from the final general-purpose evaluation.

For the 384 station pairs the previous peak central rate error
was 9.106%. On the updated build median error was 0.1041%,
peak relative mesh volume error was below 0.015% and none of
768 endpoint gradients used local or full seeding probes.
Maximum component differences in the 768 replays were
7.11 × 10⁻¹⁵ mm for positions and 1.45 × 10⁻¹⁵ for normals.
The original late switch in [case 10](inclined-tips/repro.json.gz)
passed with both ends of its opening tested independently
in the larger station screen.

The [48 detailed motion pairs](inclined-tips/anchor.json.gz)
compare forward velocities and reverse position and split-normal
contractions with both same-plan and fresh central differences.
The worst errors were 7.87 × 10⁻¹⁰, 4.70 × 10⁻¹² and
1.17 × 10⁻¹² respectively. The stock cap speed was zero and the
position adjoint residual was below 1.67 × 10⁻¹⁷. OpenCASCADE
reimported all 96 endpoint STEP files. Peak relative volume
error was 5.69 × 10⁻¹³ and the maximum distance from the opening
to its supports was 3.22 × 10⁻¹⁰ mm.

All 304 previously passing [round 88](blind-sampling.md) pairs,
84 STEP alignments and 96 size checks still pass. The wider
interval can select one additional cap station on either side.
Ten of the 96 size cases changed a mesh measurement versus the
[previous grid](blind-sampling/g5.json.gz). Nine gained two
or four vertices. The maximum relative cutter radius slope error
rose from 0.0946% to 0.109%, still within the 1% limit. The
median rose from 0.0160% to 0.0167%. This is a correspondence
improvement with a small discretization cost.

## What changed outside the local interval

The first candidate `80336d44` passed all 384 station pairs.
The [additional margin screen](inclined-tips/candidate/limits.json.gz)
then found two wrong replays. In cases 245 and 253 both wall
connections translated by one cap station. The mesh still had
6494 vertices, 12984 triangles and the same loop lengths.
`same_mesh_layout` detected different triangles but the coarser
signature allowed direct frozen evaluation. Peak component
differences were 0.006506 mm in positions and 0.03761 in normals.

An incidence check is a common way to identify a shared
boundary. For a related representation, OpenCASCADE provides
[TopExp::MapShapesAndAncestors](https://dev.opencascade.org/doc/refman/html/class_top_exp.html)
to associate lower-dimensional shapes with their parent shapes.
Here the correspondence has to survive rebuilding the whole
program, so the identity used by the frozen plan matters.

The [signature](../../crates/vcad-kernel-tessellate/src/frozen.rs)
now includes the canonical vertex slots used more than once by
the stock panels of a fixed blind cut. That detects the moved
junctions without hashing floating-point positions. The
[regression](../../tests/test_blind_drill.py) checks stale
positions and normals in both directions as well as the
nearby compatible edit. A separate test verifies ownership
and compares all position, normal, triangle and face arrays
after serializing and reloading the program.

For these 24 tools the lateral allowance `R m` ranged from
0.0002455 to 0.0002918 mm. The [final screen](inclined-tips/limits.json.gz)
uses both signs and 95% and 105% of this allowance at each of
the 48 locations. All 96 inside edits retained the layout.
Of the 96 outside edits, 47 retained it and 49 changed it.
All 49 changes rejected stale position and normal evaluation
with `TopologyChangedError`. All 192 fresh mesh measurements
matched the first candidate. The signature decision changed
only for the two missed replays.

## Moving the grid

The [comparison](../../scripts/validate_inclined_tips.py) uses
the original entrance and axis choice at each of the 48 tip
locations. To first order a cap station should follow the tip
at angular speed `−sign / sqrt(R² − (y ± radius)²)` radians
per mm. The cutter is rotated in the opposite direction before
the Boolean and the result is rotated back. This preserves
the physical cut while moving the stock sampling frame. A
separate control rotates only the stock before cutting. Its
seam moves relative to the canonical circle grid.

The [moving grid](inclined-tips/grid-current.json.gz) produced
closed meshes at all 96 endpoints. None of the 48 pairs kept
the centre layout. Median endpoint vertex count was about 21%
of the centre count. The [seam control](inclined-tips/seam-current.json.gz)
had 35 pairs with an explicit build refusal. In the other 13,
neither endpoint matched the centre layout. The driver stops
a pair at its first exception, so these are pair counts. The
prior and updated extensions reproduced the same outcomes.
This comparison tests two specific ways of moving a grid
through the current Boolean pipeline. It does not rule out
a different moving parameterization.

These rotations preserve continuous geometry. Their sensitivity
to the sampling frame and the failed cylinder intersections
are unresolved. Avoid inferring general rotation invariance
from the local lateral results.

## CPU measurements

The [prior](inclined-tips/prior-time.json.gz) and
[updated](inclined-tips/time.json.gz) measurements repeat the
round 88 fixed-grid timing cases. Each cell is median / maximum
in milliseconds over ten warm runs, split evenly between the
two tool axis conventions. The process uses two Rayon workers
and one OpenMP and OpenBLAS thread. Every case had 6496 vertices.

| Policy and floor | Capture | Reverse | STEP to memory |
| --- | ---: | ---: | ---: |
| Prior, shallow | 158.34 / 252.58 | 17.56 / 21.52 | 8.74 / 8.95 |
| Anchored, shallow | 153.52 / 166.50 | 16.98 / 18.01 | 8.57 / 10.55 |
| Prior, ordinary | 159.38 / 160.39 | 17.31 / 17.68 | 8.84 / 9.34 |
| Anchored, ordinary | 156.00 / 219.90 | 16.99 / 19.47 | 8.50 / 9.62 |

Peak RSS was 711.0 MiB before and 710.1 MiB after, including
the interpreter and libraries. Compilation is outside these
times. Median program construction in the 48-case anchored
motion run was 0.269 ms. Variability in these short runs
precludes a speedup claim. Both versions still have the
[higher cost of the fixed entrance grid](blind-sampling.md#cpu-cost)
compared with ordinary adaptive subtraction.

## Reproduction

Use the [CPU setup](../../README.md#cpu-quick-start) with SciPy.
Scripts and the [manifest](inclined-tips/manifest.json) identify
the builds by extension SHA-256. In each environment build the
extension before starting the Python process. Separate the
binaries by environment or put a copy of the earlier `dcad`
package first on `PYTHONPATH` for the prior commands. Use the
scripts from `b06bf0bb` for both. The run directory must be shared.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
sha256sum python/dcad/*.so
d=target/inclined-tips
mkdir -p "$d"
# Prior extension from cb7706ac
python scripts/probe_blind_sampling.py "$d/repro.json" lateral
python scripts/probe_blind_sampling.py "$d/old0.json" tips --slice 0 192
python scripts/probe_blind_sampling.py "$d/old1.json" tips --slice 192 384
python scripts/validate_inclined_tips.py "$d/moving.json" --seam
python scripts/validate_inclined_tips.py "$d/grid.json" --grid
python scripts/time_blind_sampling.py "$d/prior-time.json" --fixed
# Final extension from b620e08b
python scripts/probe_blind_sampling.py "$d/screen2.json" lateral
python scripts/probe_blind_sampling.py "$d/tips0.json" tips --slice 0 192
python scripts/probe_blind_sampling.py "$d/tips1.json" tips --slice 192 384
python scripts/validate_inclined_tips.py "$d/anchor.json"
python scripts/probe_tip_limits.py "$d/limits.json"
python scripts/validate_inclined_tips.py "$d/seam-current.json" --seam
python scripts/validate_inclined_tips.py "$d/grid-current.json" --grid
python scripts/probe_floor_sampling.py "$d/sizes.json" --fixed
python scripts/probe_shallow_alignment.py "$d/aligned.json" --fixed
for group in original steps neighbors reserved smaller
do
  python scripts/probe_blind_sampling.py "$d/$group.json" "$group"
done
python scripts/check_inclined_tips.py "$d" --development
python scripts/probe_blind_sampling.py "$d/confirmation.json" confirmation
python scripts/time_blind_sampling.py "$d/time.json" --fixed
python scripts/check_inclined_tips.py "$d"
python scripts/check_inclined_tips.py docs/results/inclined-tips
cargo test --release --locked --no-fail-fast -j 2
python -m pytest -q -rs tests
```

Rust passed 1196 tests with four ignored. The Python suite
passed 583 with 18 skipped, including 13 optional joined
checks and five GPU checks. During a concurrent Rust build
and geometry sweep the unrelated mug test measured 25.56 ms
of synthesis against its 25 ms limit. The focused rerun and
the full suite with other jobs idle passed without changing
the threshold. The [manifest](inclined-tips/manifest.json)
records both runs. No GPU or general kernel parity claim
follows from this study.
