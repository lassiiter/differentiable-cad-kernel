# Plane cuts of a ring torus

This report records round 1 at `f8baa8bb`. See [round 2](axial-torus.md) for the subsequent axial intersection implementation.

**The exact Boolean path at this revision refuses unresolved plane cuts before they can
produce a wrong solid or feed a gradient calculation.** The surface query
provides both circles for perpendicular sections of ring tori. Constructing
a closed, differentiable truncated torus was still open at this checkpoint.

## Failure and acceptance criteria

At `61c2fb0c`, intersect a ring torus of major radius 5 mm and tube radius
2 mm with a box spanning x and y from −15 to 15 mm and z from −20 to 0 mm.
The exact Python path returned one planar disk with 30 triangles and zero
volume. Central symmetry requires half of 2π²Rr², or 197.3921 mm³.

For this safety milestone, require the specific uncertified intersection
error for 36 unsupported cuts and preserve 18 controls. Only a completed
solid with independent validation can earn construction credit. These are
development cases. They do not measure held-out generalization.

| Intersection outcome | [Before](torus-planes/before.json) | [After](torus-planes/after.json) |
| --- | ---: | ---: |
| Returned mesh with incorrect volume | 30 | 0 |
| Other build error | 6 | 0 |
| Explicitly uncertified cut | 0 | 36 |
| Supported crossing solids | 0 | 0 |
| Controls matching expected volume or empty result | 18 | 18 |

Scale all dimensions by 0.25, 1 or 10 and try both operand orders. Cut
through the center at 0°, 0.00001°, 20° and 90°, then offset the axial
plane by ±1 before scaling. For a retained lower portion at axial height h,
set u = h/r. The retained fraction is 1/2 + (asin(u) + u√(1−u²))/π by
integrating circular sections of the tube. Test a small box in the bore and
a tilted plane strictly beyond either side as controls. The 2% mesh volume
screen detects gross errors at the default tessellation. Empty results must
have no triangles. The separate [Python regressions](../../tests/test_boolean_intersections.py)
also exercise central cuts for union and both directions of subtraction.

## Where the wrong answer entered

The old perpendicular section discarded the inner radius. In the general
toroidal face splitter a complete closed curve has coincident endpoints,
so the split could also be discarded as too short. Oblique planes could
reach a sampled tracing routine even in exact mode. Subsequent classification
could retain the complete torus, a lone disk or nothing.

- [Surface intersection](../../crates/vcad-kernel-booleans/src/ssi.rs)
  uses R ± √((r−|h|)(r+|h|)) for the two radii. Exact tangency has one
  circle. The public surface query remains best effort for oblique cuts.
- [Bounds](../../crates/vcad-kernel-booleans/src/bbox.rs) use the projected
  major circle plus the tube radius. Along unit normal n the half-width
  is R‖axis × n‖ + r. Computing the cross product preserves small tilts
  where the dot product rounds to one.
- [Boolean filtering](../../crates/vcad-kernel-booleans/src/pipeline.rs)
  can exclude a polyhedron whose vertices are all strictly inside the open
  bore. The bore cylinder is convex. A plane beyond the projected width
  also misses the torus. For remaining candidates, exact mode reports
  uncertainty, including possible tangencies and cases where the finite
  faces might miss. This conservative policy can reject valid operations.
  No gradient is exposed for a rejected build.

## Independent comparison

[CadQuery and Open CASCADE results](torus-planes/occt.json) include both
volume integrations. All 54 cases have the expected solid count and pass
validity checks. At default integration precision, both operand orders of
the 0.25×, 20° cut missed the 1e-6 relative volume limit. With the same
solids and integration tolerance 1e-9, all 54 match the unchanged criterion.
The largest nonzero-volume relative discrepancy is 1.23e-7 or less.
An analytical volume check cannot certify every boundary detail.

## Reproduce

Build each revision in its own checkout with the [CPU setup](../../README.md#cpu-quick-start).
For the baseline use the validation script from `f8baa8bb` with the
`61c2fb0c` extension and checkout. The baseline command writes its JSON
before exiting with status 1. The implementation revision is `f8baa8bb`.
Each native report records the loaded extension hash.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
mkdir -p target/goal
python scripts/validate_torus_planes.py target/goal/native.json
python scripts/reference_torus_planes.py target/goal/native.json target/goal/occt.json
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/validate_revolved_solids.py target/goal/revolved.json
```

## Regression checks

[Recorded results](torus-planes/regressions.json) on Linux, Python 3.12.14
and Rust 1.100.1 include 1,119 Rust passes with four ignored and 60 Python
passes with five CUDA tests skipped. The baseline had 34 Python passes
and the same five skips. The 26 added cases test the refusal and clearance
behavior. The [revolution data](revolved-c3ef2c0d.json) reproduced byte for
byte before the change. Afterward only the extension hash differed. The
regression record gives that replacement value and both complete file hashes.
