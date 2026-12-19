# Box edge treatment screen

A 12 × 10 × 8 mm rectangular stock exposes two distinct risks.
The selective chamfer exporter divides each planar bevel into
1,536 faces. Two of these nominally valid solids fail during
gradient evaluation. The all-edge chamfer also rejects a large
valid cut. These are high-value problems for editable parts.

## Independent references

At `56b7eb2b`, select the vertical edge nearest (0, 0, 4),
all four vertical edges or all twelve edges. For both fillets
and chamfers try 0.25, 1.25 and 3.9 mm. Match CadQuery's edge
counts before blending. Each OpenCASCADE reference must be one
valid solid. Check volume changes with central differences at
1e-4 and 1e-5 mm. The [screen](../../scripts/probe_box_blends.py)
also checks an independent formula for all but the all-edge
chamfer, where the corner convention matters.

For k vertical edges remove k × height × size² times 1/2 for
a chamfer or (1 − π/4) for a fillet. The fully rounded box
is the sum of the inset core, six face slabs, twelve quarter
cylinders and eight spherical octants. Complex-step evaluation
gives the slopes. On these 15 cases the two OCCT slopes
agree with the analytic slopes to 1e-6 relative. The remaining
three compare the OCCT slopes with one another.

The [raw results](box-blends/before.json) separate STEP, mesh,
seeding and continuous volume derivative error. STEP requires a
valid single solid within 1e-6 relative volume and 1e-5 mm
centroid distance. The screen requires positive closed meshes
before and after rounding positions and relative volume and
slope errors below 1% at 48 segments. Passing that screen
does not certify the feature topology or its derivatives.

| Operation | STEP | Faces per successful STEP vs OCCT | 24-segment mesh and slope | 48-segment mesh and slope |
| --- | ---: | ---: | ---: | ---: |
| One fillet | 3/3 | 7 vs 7 | 3/3 | 3/3 |
| Four fillets | 3/3 | 10 vs 10 | 3/3 | 3/3 |
| All fillets | 3/3 | 26 vs 26 | 0/3 | 2/3 |
| One chamfer | 3/3 | 1,542 vs 7 | 3/3 | 3/3 |
| Four chamfers | 3/3 | 6,150 vs 10 | 1/3 | 1/3 |
| All chamfers | 2/3 | 26 vs 26 | 2/3 | 2/3 |

All 30 successful differentiation calls used a local numerical
probe. At 0.25 mm on all edges the fillet derivative error fell
from 4.11% to 1.03% with refinement. At 3.9 mm the coarse mesh volume also missed by 1.64%.
The STEP mass for the 0.25 mm fillet agrees to
better than 1e-12 relative for that shape. Separate discretization
error from the seeding mechanism in further testing.

## Failure isolation

- The [general blend loft](../../crates/vcad-kernel-fillet/src/blend_loft.rs)
  samples 32 profile intervals and 24 axial intervals. Two
  triangles per cell explain the observed face count exactly.
  A straight constant chamfer between planes needs one plane.
- The [unseeded captures](box-blends/steps-before.json)
  on four vertical edges pass at all three nominal sizes. The
  +1e-6 mm sample fails at 1.25 mm. Both ±1e-6 mm samples fail
  at 3.9 mm. All four of the corresponding ±5e-6 mm samples
  pass. The failing dimensions match the default local probes
  in the two gradient failures. The generic error does not
  identify the failing validation predicate.
- For all twelve edges at 3.9 mm even the nominal build fails.
  OCCT retains 363.768 of 960 mm³. The current
  [blend validator](../../crates/vcad-kernel/src/lib.rs)
  requires at least half the input volume. Even a geometrically
  correct result would fail that condition. This observation
  alone cannot certify dcad's rejected result. Check the
  geometry and topology directly before changing any guard.

For the next selective chamfer study require one planar face per
bevel, native derivatives, unchanged incidence over small edits,
valid edited STEP and agreement with the moving analytic planes.
Include unequal box sides, rigid transformations, all three axes,
selected end edges, near limits and explicit over-cut refusals.
Keep all-edge size checks and curved fillet work distinct.

## Reproduction

Use the [CPU setup](../../README.md#cpu-quick-start) and the
checkpoint scripts on `56b7eb2b`. Both screening commands return
status 1 on that kernel. Preserve the failures.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
mkdir -p target/review-blends
python scripts/probe_box_blends.py target/review-blends/before.json || test $? = 1
python scripts/probe_chamfer_steps.py target/review-blends/steps-before.json || test $? = 1
```

Audit the archive with
`python scripts/check_box_blends.py docs/results/box-blends`.
