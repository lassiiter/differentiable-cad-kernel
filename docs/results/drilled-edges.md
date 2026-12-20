# Exterior edges after drilling

[Round 86 protocol](../kernel-targets.md#exterior-edges-after-drilling)
was frozen in `6ac64346`. The [candidate](../../crates/solidgrad-fillet/src/drilled_edge.rs)
is `85d28eee`. All 32 sharp-stock examples passed before testing
the 16 reserved cases. Seed 862193 is now regression data.
[Manifest and checksums](drilled-edges/manifest.json) identify each
loaded extension.

## Example

```python
import dcad as dc
import torch

m = dc.Model()
r = m.param("drill", 2.)
c = m.param("round", .25)
plate = m.cube(20., 15., 10.) - m.cylinder(r, 12.).translate(8., 7., -1.)
p = m.compile(plate.fillet_edges(c, near=(10., 0., 10.)))
theta = p.initial_theta()
moments = p.plate_moments(theta, circle_segments=48)
gradient, = torch.autograd.grad(moments[0], theta)
```

Use `chamfer_edges` for a planar bevel. Pick the interior of one
straight outer edge of a drilled cap on rectangular stock. Both
openings of each cylinder must remain intact. The setback has to
leave a positive gap to the hole and a positive transverse edge.
The builder reserves 10⁻⁸ mm at these boundaries. A different edge
choice requires a fresh capture.

## Failure and repair

The [old controls](drilled-edges/base.json.gz) both exported
valid sharp-stock solids. Each had 1542 planes and one cylinder.
The fillet was missing its curved strip even though the relative
volume error was only 1.38 × 10⁻⁷. The general loft ran because
the plane-chain builder excludes faces with holes. Its faceted
construction also incurred two local probe steps.

The new path recognizes the two planar supports through the
certified drilled cap. It separates each endpoint into two
setback stations, splices the transverse edges into the two
end faces and pairs the new strip with the four surrounding
half-edges. The original cap and side supports remain in place.
The [topology tests](../../crates/solidgrad/tests/bore_rims.rs)
verify reciprocal twins, edge ownership, outgoing vertex links
and unchanged drill contour identities. The new strip is a
plane or a quarter cylinder. Include the selected supports in
the frozen signature to distinguish opposite edges with equal
face counts.

The [surface rates and integrated moments](../../crates/solidgrad-core/src/seed/plate.rs)
use the two support normals and their angular velocities. The
fillet center follows the end-plane midpoint, one radius inside
both supports. The chamfer normal velocity equals the sum of
the support speeds at the bevel origin minus the setback rate,
divided by √2. For length L and setback c, subtract volume
`Lc²/2` or `Lc²(1−π/4)` from the drilled block. From the uncut
edge midpoint, the corresponding inward first moment along each
normal is `Lc³/6` or `Lc³(5/6−π/4)`. This is a closed form for
the certified section. General trimmed surfaces need separate
integration.

## Evidence

At 48 segments, each sharp-stock program includes nominal,
±2% drill radius and ±2% finish size. The independent CadQuery
2.8.0 construction selects a straight edge by its midpoint.
Check both direct and retained STEP exports with OCCT. Require
one valid solid, expected face counts, centroid, volume,
unchanged circular trims at both ends, strip area, long edge
setbacks and fillet radius and axis. The mesh must have paired
directed edges, positive signed volume and consistent split
normals. All passing derivatives used analytic surface seeds.

| Set | Builds | STEP checks | Directional pairs | Peak relative STEP volume error | Peak centroid error, mm |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original | 160 | 320 | 320 | 3.34 × 10⁻¹⁶ | 7.17 × 10⁻¹⁵ |
| Reserved | 80 | 160 | 160 | 8.89 × 10⁻¹⁶ | 6.16 × 10⁻¹⁵ |

All passed. Relative mesh volume error peaked at 3.02 × 10⁻⁵.
The maximum mesh slope errors for radius and finish were
0.111% and 0.278%. The continuous volume rates agreed with
closed form to 1.10 × 10⁻¹⁴ scaled error. The [new controls](drilled-edges/outer.json.gz)
have seven planes and one cylinder for the chamfer, six planes
and two cylinders for the fillet.

The motion probes cover radius, finish, X rotation in degrees,
Y translation and a mixed direction at 10⁻⁵ and 5 × 10⁻⁶.
Each endpoint required the same topology and layout. Check
forward speeds, reverse contractions of positions and normals,
and agreement between fresh and frozen samples. Worst mesh
derivative discrepancy was 1.02 × 10⁻⁹. For the unscaled
[round 85 moment contraction](paired-finishes.md#validation),
maximum error divided by max(1, absolute slopes) was
2.48 × 10⁻⁷ against fresh native differences and 1.17 × 10⁻⁷
against OCCT. The archived records include the unit-scaled
contraction as well.

The [clearance sweep](drilled-edges/web.json.gz) covers
16 choices of side, cap and treatment at 1 mm setback.
Capture and direct STEP both refused all 64 gaps of −0.1,
−10⁻⁶, 0 and 5 × 10⁻⁹ mm. All 48 cases at 10⁻⁷, 10⁻⁵ and
0.001 mm built closed meshes and valid STEP solids. The
[focused tests](../../tests/test_drilled_edges.py) also check
moving dimensions on rotated stock, a second bore limiting
clearance, and changed edge selection.

## CPU measurements

The [timing driver](../../scripts/time_drilled_edges.py) at
`43fdc705` ran in separate processes after other studies finished.
The older package saved from `ed9f934c` contains the faceted path.
The original four-control correctness baseline above uses `b31d9540`.
Both timed requests use a 0.25 mm setback, the same hole and
48 segments. After one first call each, time twelve repetitions
in shuffled order. Median times are ms. Total includes capture
with split normals, a mesh volume backward and retained STEP bytes.

| Case | Capture | Gradient | STEP | Total | Maximum total | STEP bytes |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Previous chamfer | 20.65 | 99.23 | 15.46 | 136.24 | 246.77 | 1915083 |
| Analytic chamfer | 11.62 | 1.23 | 0.54 | 13.48 | 16.04 | 38488 |
| Previous fillet | 20.89 | 87.81 | 15.41 | 124.45 | 137.71 | 1915083 |
| Analytic fillet | 11.32 | 1.30 | 0.51 | 13.05 | 14.61 | 38734 |

Peak process RSS was 747612 KiB before and 724944 KiB after,
including Python libraries and the bars check below. The geometry,
mesh sizes and seeding paths changed. This is a comparison of
the same requests on this host, with no general speed claim.

An initial concurrent [Python run](drilled-edges/python.log.gz)
missed a 10 ms synthesis limit on patterned bars at 22.03 ms.
The complete repeat passed unchanged. During the isolated
timing run 100 repetitions on the current extension had
median 0.110 ms, p95 0.214 ms and maximum 7.793 ms.
Host contention is plausible. A single failed timing observation
does not establish the cause. The original gate remains in force.

## Reproduction

The Rust suite passed 1196 with four ignored. The complete Python
rerun passed 563 with 18 skipped, including 13 optional joined
checks and five GPU checks. The paired-rim regression retained
576 builds, 896 derivative pairs, 224 moving-selector checks and
168 web decisions. All 32 plate recovery runs and 256 derivative
pairs also passed. These are CPU results. Use the source tree
extension at `python/dcad/_dcad.abi3.so` and fresh processes.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/round86
mkdir -p "$t/reg/plate"
maturin develop --release --locked --uv
sha256sum python/dcad/*.so
# Run at b31d9540 to obtain base.json, then rebuild the candidate
python scripts/probe_bore_rims.py "$t/base.json" --outside
python scripts/probe_bore_rims.py "$t/outer.json" --outside
python scripts/probe_drilled_edges.py "$t/nom.json" nominal
python scripts/probe_drilled_edges.py "$t/geometry.json" geometry
python scripts/probe_drilled_edges.py "$t/reserved.json" geometry --reserved
python scripts/probe_drilled_edges.py "$t/motion.json" motion
python scripts/probe_drilled_edges.py "$t/rmotion.json" motion --reserved
python scripts/probe_drilled_edge_web.py "$t/web.json"
python scripts/check_drilled_edges.py "$t"
cargo test --release --locked -p vcad-kernel --test bore_rims
cargo test --release --locked --no-fail-fast -j 2
python -m pytest -q -rs tests
# prior contains the saved dcad package from ed9f934c
PYTHONPATH="$prior" python scripts/time_drilled_edges.py "$t/prior.json"
python scripts/time_drilled_edges.py "$t/current.json"
python scripts/check_drilled_edges.py docs/results/drilled-edges --regression
python scripts/check_plate_moments.py docs/results/drilled-edges/reg/plate
```

Use the [paired finish commands](paired-finishes.md#reproduce)
for geometry, motion, moving and web with `t=target/round86/reg`.
Use the [plate commands](plate-moments.md#reproduction) for
recovery and gradients with `t=target/round86/reg/plate`.

## Remaining limit

Picking an exterior edge after rounding the four vertical corners
still refuses both treatments. A correct result must continue
through each tangent corner around the perimeter. The selection
now reports this limitation explicitly. A vertical edge, combined
rim and exterior treatments, variable sections and repeated
exterior operations are outside this study.
