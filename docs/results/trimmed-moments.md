# Volume gradients at an opening in a side wall

Round 104 extends `program.plate_moments(theta)` to a rectangular
block cut through by a circular segment. Use the result for losses
based on volume or centroid. A mesh loss still differentiates its
triangles. The difference matters near contact.

At 0.00001 mm overlap, pushing the cutter outward increases
the volume left in the block. These are the measured derivatives
for the [original cut](wall-crossings.md#chord-error) in mm².

| Objective | Radius | Cutter x |
| --- | ---: | ---: |
| [Signed triangles](trimmed-moments/after/strips.json.gz), 48 segments, forward winding | −63.67361 | −10.30666 |
| [Continuous solid](trimmed-moments/after/moments.json.gz), either winding | −53.29046 | +0.11662 |
| Independent circular segment formula | −53.29046 | +0.11662 |

## Example

```python
import math
import torch
import dcad as dc

m = dc.Model()
r = m.param("radius", 1.7)
x = m.param("x", 10.30001)
s = m.sketch().move_to(r, 0.)
a = math.radians(73.)
s.arc_to(r*math.cos(a), r*math.sin(a), center=(0., 0.), ccw=True)
s.arc_to(-r, 0., center=(0., 0.), ccw=True).close()
tool = s.extrude(12.).rotate(0., 0., -21.).translate(x, 5., -1.)
p = m.compile(m.cube(12., 10., 10.) - tool)
t = p.initial_theta(dtype=torch.float64)
moments = p.plate_moments(t, circle_segments=48)
volume, centroid = moments[0], moments[1:] / moments[0]
gradient, = torch.autograd.grad(volume, t)
```

## Method and limits

[Source](../../crates/solidgrad-core/src/seed/plate/trimmed.rs) at
`3cd4e5fbf`. Inspect both operands at capture, including inference.
Require a box, one through extrusion with one chord and coaxial
circular arcs, no holes in the tool and strict clearance beyond
both caps. Rigid motions are allowed. Exclude tangency to the
stock planes, even if the tangent falls outside the retained arc.
Require paired oriented triangle edges, matching top and bottom
wall chains and one incoming and one outgoing section edge at
every junction. The guard uses absolute distances of 10⁻⁸ mm and
angular tests at 10⁻¹⁰. The vertex incidence check is quadratic in
the number of section edges. These checks rely on the underlying
Boolean. They do not establish validity for arbitrary trims.

Work in a moving midplane with origin on the cylinder axis. For
section position **q** and outward normal **n**, integrate
**q** · **n** along the boundary and divide by two for area.
Weight the integrand by **q** and divide by three for the first
moment. Both follow from the planar divergence theorem. Recover
arc spans from successive signed angles on the support circle.
Evaluate the integrals on the circle itself.

For a shape derivative, integrate the normal speed relative to
the moving plane, with and without the position weight. Straight
edges have affine normal speed. On an inward circular wall it is
the negative of the radius rate plus radial center velocity,
with the negative sign applied to both terms. The integrated
radial direction and its outer product give the two fluxes.
Include cap separation, frame spin and translation when returning
to world coordinates. This avoids differentiating the two nearly
coincident roots. The native Jacobian uses analytic surface
rates and rejects numerical seeding. PyTorch applies its transpose
for first derivatives on the accepted topology.

## Coverage

The [previous build](trimmed-moments/before/integrals.json.gz)
returned no moments on these 104 inputs. The [new build](trimmed-moments/after/integrals.json.gz)
supports 91. Six negative controls remain rejected, two sketch
windings each at tangency, blind depth and flush depth. The other
seven failures are **valid shapes** in the independent construction.
The kernel still detects an open stock boundary for the reversed
0.1 mm overlap and six 0.000006 mm overlaps.

| Development inputs | Supported | Largest scaled Jacobian error |
| --- | ---: | ---: |
| Seven clearances and six overlaps in both windings | 25/26 | 4.37 × 10⁻⁸ |
| Three other angles and eight overlaps with shifted centers, seed 103081 | 42/48 | 4.98 × 10⁻⁸ |
| Offset chords at 0.5×, 1× and 3× with varied pose, seed 104017 | 24/24 | 2.28 × 10⁻¹¹ |

Compare the four world moments and all eight columns with an
[independent formula](../../tests/test_trimmed_moments.py).
Subtract a circular segment and add back the cap beyond the wall.
These placements keep the entire cap above the chord. Differentiate
that formula with PyTorch. Vary radius, both center coordinates,
sketch angle, stock width and height, world x rotation and world x
translation. Scale errors by max(1, |reference|) per entry.
The [checks](trimmed-moments/checkMass.log.gz) found at most
5.39 × 10⁻¹⁵ for values and 1.46 × 10⁻⁹ for the weighted transpose.
All 91 used zero local probes and zero fallback parameters. Values
at 48 and 128 segments agreed exactly in this run.

CadQuery 2.8.0 with OCP 7.9.3.1.1 built a single three-point arc
and performed the cut independently. Each of 98 solids was valid.
Worst relative volume error against the formula was 1.36 × 10⁻¹³
and centroid distance was below 1.76 × 10⁻¹² mm. All 91 direct
and 91 retained STEP reimports produced one valid solid each.
Maxima were 7.77 × 10⁻⁷ relative volume and 2.13 × 10⁻⁶ mm centroid
distance, within the [limits](../kernel-targets.md#trimmed-arc-volume).
These are development cases. No general intersection, accuracy
at arbitrary scales or held-out comparison follows.

## Independent rebuilds

On 14 placements rebuild both sides of each parameter perturbation,
requiring the original topology signature. All 672 rebuilds succeeded.
Use h = 10⁻⁴ in the parameter's units (mm or degrees), capped at 5%
of the wall distance for radius, x and width. Compare each four-entry
central difference with the corresponding native vector at 10⁻⁶ scaled
error. Keep the raw misses alongside a post hoc convergence check
using (4D(h/2) − D(h))/3 to cancel the leading quadratic term.

| Step | Passing vectors | Maximum error |
| --- | ---: | ---: |
| h | 100/112 | 1.56 × 10⁻⁴ |
| h/2 | 102/112 | 3.88 × 10⁻⁵ |
| h/4 | 106/112 | 9.70 × 10⁻⁶ |
| First extrapolation | 112/112 | 7.09 × 10⁻⁷ |
| Second extrapolation | 110/112 | 1.62 × 10⁻⁶ |

All six misses at h/4 are x translations. Error shrinks roughly
fourfold with each halving for the worst displacement. At 0.00001 mm
overlap h/4 is just 1.25 × 10⁻⁷ mm. Subtracting world moments at
this step is sensitive to rounding. The finer extrapolation still
misses in both windings there.

## Cost and regressions

[Alternating CPU processes](trimmed-moments/costMass.log.gz) on
12 placements, one warmup per placement, 16 shuffled repetitions
and 192 samples per build. Median capture with gradients went
from 11.27 to 11.35 ms and inference from 10.96 to 11.35 ms.
Median paired ratios were 1.007 and 1.031. With the capture
available, the new forward took 0.275 ms median and 0.469 ms p95.
Weighted backward took 0.671 ms median and 1.474 ms p95. Peak
worker RSS including Python, Torch and CAD libraries was 711620
and 712148 KiB. Single machine, no isolated allocation estimate.

All 220 existing records matched exactly across disk geometry,
motion, slot pose, scale, contact, neighboring placements and
junctions. The [mesh bias](wall-crossings.md#chord-error)
remains. The [focused suite](trimmed-moments/trialMass.log.gz)
went from [2/10](trimmed-moments/baseMass.log.gz) to 10/10.
[Rust](trimmed-moments/rustMass.log.gz) passed 1,205 with four
ignored and an existing unreachable pattern warning in
`seam_conformity`. [Python](trimmed-moments/suiteMass.log.gz)
passed 698 with 13 optional skips and five unavailable GPU checks.
The [optional build](trimmed-moments/joinedMass.log.gz) passed 24
tests and the [OCCT void check](trimmed-moments/voidMass.log.gz)
passed on six shapes.

## Reproduction

See the [manifest](trimmed-moments/manifest.json) for hashes,
versions and source revisions. To verify the archived trials run
`PYTHONPATH=tests:scripts python scripts/validate_trimmed_moments.py docs/results/trimmed-moments`.
For fresh trials use the drivers at `3cd4e5fbf` and the archived
helpers below. Build `bc090ba43` separately in a clean worktree
with the same release command and copy its built `python/dcad`
directory into `$t/before/dcad`. Run from the current code revision
with the Python environment activated.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review104
mkdir -p "$t"/{before,after}
for f in docs/results/trimmed-moments/*.py.gz; do
    gzip -dc "$f" > "$t/$(basename "$f" .gz)"
done
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin develop --release --locked --uv -j 2
sha256sum python/dcad/*.so
for k in before after; do
    export PYTHONPATH="$t/$k:tests:scripts"
    flag=()
    if test "$k" = before; then flag=(--baseline); fi
    python scripts/validate_trimmed_moments.py "$t/$k" --collect "${flag[@]}"
    for f in contact nearby strips moments scale; do
        python "$t/$f.py" "$t/$k/$f.json"
    done
    python scripts/probe_half_disk.py "$t/$k/disk.json"
    python scripts/probe_half_disk.py "$t/$k/motion.json" --motion
    python scripts/probe_slot_pose.py "$t/$k/pose.json"
done
PYTHONPATH=tests:scripts python scripts/validate_trimmed_moments.py "$t"
unset PYTHONPATH
python "$t/paired.py" "$t"
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast -j 2
mkdir -p target/occt_inner
python validation/occt_inner/void_reference.py "$t/voids.json"
DCAD_OCCT_VOID_REFERENCE="$PWD/target/occt_inner/void_reference" cargo test --release --locked -p vcad-kernel --test void_roundtrip -- --ignored --nocapture occt_void_reference_files
CARGO_TARGET_DIR="$PWD/target/r96-native" maturin build --release --locked --features extension-module,joined-bore-study -j 1 --out "$t/wheels"
python -m zipfile -e "$t"/wheels/*.whl "$t/optional"
PYTHONPATH="$t/optional" python -m pytest -q -rs tests/test_joined_*.py
```
