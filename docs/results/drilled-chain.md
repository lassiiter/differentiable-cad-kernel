# A continuous finish around a drilled cap

Selecting one straight outer edge on a vertically rounded plate now
finishes the entire tangent perimeter of that cap. Both openings of
the through hole stay in place. The [previous build](drilled-chain/base.json.gz)
refused both rounded examples. The [new controls](drilled-chain/outer.json.gz)
pass for sharp and rounded plates.

## Example

```python
import dcad as dc
import torch

m = dc.Model()
hole = m.param("hole", 2.)
corner = m.param("corner", 1.5)
size = m.param("size", .25)
stock = m.cube(20., 15., 10.).fillet_edges(corner, direction=(0., 0., 1.))
drilled = stock - m.cylinder(hole, 12.).translate(8., 7., -1.)
p = m.compile(drilled.fillet_edges(size, near=(10., 0., 10.)))
theta = p.initial_theta()
mass = p.plate_moments(theta, circle_segments=48)
centroid = mass[1:]/mass[0]
slopes, = torch.autograd.grad(mass[0], theta)
```

Use `chamfer_edges` for the bevel. Pick the interior of a straight
edge in the local frame of the drilled plate. The setback must be
positive, below the corner radius, clear of the drilled openings and
short of the opposite cap. The builder reserves 10⁻⁸ mm at each
limit. All four vertical corners must already have the same radius.
On [sharp stock](drilled-edges.md) the treatment stops at each end
of the selected edge.

## Geometry and motion

The [builder](../../crates/solidgrad-fillet/src/drilled_chain.rs)
walks the selected cap in a deterministic order, checking the four
straight supports and four tangent quarter cylinders. It reuses
the side walls and cap, shortens the vertical corners and splices
in eight strips. The [topology test](../../crates/solidgrad/tests/bore_rims.rs)
checks reciprocal twins, outgoing vertex ownership and the original
hole coedges. A bevel adds four planes and four conical patches.
A round adds four horizontal cylinders and four torus patches.
Only the outer quarter of each tube is used, including when its
minor radius exceeds its major radius.

The [first export](drilled-chain/initial.json.gz) illustrates why
a validity flag alone is insufficient. OCCT accepted the chamfer
with eight straight chords in place of the circular rails, giving
2849.044 mm³ instead of 2852.931 mm³. The fillet failed the shell
guard. Meshing and STEP now use the same circle centers. The two
rails of a corner share the segmentation of its original radius.
The grid across each tube matches the adjoining cylinders.

The first closed chamfer mesh passed frozen differences but missed
fresh velocities by up to 0.94 mm per mm of corner motion in the
first example. The cone and cylinder intersection constrains height
and radius but leaves azimuth free. Both replay and differentiation
now follow the moving center and the preceding straight support.
Capture retains the conical rails in double precision. The old
[near-collapse screen](drilled-chain/limit3.json.gz) also found a
closed mesh could lose 48 vertices when the inset radius fell below
the ordinary weld tolerance. The certified chain uses a 10⁻¹⁰ mm
match for its double-precision samples.

## Continuous mass

For width W, depth D, corner radius R and setback c, the uncut
perimeter P is `2(W+D−(4−π)R)`. At depth cu below the treated cap,
the parallel inset is cw. Its removed area is `Pcw−πc²w²`.
For a chamfer `w = 1−u`. For a round `w = 1−sqrt(1−(1−u)²)`.
Integrating from u = 0 to 1 gives the following coefficients.

| Section | ∫w | ∫w² | ∫uw | ∫uw² |
| --- | ---: | ---: | ---: | ---: |
| Chamfer | 1/2 | 1/3 | 1/6 | 1/12 |
| Fillet | 1−π/4 | 5/3−π/2 | 5/6−π/4 | 19/12−π/2 |

The [native integrator](../../crates/solidgrad-core/src/seed/plate.rs)
combines the first two columns with Pc² and −πc³ for removed
volume. The other two columns use Pc³ and −πc⁴ for first moment
measured inward from the cap. Symmetry puts the removed section
on the stock centerline. Each cylindrical void is subtracted
independently. First-order dual numbers propagate the dimensions
and placement. The same section integrals cover expanding bore
rims with a positive quadratic coefficient.

## Evaluation

The [protocol](../kernel-targets.md#tangent-chains-around-drilled-caps)
was committed at `27da7e55`. After the 32 nominal builds passed,
the candidate `f2de5be8` was frozen for the 16 new histories from
seed 872431. These are now regression data. Each history has one
nominal build and six individual ±2% edits to hole radius, corner
radius and finish. At each state compare direct and retained
STEP against an independent CadQuery 2.8.0 construction and OCCT
mass integration. Check solid count, validity, analytic face counts,
straight rails, corner centers, arc radii and lengths, corner patch
areas, both bore circles and the mesh. The four picks of each nominal
chain yielded identical recorded geometry, mesh statistics and mass
under every edit.

| Metric | Development | Reserved |
| --- | ---: | ---: |
| Builds | 224/224 | 112/112 |
| STEP imports | 448/448 | 224/224 |
| Directional pairs | 384/384 | 192/192 |
| Maximum STEP volume error, relative | 4.45e−16 | 1.12e−15 |
| Maximum centroid discrepancy vs OCCT, mm | 1.14e−14 | 1.61e−14 |
| Maximum mesh volume error, relative | 6.41e−5 | 1.16e−4 |
| Maximum mesh slope error, relative | 0.835% | 0.841% |
| Maximum continuous volume slope error, scaled | 1.46e−14 | 1.37e−14 |
| Maximum mesh derivative discrepancy | 8.40e−10 | 1.43e−9 |
| Maximum mass derivative discrepancy | 2.36e−8 | 4.57e−8 |

At 48 segments test the three dimensions, X rotation, Y translation
and a mixed direction with steps 10⁻⁵ and 5×10⁻⁶. Check every fresh
and frozen mesh and its split normals, compare forward velocities and
reverse contractions, and check continuous volume and first moments
against edited OCCT solids. The derivative gate is 10⁻⁶. Mesh volume
slopes use the separate 1% discretization allowance. All captures used
analytical seeds without local probes.

The [clearance study](drilled-chain/web.json.gz) passed 112 decisions.
The [corner screen](drilled-chain/limit.json.gz) passed all 28.
Both cap choices retained 504 chamfer or 1124 fillet vertices at
remaining radii of 0.1, 0.01, 0.001, 10⁻⁵ and 10⁻⁷ mm. At the last
radius the smallest fillet triangle has area about 1.28×10⁻⁹ mm².
Both zero and negative remaining radii refused capture and export.
This tests double-precision geometry and closure. It establishes
neither well-conditioned gradients at collapse nor float32 fidelity.

## Independent seam and pose checks

A [further STEP check](drilled-chain/contacts.json.gz) compares
adjacent outward normals at three stations on every conical
generator shared with a flat bevel and on all four edges of
each torus patch. Across 48 histories, the largest Euclidean
normal difference was 9.56×10⁻¹⁵ over 1728 imported samples.
The separate OCCT constructions passed the same checks with
a maximum of 5.15×10⁻¹⁵. The sharp boundaries of a chamfer
are intentionally excluded from the tangency requirement.

An extra [yaw test](drilled-chain/yaw0.json.gz) exposed a
remaining derivative error in all eight programs, including
the older sharp-stock feature. Turning a plate around its drill
axis leaves the volume unchanged. The samples on the hole must
still rotate. The seed conversion used to infer this from the
last operation before placement, which was now a blend. It
discarded the drill's angular rate. At `723346e2` the preserved
coedges retain their Boolean phase. All eight [repeats](drilled-chain/yaw.json.gz)
passed. Peak discrepancy across 32 central pairs fell from
0.034774 to 9.89×10⁻¹⁰. A [separate regression](../../tests/test_drilled_edges.py)
checks every vertex against the cross product of angular velocity
and position. The main geometry and motion cohorts were repeated
after the repair. Seed 872431 had already been seen by then.

## CPU tests and scope

Rust passed 1196 tests with four ignored. Python passed 569
with 13 optional joined-bore checks and five GPU checks skipped.
The focused suite also passed all 12 tests after adding the
opposite-cap rejection. The older sharp cases retain their 240
builds and 480 derivative pairs. The paired-rim suite covers 576
builds, 896 derivative pairs and another 224 moving-selector checks.

The [CPU timing run](drilled-chain/time.json.gz) measured the
two original rounded controls with a 0.25 mm setback and 48
segments. After one first call per treatment, 12 repetitions
in shuffled order gave median times of 15.29 ms for a chamfer
and 17.33 ms for a fillet. These include capture with split
normals, a mesh volume gradient and retained STEP bytes.
The backward portions took 1.31 and 1.85 ms respectively.
Peak process RSS was 723712 KiB including the Python runtime
and a separate synthesis timing control. The previous version
refused both operations, so there is no successful baseline time.

The plate study uses a fixed operation order, known stock and
perpendicular through drilling. Combining an exterior finish and
a bore finish, treating both caps, handling arbitrary edge networks
and differentiating through a change of topology remain open.
This study does not compare performance against other kernels.

## Reproduction

Use [the prepared environment](../../README.md#cpu-quick-start).
The [manifest](drilled-chain/manifest.json) identifies binaries
and saved records. Headers report the Git revision at launch.
The first and final measurements span the two native commits.
Use the final drivers from `a6277f56` with the indicated extension.
The checker accepts uncompressed outputs and archived gzip records.

```bash
export RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
t=target/round87
mkdir -p "$t/reg/reg" "$t/final/reg"
maturin develop --release --locked --uv
sha256sum python/dcad/*.so
# Baseline extension at 9a6ea158
python scripts/probe_bore_rims.py "$t/base.json" --outside
# Candidate extension at f2de5be8
python scripts/probe_bore_rims.py "$t/outer.json" --outside
python scripts/probe_drilled_edges.py "$t/nom4.json" nominal --chain
python scripts/probe_drilled_edge_web.py "$t/web.json" --chain
python scripts/probe_drilled_edge_web.py "$t/limit.json" --corner
python scripts/probe_drilled_yaw.py "$t/yaw0.json"
cp "$t/outer.json" "$t/reg/outer.json"
gzip -dc docs/results/drilled-edges/base.json.gz > "$t/reg/base.json"
python scripts/probe_drilled_edge_web.py "$t/reg/web.json"
for dir in "$t" "$t/reg" "$t/final" "$t/final/reg"
do
    # Rebuild the extension at 723346e2 before entering the final directories
    options=()
    case "$dir" in "$t"|"$t/final") options=(--chain) ;; esac
    if [ "$dir" != "$t/final/reg" ]; then
        python scripts/probe_drilled_edges.py "$dir/geometry.json" geometry "${options[@]}"
        python scripts/probe_drilled_edges.py "$dir/reserved.json" geometry --reserved "${options[@]}"
    fi
    python scripts/probe_drilled_edges.py "$dir/motion.json" motion "${options[@]}"
    python scripts/probe_drilled_edges.py "$dir/rmotion.json" motion --reserved "${options[@]}"
done
# Final extension
python scripts/probe_drilled_yaw.py "$t/yaw.json"
python scripts/probe_drilled_contacts.py "$t/contacts.json"
python scripts/check_drilled_edges.py "$t" --chain
cargo test --release --locked --no-fail-fast -j 2
python -m pytest -q -rs tests
python -m pytest -q tests/test_drilled_edges.py
python scripts/time_drilled_edges.py "$t/time.json" --chain
python scripts/check_drilled_edges.py docs/results/drilled-chain --chain --regression
```

For the regression subdirectory, run the paired finish
[geometry, motion, moving selector and clearance commands](paired-finishes.md#reproduce)
in `target/round87/reg/reg`. Rebuild with `maturin develop --release --locked --uv`
at each native revision and start fresh Python processes.
