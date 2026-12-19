# One opening from two overlapping bores

Round 47 builds two exposed cylinder walls on one shared wire per
cap. The [staged Rust constructor](../../crates/vcad-kernel-booleans/src/joined_bore.rs)
is available with `joined-bore-study`. It is separate from public
Boolean dispatch. **Exact capture and export still refuse the
overlap.** This prevents a solver from assuming it can reuse
the indices of a cap that changed connectivity.

The experiment uses all 116 programs from [the web study](bore-web.md)
in both drill orders. They cover plain, single-fillet, four-fillet
and fully rounded stock. The two randomized sets include unequal
radii, diagonal center lines and rigid placements. These are
development data. The [integrated protocol](../kernel-targets.md#a-joined-opening-from-two-overlapping-bores)
still reserves seed 364877.

| Check | Result |
| --- | ---: |
| Separated controls accepted by public exact mode | 112/112 |
| Nonmanifold tangencies explicitly refused | 8/8 |
| Overlaps refused by public exact mode | 112/112 |
| Overlaps constructed by the experiment | 112/112 |
| Experimental STEP imports passing geometry checks | 112/112 |
| Ordinary meshes passing closure, genus and mass across two resolutions | 224/224 |
| Local bore derivatives passing complex-step, extrapolated difference and adjoint checks | 672/672 |
| Fresh signed edits with consistent rail positions and normals | 2,688/2,688 |
| Fresh signed edits preserving ordinary mesh indices at both resolutions | 2,416/2,688 |
| Programs passing both ordinary two-sided differences and index checks | 32/112 |

## Boundary construction

The former splitter found wall generators analytically but intersected
the new circle with old **chords** on the cap. These two constructions
can disagree even when a shell looks closed. The [earlier trace](bore-web/trim.json)
reproduces on the starting build. Here the two circles define both
walls and both cap loops before any triangles are generated.

Start with one certified through-bore. Reuse the [finite cutter
checks](../../crates/vcad-kernel-booleans/src/roof/bore.rs) to
require a simple cylinder, parallel to the bore and spanning
both cap planes with clearance. Require both disks inside
every inward half-space of each convex outer rim. On a curved
corner the chord test can conservatively decline a valid cut.
For radii a, b and projected separation d, require |a−b| < d < a+b
with a 1e−8 mm margin. Reject a second prior hole or a blind cut.

On each wall point the seam toward the other center through the
discarded lens. For the first wall compute the hidden half-angle
using

```text
tan²(α/2) = (a+b−d)(d+b−a) / ((a+b+d)(d+a−b)).
```

Swap a and b for the opposite wall. Use the [constant area deficit
rule](bore-web.md#sampling-a-joined-opening) with 48 intervals
per half-arc. Require positive steps and sag below 0.001 mm.
The two endpoint evaluations must agree within 1e−9 mm before
sharing the vertex. Copy outer face cycles by vertex identity.
Each open strip traverses the lower arc backward and the upper
arc forward. Opposite half-edges pair by their endpoint IDs.
A junction has three incident faces but only one position.
The new topology carries no independent bore marker.

All [112 shells](joined-bores/static.json) have one shell, two
reversed cylinder patches, one hole per cap, reciprocal twins
and V−E+F−2 = 0. Each STEP file reimports as one valid solid.
A separate OCCT construction cuts the same stock in the same
order. Check both bodies against the lens volume, the first
moments of its two circular segments and the two generator
locations. Accumulate arc lengths and angles per cap and center
even if OCCT splits an arc at a seam. Sample both endpoints and
15 interior points on every edge against each incident support.

| Worst error | STEP reimport | Direct OCCT |
| --- | ---: | ---: |
| Relative volume | 6.67e−16 | 4.45e−16 |
| Center of mass, mm | 1.09e−14 | 7.38e−15 |
| Trim support, mm | 1.10e−14 | 6.00e−15 |
| Generator endpoints, mm | 4.99e−14 | 2.31e−12 |
| Summed exposed arc length, mm | 9.86e−14 | 4.61e−12 |
| Circle center or radius, mm | 6.22e−15 | 2.81e−15 |
| Exposed angle, radians | 9.69e−14 | 5.22e−12 |

The [initial experiment](joined-bores/first.json) failed 28 mass
checks on the single-fillet stock. I used the Rust `Near` selector,
which compares distances to **endpoints**. Three edges tie at a
corner. The test rounded an edge of length 12 mm, instead of the
intended 8 mm vertical edge. The measured volume difference equals
4 × (1−π/4) × 1.25² mm³. The Python program already resolves
the nearest segment in [program.rs](../../crates/dcad-core/src/program.rs).
The [corrected example](../../crates/vcad-kernel/examples/joined_bores.rs)
specifies its two endpoints. The [corrected control](joined-bores/guard.json)
and [repeat](joined-bores/geometry.json) keep all cases. The
[original control](joined-bores/before.json) retains the selection tie.

## Native material derivatives

At fixed cap height and axis, each station depends on both
radii and both in-plane centers. Differentiate the cosine law
for α, the two angular increments and the rotation of the line
of centers. A station moves with its center plus radial expansion
and tangential motion. Its inward normal rotates with the same
angle. In reverse, combine the position and normal adjoints
before applying the transpose of the angle derivative. Two
normals survive at each wall junction. No finite differences
are used by the constructor or either derivative operation.

The [native probe](../../scripts/validate_joined_motion.py)
evaluates all 97 stations per wall including both junctions.
Its independent reference uses arccos and cumulative angular
increments. Complex step uses 1e−20 with extended precision.
The other reference takes differences at h, h/2, h/4 and h/8,
then extrapolates with factors 4, 16 and 64. Long double has
63 explicit mantissa bits here. Ordinary h values are 5e−6 and
1e−6 scaled together to stay within one tenth of the overlap.

| Maximum absolute error | Position rate | Wall normal rate |
| --- | ---: | ---: |
| Complex step | 1.93e−9 | 2.28e−9 |
| Extended differences | 5.66e−9 | 7.08e−9 |
| Ordinary differences on reference | 0.39645 | 0.41093 |
| Ordinary differences on fresh native builds after pose | 0.39645 | 0.39646 |

Across [672 input directions](joined-bores/motion.json) the maximum
relative errors against complex step were below 8.84e−12 and
7.49e−12, normalized by each field's peak rate. The largest
position and normal rates reached 298.35 and 303.66. Contracting
both fields with deterministic weights gave a maximum adjoint
discrepancy below 1.07e−14 and a reverse error below 2.76e−10
against complex step. Applying the shoelace formula to the actual
rail stations times the stock height gave a worst scaled volume
slope error of 0.0955%. These are bore derivatives on the boundary.
Full mesh differentiation, stock dimensions, pose derivatives,
frozen replay, second derivatives and optimization remain open.

Both ordinary comparisons missed the absolute 1e−6 target on
608 of 1,344 two-sided probes. The square-root dependence of the
junctions on clearance makes the chosen steps inaccurate near
tangency. High-precision agreement supports the local derivative
but does not erase these failures.

## Fresh edits and the next repair

The [fresh probe](../../scripts/validate_joined_fresh.py)
rebuilds both cuts and reads the actual lower and upper loops
after rotation and translation. For [2,688 signed edits](joined-bores/fresh.json)
position error stayed below 6.62e−13 mm and normal error below
6.48e−13 against independent stations. Ordinary meshes had zero
open or overused edges at both resolutions, with maximum relative
volume errors below 0.168% and 0.040%. At the unedited bases we
also checked exact f32 position incidence in both directions,
2V triangles for V distinct positions, and positive split
orientation. Minimum face-wise corner cosines were 0.9831 and
0.9957. The welded export mesh retains just one normal per
position. All 224 welded meshes had a nonpositive corner cosine,
down to −0.06564. Use the per-face fields at sharp creases.

At each resolution 272 edits changed triangles. The [layout
probe](../../scripts/probe_joined_layout.py) repeated every one
and matched each edited vertex to its nearest old position.
All matched the original ID. The maximum displacement was below
0.000465 mm and the smallest distance to the second neighbor was
above 0.00268 mm. After allowing cyclic orientation-preserving
shifts and arbitrary triangle ordering, between two and 59
triangles were replaced per changed mesh. All changes were on
one cap (220 edits) or both (52 edits). See the [face IDs and
counts](joined-bores/layout.json).

| Ordinary derivative misses | Changed layout | Ordered programs |
| --- | --- | ---: |
| No | No | 32 |
| Yes | No | 42 |
| No | Yes | 12 |
| Yes | Yes | 26 |

On plain stock at g = −0.00001 mm, reduce the first radius by
0.000001 mm. Cap 4 replaces 39 triangles while retaining all
392 vertex indices. The [planar tessellator](../../crates/vcad-kernel-tessellate/src/lib.rs)
uses earcut for this nonconvex opening. A different bridge or
diagonal cannot be repaired by sorting. Next, use the junctions
as fixed boundaries for a cap partition and test visibility,
positive orientation and coverage before accepting its triangles.
Keep all original failures and the production refusal.


## Cost and reproduction

In the static run, with other builds active on the shared CPU,
the second exact cut returned its refusal in a median 26.0 µs
(range 17.8–76.7). The separate constructor took 108.9 µs
(79.8–530.6), and writing STEP took 1.36 ms (0.85–7.94).
These are single observations per overlapping program after
the first drill. They exclude STEP reimport, Python startup,
mesh generation and derivatives. Construction and refusal
have different outcomes. There is no speedup claim.

[Build hashes and suites](joined-bores/suites.json) distinguish
checkout HEAD at measurement time from the source committed
after testing. Build the initial control and experiment with
the example from `bd8701c0` and the Python validator from
`09e140da`. The intended-edge control and geometry repeat use
`8fd6dec0`. The station kernel and static checks use `06b27b0b`
and the motion driver from `8f0301d0`. The fresh reader is in
`6ada8682` and its vertex diagnostics are in `972e0cb5`.
The final reader repeats all four current validations. Its
[archive checker](../../scripts/check_joined_bores.py) compares
the reruns with the stored rows except elapsed times, binary
digests and revisions.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export CARGO_BUILD_JOBS=3
d=$(mktemp -d)
p=target/release/examples/joined_bores
cargo build --release --locked -p vcad-kernel --example joined_bores
python scripts/validate_joined_bores.py "$p" "$d/guard.json"
cargo build --release --locked -p vcad-kernel --example joined_bores --features joined-bore-study
cargo test --release --locked -p vcad-kernel --example joined_bores --features joined-bore-study
python scripts/validate_joined_bores.py "$p" "$d/static.json" --study
python scripts/validate_joined_motion.py "$p" "$d/motion.json"
python scripts/validate_joined_fresh.py "$p" "$d/fresh.json" || test $? = 1
python scripts/probe_joined_layout.py "$p" "$d/fresh.json" "$d/layout.json"
python scripts/check_joined_bores.py docs/results/joined-bores --rerun "$d"
```

The fresh run exits one on the recorded misses. The checker
requires the complete inputs and exact agreement with the
archived outcomes on this platform. Omit `--rerun` for a
standalone audit. Use a new output folder when changing binary
or input definitions.

```bash
maturin develop --release --locked --uv
sha256sum python/dcad/_dcad*.so
python -m pytest -q tests/test_bore_web.py
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

The opt-in example passed both Rust tests, including rotated
stock, reversed cutter, incomplete tools and adjoint checks.
The default build passed 1,165 Rust tests with four ignored
and 368 Python tests with five CUDA and nvdiffrast skips.
The 17 focused public bore tests passed. The Python extension
digest matches the previous checkpoint. Tests ran on an AMD
EPYC 9V74 with Python 3.12.14, Rust 1.100.1, CPU PyTorch
2.16.0 and CadQuery 2.8.0. No GPU, downstream reconstruction,
memory or proprietary-kernel comparison was made.
