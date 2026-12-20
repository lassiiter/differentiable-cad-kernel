# Round 82 · Analytic finishes on one through bore

A point near either end of a drilled plate can now select an
equal-leg chamfer or constant fillet. The kernel builds a
single cone or torus and differentiates it natively. The
[prior release](bore-finishing/old.json.gz) refused every
requested finish. The [new build](bore-finishing/original.json.gz)
passes both unfinished controls and all eight original finishes.

## Coverage

The [protocol](../kernel-targets.md#exact-through-bore-finishing)
uses a 20 × 15 × 10 mm box with sharp corners or four 1.5 mm
vertical rounds. The development sample includes eight displaced
holes. The additional eight cases from seed 821097 stayed unseen
until the development gates passed at driver `57c971bb` with
native code `cd9cf765`. All three cohorts include a base and
separate ±2% edits to each radius or finish dimension, holding
the original near point fixed. Each STEP path gets a fresh
OCCT import. The derivative pairs are on the nominal builds.

| Cases | Builds | STEP imports | Directional pairs | Worst drill slope error | Worst finish slope error |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Original](bore-finishing/geometry.json.gz) | 40/40 | 80/80 | [48/48](bore-finishing/motion.json.gz) | 0.0672% | 0.5753% |
| [Displaced](bore-finishing/displaced.json.gz) | 40/40 | 80/80 | [48/48](bore-finishing/moved.json.gz) | 0.1028% | 0.5781% |
| [Reserved](bore-finishing/reserved.json.gz) | 40/40 | 80/80 | [48/48](bore-finishing/independent.json.gz) | 0.0955% | 0.5763% |

The [geometry checks](../../scripts/check_bore_geometry.py)
require one valid solid, the OCCT face inventory, complete
circumferences for the three circular boundaries and the
expected axis, transition location and dimensions. For a
fillet, the inner equator touches the hole and the axial
extremum touches the cap. Volume is checked against the
[analytic integral](helix-layout.md#finishing-a-bore-after-drilling).
Centroids are compared with an independently built CadQuery
2.8.0 solid. At these dimensions the largest relative STEP
volume error was 3.34 × 10⁻¹⁶ and the largest centroid
discrepancy was below 10⁻¹⁴ mm. Both applications use OCCT
for mass properties. These small differences describe this
test, without establishing a general tolerance.

At 48 segments all mesh volumes agreed within 0.00321%.
[Derivative checks](../../scripts/probe_bore_finish.py) cover
both unit directions and (0.6, −0.8), using 10⁻⁵ and
5 × 10⁻⁶ mm central steps. They check fresh and frozen mesh
identity, point velocities, random contractions of positions
and split normals, and forward versus reverse agreement. The
largest error in those checks was below 6.1 × 10⁻¹⁰. Seeding
used no local probes or whole-program fallback. A separate
[placement probe](bore-finishing/placement.json.gz) checks x,
y, plate height and an X rotation after finishing. All 32
directions preserved the layout at ±10⁻⁵ in mm or degrees,
with maximum absolute error below 3.3 × 10⁻¹⁰.

## Implementation and failure analysis

- [Selection and construction](../../crates/solidgrad-fillet/src/bore.rs)
  require a certified single through bore. Compare each circle
  with bounded exterior edges. Reject ties, loss of cylinder
  depth and contact with the outer boundary. Split the selected
  rail, leave the other cap untouched, then pair each half-edge
  with the new transition. Align the two meridian seams. In
  the [first prototype](bore-finishing/trial.json.gz) offset
  seams left a straight chord about 0.126 mm long on a radius
  2 mm rim even though STEP validity and mass checks passed.
  The circular length checks now catch this.
- [Native seeding](../../crates/solidgrad-core/src/seed/bore.rs)
  intersects the moving cylinder axis and cap. For radius r,
  setback c and outward cap normal n, the cone apex is the
  rim center displaced by −(r+c)n. The torus center moves by
  −cn and the radii are r+c and c. Differentiate these
  expressions and retain the prior surface seeds. A cap
  switch changes the frozen signature, even though both
  solids have the same face counts.
- In the [original](bore-finishing/motion2.json.gz) and
  [displaced](bore-finishing/motion2d.json.gz) intermediate
  builds all 48 chamfer direction pairs changed a mesh
  layout. The two rails project to equal angles up to
  roundoff. Matching their stations before choosing diagonals
  stabilizes the ordering. Fillet slope error reached 1.080%
  with 12 quarter-arc intervals. The new lower bound is 16
  on this transition.
- The [first density screen](bore-finishing/res.json.gz)
  found four open meshes at 128 and 256 segments. A cylinder
  acquired extra angular samples while the torus kept its
  coarse rail. The [shared sampler](../../crates/solidgrad-tessellate/src/edge_samples.rs)
  uses the larger radius for all three toroidal finish rings.
  The [retest](bore-finishing/density.json.gz) passes all
  32 checks from 12 to 256 segments. High-density derivative
  accuracy was outside this screen.
- Rust's public `Topology` record gains `bore_finish`.
  External struct literals must supply this field. New
  topologies default to `None`. Splitting a boundary clears
  the record. The earlier `rounded_bore` evidence remains
  reserved for intact, unfinished holes.

## Two separated through bores

The [order probe](../../scripts/probe_bore_history.py) puts
a radius 2 mm hole A at (8,7), a radius 1.5 mm hole B at
(15,7) and a 0.5 mm finish F on the upper rim of A.
[All twelve reference constructions](bore-finishing/history.json.gz)
succeed. For ABF and BAF dcad refuses all eight finishes.
For AFB all four direct STEP solids pass and the 48-segment
meshes close. Both chamfer slopes pass. Both fillet size
slopes miss by 1.0285%, consistent with the prior quarter-arc
sample count after a new Boolean clears the finish record.
Verify that cause independently. These are new development
cases. Bring them under the full test protocol before
expanding the supported domain.

[Exterior controls](bore-finishing/outer.json.gz) still have
two faceted blends and two refusals. This round makes no
claim for general tangent chains, oblique bores, other input
scales, arbitrary STEP imports or competing commercial kernels.

## Reproduction

Use the [manifest](bore-finishing/manifest.json) for revisions,
binary and file hashes. The native build used Rust 1.100.1,
Python 3.12.14 and CPU Torch 2.16.0. The exploratory scripts
and archive checker ship with this report. Rebuild from this
checkpoint to run them together. Earlier candidate records
identify local prototypes by binary hash, with no separate
Git commit. Keep seed 821097 as regression data from now on.

```bash
source /workspace/activate.sh
cd /workspace/differentiable-cad-kernel
export RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
t=target/check-finishing
mkdir -p "$t"
maturin develop --release --locked --uv
python scripts/check_bore_rims.py docs/results/bore-rims
python scripts/probe_bore_rims.py "$t/original.json"
python scripts/probe_bore_rims.py "$t/outer.json" --outside
python scripts/probe_bore_density.py "$t/density.json"
python scripts/check_bore_geometry.py "$t/geometry.json"
python scripts/check_bore_geometry.py "$t/displaced.json" --seed 811303
python scripts/probe_bore_finish.py "$t/motion.json"
python scripts/probe_bore_finish.py "$t/moved.json" --seed 811303
python scripts/check_bore_finish.py "$t" --development
python scripts/check_bore_geometry.py "$t/reserved.json" --seed 821097
python scripts/probe_bore_finish.py "$t/independent.json" --seed 821097
python scripts/probe_bore_history.py "$t/history.json"
python scripts/probe_bore_placement.py "$t/placement.json"
python scripts/check_bore_finish.py "$t"
python scripts/check_bore_finish.py docs/results/bore-finishing
python -m pytest -q tests/test_bore_rim_selection.py
python -m pytest -q -rs tests
cargo test --release --locked --no-fail-fast -j 2
python scripts/time_bore_finish.py "$t/time.json"
```

The [focused suite](bore-finishing/pytestfocus.log.gz) passed
all 32 checks, including ties, clearance limits, a neighboring
bore, cap switching and dense meshes. [Full Python](bore-finishing/python.log.gz)
passed 536 tests and skipped 13 optional joined-study checks
and five GPU tests. See the [paired audit](bore-finishing/audit.log.gz)
for denominators and worst errors.
[Rust](bore-finishing/rust.log.gz) passed 1,194 tests with
four ignored.

## CPU cost

[Twenty warm repeats](bore-finishing/time.json.gz) per case,
shuffled after one warmup call, ran after
the suites completed. Median forward includes drilling, optional
finishing, capture, and f64 positions and normals at 48 segments.
Reverse measures the mesh volume gradient alone. The unfinished
plate has one input parameter. The 0.25 mm finish adds a second.
Treat the numbers as workload costs for this machine.

| Stock | Finish | Vertices | Forward ms | Reverse ms |
| --- | --- | ---: | ---: | ---: |
| Sharp | None | 308 | 9.28 | 0.77 |
| Sharp | Chamfer | 408 | 10.87 | 1.24 |
| Sharp | Fillet | 1,908 | 15.32 | 2.80 |
| Rounded | None | 608 | 12.60 | 1.23 |
| Rounded | Chamfer | 708 | 14.19 | 1.76 |
| Rounded | Fillet | 2,208 | 18.65 | 3.30 |
