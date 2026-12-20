# A clear drill near a rounded corner

Round 93 follows the [bounded corner protocol](../kernel-targets.md#a-clear-bore-near-a-rounded-corner)
at `de6ab031`. A clean hole at (3,3) in a 12 × 12 × 10 mm plate with
1.5 mm rounds and a 1.25 mm drill now preserves all four corner walls,
one complete bore, editable rim treatments and continuous moments.
All 72 histories passed. There is still a **wrong-volume risk** when
the bore crosses the [chord of the actual corner](#physical-corner-clearance).

## Two distinct failures

1. **Intersections outside a trim.** The original operation split one
   drill wall into three. Its extension met the supporting cylinder of
   the vertical round outside the quarter that belongs to the plate.
   The imported volume was correct but there were seven cylindrical
   faces instead of five. Continuous moments and finishing then failed.
   The [separation test](../../crates/vcad-kernel-booleans/src/bbox.rs)
   projects the bounded strip and finite tool onto the direction
   between the parallel axes. It includes arc endpoints, angular
   extrema and axial drift. Unknown angular ranges use the full
   radius. Only strict separation with a margin skips a face pair.
   That restored [36/36 placements](corner-trims/cert2.json.gz) from
   [32/36](corner-trims/base.json.gz), and [11/11 support offsets](corner-trims/threshold2.json.gz)
   from [9/11](corner-trims/base-threshold.json.gz).
2. **Open boundaries.** The [original](corner-trims/basecontact.json.gz)
   and [first candidate](corner-trims/contact1.json.gz) both returned
   12 open meshes in 18 approaches to the physical wall. STEP refused
   the unsewn edges. In exact Difference with a simple cylindrical
   cutter against tagged rounded or drilled stock, the [second candidate](../../crates/vcad-kernel-booleans/src/api.rs)
   checks for reciprocal twins and opposite endpoints. All 12 now
   [fail before capture or export](corner-trims/contact2.json.gz).
   This adds a Rust `ValidityError::OpenBoundary` variant. Callers
   matching every variant must cover it. Python raises `CadBuildError`.
   Paired edges alone cannot establish geometry or mesh validity.

## Verification

The [driver](../../scripts/validate_corner_trims.py) uses six diagonal
placements on a single-hole plate. It also reflects four holes about
the centerlines and selects each rim in both drilling orders. Cross
each case with top or bottom and a 0.35 mm chamfer or fillet.
Check nominal unfinished moments and volume derivatives independently.
With the rim treatment, rebuild at nominal dimensions and at ±2%
on each of bore radius, corner radius, location and treatment size.
Keep the initial selection point fixed. In a four-hole plate the radii
and margins are shared. Reverse drilling order matched across 144 edits.

Each edit compares the direct and captured STEP exports with an
independent Open CASCADE model, including face types, areas, full
circles, selected profile, volume, centroid and solid validity.
Require a closed oriented mesh with analytic seeding at 48 segments.
For n bores of radius r, stock radius R and treatment size c the volume
is 10[144 − (4−π)R² − nπr²] − πc²(2ra + cb), in mm³. The pair
(a,b) is (1/2,1/3) for a chamfer or (1−π/4,5/3−π/2) for a fillet.
Check its analytic slopes and the [motion gates](plate-finishes.md#shape-and-derivative-checks)
on all four dimensions, yaw, X shift and a mixed direction. Use
central steps 10⁻⁵ and 5 × 10⁻⁶. Compare positions, normals, speeds
and reverse contractions with fresh and frozen evaluations. Compare
contracted continuous moments with native and independent endpoints.

Only after [development passed](corner-trims/dev93.log.gz) did we
run the 16 new programs from seed 932119. These use oblique rays,
reflections, varied dimensions and rigid motions. The seed is now
regression data. Each directional pair includes both signs.

| Measure | Development | Reserved |
| --- | ---: | ---: |
| Programs | 56/56 | 16/16 |
| Finished edits | 504/504 | 144/144 |
| STEP reimports | 1,008/1,008 | 288/288 |
| Directional pairs | 784/784 | 224/224 |
| Largest relative STEP volume error | 6.67 × 10⁻¹⁶ | 6.67 × 10⁻¹⁶ |
| Largest centroid error in mm | 6.29 × 10⁻¹⁵ | 7.33 × 10⁻¹⁵ |
| Largest mesh slope error | 0.516% | 0.521% |
| Largest scaled continuous volume slope error | 2.46 × 10⁻¹⁵ | 1.00 × 10⁻¹⁴ |
| Largest motion residual | 5.64 × 10⁻¹⁰ | 6.82 × 10⁻¹⁰ |
| Largest moment residual | 1.02 × 10⁻⁷ | 8.82 × 10⁻⁸ |

The [mounting plate screen](corner-trims/mount.json.gz) now supports
24 of 48 histories, up from [12](pattern-rims.md#regular-hole-patterns).
One or two treatments work on the tested four-, six- and eight-hole
plates. The other 24 requests for three or more finishes still fail.
They receive no modeling credit.

## Physical corner clearance

For a plate with R = 3 and r = 1, the three straight wall clearances
0.1, 0.001 and 0.00001 mm and three crossings 0.01, 0.1 and 0.25 mm
import as valid solids with the expected volumes. The crossings lack
independent-hole moments. Tangency and the two smaller overlaps are
refused. All nine diagonal approaches to the arc are refused,
including the same three positive gaps. A rejection avoids returning
an open capture but loses a valid operation on each positive gap.

The [additional screen](corner-trims/chord.json.gz) holds all holes
at least 0.32 mm inside the arc. For the lower left corner the chord
lies on x + y = 3. Compute signed chord clearance as
(x + y − 3)/√2 − r. Vary this distance across zero at three angles.
Both the [baseline](corner-trims/chordbase.json.gz) and candidate
pass all 12 strictly positive chord clearances. In the other 15 cases
the candidate refuses 12 and returns **three inaccurate solids**.
At −0.001 mm, OCCT reports one valid imported solid with the expected
face counts but volume 1,322.766 instead of 1,331.327 mm³. The
capture is open and the moments API refuses it. The same three
errors occur on the baseline. Inspect the polygon containment test
in [split.rs](../../crates/vcad-kernel-booleans/src/split.rs) and
the sampling of shared cap and wall arcs. The [next protocol](../kernel-targets.md#a-drill-inside-the-arc-and-across-its-chord)
requires the intended material, placement and gradient on both sides
of this artificial boundary.

## Regression coverage and cost

The [regression audit](corner-trims/verify93.log.gz) repeats the
540 three-hole builds, 840 derivative pairs, 528 selection and
clearance decisions and 336 signed layout edits. The rounded
exterior chain contributes 336 builds, 576 derivative pairs and
112 web checks. The side study includes both straight clearance
screens, trimmed edges, 56 prior static cases and 34 parallel
bore cases. All six positive bore gaps pass the motion checks.
The remaining 28 are rejected by both capture and STEP.

[Rust](corner-trims/rust932.log.gz) passed 1,200 tests with four
ignored. Under concurrent load an [early Python run](corner-trims/earlypytest93.log.gz)
measured 27.75 ms against a 15 ms synthesis limit. The threshold
is unchanged. The [isolated suite](corner-trims/suite93.log.gz)
including the ten new tests passed 617 tests. Thirteen optional
joined-bore and five GPU tests were skipped.

The [CPU timing study](corner-trims/time.json.gz) ran separately
with two Rayon threads and one OpenMP and OpenBLAS thread. After
one first call per program, run eight shuffled repetitions. Measure
capture with normals, mesh volume and backward, and retained STEP
serialization in milliseconds. Total excludes compilation, continuous
moments, reimport and reference modeling.

| Holes | Order | Runs | Capture median | Backward incl. loss | STEP median | Total median | Total p95 |
| ---: | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | Forward | 192 | 14.63 | 2.84 | 0.63 | 18.16 | 22.07 |
| 4 | Forward | 128 | 72.99 | 4.36 | 1.42 | 78.69 | 94.18 |
| 4 | Reverse | 128 | 74.10 | 4.42 | 1.41 | 79.89 | 102.26 |

Peak process RSS was 706 MiB including Python and imports.
These small-part timings establish no comparison with other kernels.
The sweeps overlapped other jobs. Their times are unsuitable for
performance claims.

## Reproduction

Use the [versions, source revisions and file hashes](corner-trims/manifest.json).
Build `de6ab031` and `c853d2f0` separately using
`maturin develop --release --locked --uv`. Save each `dcad`
package with its extension and set B0 and B1 to the corresponding
parent directories. Use the drivers at `c18352cb` and native
code from `8bc42340`. The raw headers report HEAD at launch,
which can precede a source commit. Identify builds by the
extension hashes.

```bash
export RAYON_NUM_THREADS=2 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
t=target/corner-check
mkdir -p "$t"/{first,four,single,reflected,pattern,rounded,side}
maturin develop --release --locked --uv
PYTHONPATH="$B0" python scripts/probe_pattern_certification.py "$t/base.json"
PYTHONPATH="$B0" python scripts/probe_pattern_certification.py "$t/base-threshold.json" --threshold
PYTHONPATH="$B0" python scripts/probe_corner_contact.py "$t/basecontact.json"
PYTHONPATH="$B0" python scripts/probe_corner_contact.py "$t/chordbase.json" --chords
(
  export PYTHONPATH="$B1"
  python scripts/probe_pattern_certification.py "$t/cert1.json"
  python scripts/probe_pattern_certification.py "$t/threshold1.json" --threshold
  python scripts/probe_corner_contact.py "$t/contact1.json"
  python scripts/probe_mounting_plates.py "$t/mount1.json"
  for mode in geometry motion; do
    python scripts/validate_corner_trims.py "$t/first/$mode.json" "$mode"
    python scripts/validate_corner_trims.py "$t/four/$mode.json" "$mode" --four
  done
)
python scripts/probe_pattern_certification.py "$t/cert2.json"
python scripts/probe_pattern_certification.py "$t/threshold2.json" --threshold
python scripts/probe_corner_contact.py "$t/contact2.json"
python scripts/probe_corner_contact.py "$t/chord.json" --chords
python scripts/probe_mounting_plates.py "$t/mount.json"
for mode in geometry motion; do
  python scripts/validate_corner_trims.py "$t/single/$mode.json" "$mode"
  python scripts/validate_corner_trims.py "$t/reflected/$mode.json" "$mode" --four
done
python scripts/check_corner_trims.py "$t" --development
python scripts/validate_corner_trims.py "$t/single/reserved.json" geometry --reserved
python scripts/validate_corner_trims.py "$t/single/rmotion.json" motion --reserved
u="$t/pattern"
python scripts/validate_pattern_rims.py "$u/geometry.json" geometry
python scripts/validate_pattern_rims.py "$u/motion.json" motion
python scripts/validate_pattern_rims.py "$u/reserved.json" geometry --reserved
python scripts/validate_pattern_rims.py "$u/rmotion.json" motion --reserved
python scripts/probe_pattern_web.py "$u/web.json"
python scripts/probe_pattern_layout.py "$u/layout.json" --stride 4
u="$t/rounded"
python scripts/probe_drilled_edges.py "$u/geometry.json" geometry --chain
python scripts/probe_drilled_edges.py "$u/motion.json" motion --chain
python scripts/probe_drilled_edges.py "$u/reserved.json" geometry --reserved --chain
python scripts/probe_drilled_edges.py "$u/rmotion.json" motion --reserved --chain
python scripts/probe_drilled_edge_web.py "$u/web.json" --chain
u="$t/side"
python scripts/probe_rounded_clearance.py "$u/short.json"
python scripts/probe_rounded_clearance.py "$u/wide.json" --wide
python scripts/probe_rounded_trim_edges.py "$u/edges.json"
python scripts/validate_blend_contact.py "$u/static.json" --mode static
python scripts/validate_blend_contact.py "$u/static-reserved.json" --mode static --reserved
python scripts/probe_bore_web.py "$u/web.json"
cargo test --release --locked --no-fail-fast -j 2
python -m pytest -q -rs tests
python scripts/time_plate_finishes.py "$t/time.json" --corners
python scripts/check_corner_trims.py "$t"
python scripts/check_corner_trims.py docs/results/corner-trims
```
