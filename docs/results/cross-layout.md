# Editing a through-drill across a cap station

Round 64 tested native code `b3a94578` on `d99a86b7`. The original
[alignment gate](../kernel-targets.md#cap-alignment-on-a-transverse-drill)
now passes. The drill radius can cross the stock seam in either direction
with the same mesh layout. The maximum relative error in the derivative
of mesh volume against continuous volume fell from 0.510% to 0.300%
on the 60 previously accepted states. Thin walls remain a separate gap.

## Failure mechanism and change

A vertical cylinder of radius 5 mm and height 16 mm has a perpendicular
through-drill of radius 1.5 mm centered at height 8 mm. When its lateral
offset is ±1.5 mm, one extremum of the opening lands on a stock cap
station. The stock has 158 intervals on each circular rim. The drill
intersection uses 88 intervals per ring in this example. Mesh resolution
24 or 48 does not override the finer boundary grids.

The [baseline rerun](cross-layout/base.json.gz) reproduced two refusals
in 16 distinct signed edits. Both occurred at Y = +1.5 mm, tool direction
+X, with a decrease of 1e−6 or 5e−6 mm in drill radius. The angular
coordinate of the opening fell within the splitter's 1e−6 radian
margin at the start of the unwrapped stock. That seam is a coordinate
choice on a complete turn. Treating it as an edge of a bounded patch
could lose the split and trigger `WatertightnessSwap`.

1. The [pipeline](../../crates/vcad-kernel-booleans/src/pipeline/transverse.rs)
   tries the two closed cuts together on a copy of the simple stock.
   It accepts the pair only if the first produces the four expected
   regions and the second divides the remaining side into five. Otherwise
   the ordinary splitter receives the unchanged input. The tagged motion
   path still requires the original intersection vertices to survive sewing.
2. The [band splitter](../../crates/vcad-kernel-booleans/src/cyl_band.rs)
   moves the start of the unwrapped turn and selects existing cap vertices
   outside each extremum by at least one chord sag along the arc. For
   `n` intervals this is `1 − cos(π/n)` radians or about 0.000198 here.
   The requested radius, rim samples and shared cap edges are unchanged.
   The two opening patches are removed. Six stock wall regions remain
   alongside two caps and one drill face. At alignment, four stock
   partitions previously ran exactly along generators. All eight are
   now oblique. The original unspun fixture has six shared intersection
   arcs and eight curved partitions in STEP, with one straight drill seam.
   A [separate test](../../crates/vcad-kernel-step/src/reconstruct/transverse.rs)
   preserves straight generators when their ends actually coincide in angle.
3. The [tessellator](../../crates/vcad-kernel-tessellate/src/lib.rs)
   compared next angles on two rails. Two triangles swapped a diagonal
   when the last angle of the opening crossed a cap station. The candidate
   compares interval midpoints when either rail reaches its final interval
   on the verified transverse stock. Interior intervals retain endpoint
   order. The [tests](../../tests/test_cross_motion.py) check fresh and
   frozen positions and normals, forward velocities and rejection of a
   0.15 mm edit that changes the sample count.

## Alternatives

The diagnostic builds used a wider quarter-pitch setback. All were
uncommitted on `d99a86b7`. Their JSON records the parent and actual
extension hashes. Each ran the original radius driver. The same 1%
slope gate and absolute 1e−6 velocity gate applied throughout.

| Partition and diagonal rule | Passing radius stencils on built states | Worst relative volume slope error |
| --- | ---: | ---: |
| [Previous](cross-motion/slope.json.gz) | 104/120 | 0.510% |
| [Quarter pitch, endpoint order](cross-layout/first.json.gz) | 104/120 | 0.823% |
| [Quarter pitch, clipped-sector policy throughout](cross-layout/mid.json.gz) | 120/120 | 1.207% |
| [Quarter pitch, midpoint at close angles](cross-layout/near.json.gz) | 120/120 | 1.021% |
| [One sag, midpoint at rail end](cross-layout/slope.json.gz) | 120/120 | 0.300% |

The close-angle rule used one eighth of the smaller local interval.
Even using just the final interval with the wide setback gave a
1.001% error at Y = 3.49 mm in a focused check. At the same offset,
the smaller setback gave 0.290%. The steep part of the opening is
sensitive to how the stock triangles connect to the cap. A correct
derivative of a discrete mesh can still miss the solid reference.

## Construction and derivatives

The [16 signed edits](cross-layout/layout.json.gz) pass all 48 STEP
routes, up from 42/48. The [original programs](cross-layout/cases.json.gz)
retain 90/102 accepted STEP routes. Each accepted configuration produced
identical bytes through direct export and both retained handles. Four
0.0001 mm ligaments still refuse on all three routes, and four
coarse separated meshes still miss the 1% volume gate. All 34
independent OCCT cuts were valid and passed volume. Two thin
negative-offset references still missed the trim residual limit.

The [wider study](cross-layout/aligned.json.gz) crosses cap indices
0, 3, −4, 9, −11 and 19, counting from the stock seam. Rotate the
tool around the stock by 0°, 0°, 0°, 17°, −22° and 37°, respectively.
The drill spins 19° about its own axis except in the first group.
Set the lateral offset in the rotated frame to
`5 sin(2π index/158 − azimuth) ± 1.5` mm. Use both drill directions,
nominal radius and four signed edits. The first four of these 24
programs repeat the original aligned cases. Counts overlap.

- All 120 states passed independent OCCT construction and all 360
  dcad STEP imports passed. Each yielded one valid solid with two
  complete branches, shared edges of opposite sense and measured
  trim distances below 1e−6 mm. The largest sampled ring residual
  was 3.22e−10 mm. Maximum relative STEP volume error against
  integrated chord products was 2.84e−12, versus 5.00e−11 for
  the independent cuts. Maximum mesh error was 0.0204%.
- Both [radius](cross-layout/slope.json.gz) and expanded studies
  checked central steps of 5e−6 and 1e−6 mm at 24 and 48 segments,
  with one height segment. Each signed edit required matching
  signature and layout, positive orientation and closure on both
  fresh and replayed meshes. The worst position or normal replay
  discrepancy was 1.78e−15. No local probes or full fallbacks
  occurred in the built states.

| Measurement | Original built states | Expanded crossings |
| --- | ---: | ---: |
| Signed edits retaining layout | 240/240 | 192/192 |
| Central stencils passing | 120/120 | 96/96 |
| Velocity error, median / p95 / maximum | 3.06e−9 / 4.94e−7 / 4.94e−7 | 3.70e−9 / 1.41e−8 / 1.96e−8 |
| Largest position pullback error | 2.32e−9 | 1.33e−10 |
| Largest normal pullback error | 3.71e−10 | 9.28e−11 |
| Analytic fixed-angle velocity error | 5.27e−14 | 2.00e−14 |
| Largest relative mesh volume slope error | 0.300% | 0.178% |

Errors take the worse of fresh and frozen comparisons per stencil.
The p95 uses sorted index `floor(0.95 n)` starting at zero. The
original group includes 16 stationary controls. The four unbuilt
configurations account for 16 further stencils without derivatives.

A supplemental [scale check](cross-layout/scale.json.gz) multiplied
both cylinders, offsets and probe steps by 0.25, 0.5, 2 and 4 at
the stock seam. At 48 segments all 16 nominal retained STEP imports
and 32 position velocity stencils passed. Maximum velocity error
was 1.59e−8. Maximum relative mesh volume and slope errors were
0.0905% and 0.401%. This screen checks split-normal replay but
does not repeat the weighted normal pullback or export edited STEP.

The [development](cross-layout/development.json.gz) and previously
[reserved](cross-layout/reserved.json.gz) programs retained 512/512
combined checks and 64/64 STEP imports. The 172 blend and parallel
bore controls retained their prior acceptance and refusal behavior.
These are regression data. The new rules still have discrete
boundaries when partition anchors, angular sampling or diagonal
choice changes. The result is local to simple perpendicular drills.
General curved Boolean stability and comparative performance remain
unverified.

## Reproduction

Use this checkpoint for the complete set of drivers including
the supplemental scale check. The native source is unchanged
from `b3a94578`. The [manifest](cross-layout/suites.json) lists
the tested revision, loaded binary hash, package versions, suite
results and raw file hashes. Use a new output directory.
The alignment driver saves completed programs atomically and can
resume a partial run with the same revision and extension.

```sh
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
maturin develop --release --locked --uv
out=target/cross-layout
mkdir -p "$out"
python scripts/validate_cross_layout.py "$out/aligned.json"
python scripts/probe_cross_layout.py "$out/layout.json"
python scripts/probe_cross_scale.py "$out/scale.json"
python scripts/probe_cross_drill_motion.py "$out/slope.json"
python scripts/validate_cross_drill.py "$out/cases.json"
python scripts/validate_cross_motion.py "$out/development.json"
python scripts/validate_cross_motion.py "$out/reserved.json" --reserved
python scripts/validate_blend_contact.py "$out/blend.json" --mode static
python scripts/validate_blend_contact.py "$out/blend-reserved.json" --mode static --reserved
python scripts/validate_bore_web.py "$out/guard.json" --mode static
python scripts/validate_bore_web.py "$out/guard-reserved.json" --mode static --reserved
python scripts/validate_bore_web.py "$out/guard-confirm.json" --mode static --confirm
python scripts/check_cross_layout.py "$out"
python scripts/check_cross_layout.py docs/results/cross-layout
python scripts/check_cross_motion.py docs/results/cross-motion
python scripts/check_cross_drill.py docs/results/cross-drill
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/time_cross_motion.py "$out/time.json"
```

For the baseline, build `d99a86b7` in a separate checkout and
run `probe_cross_layout.py`. To reproduce the diagnostics in
a scratch copy of the candidate, replace the angular setback
with `half_pitch / 2`. This gives the [focused terminal-interval
check](cross-layout/end.json.gz) at 24 segments on the five logged
offsets, with tool direction +X, no spin and radius 1.5 mm.
This file holds the printed values only. For `first` restore the
tessellator from `d99a86b7`. For `mid` start with that same earlier
tessellator and enable `aligned_columns` on all tagged stock faces.
For `near` use the candidate tessellator and replace the terminal
interval check with the close-angle criterion above. Run
`probe_cross_drill_motion.py` for each full diagnostic.

## CPU checks and cost

Default release Rust passed 1,170 tests with four ignored.
The default Python suite reported 375 passed, 18 skipped in 46.92s.
The [suite record](cross-layout/suites.json) lists the optional
joined-bore and CUDA/nvdiffrast skips. No GPU checks ran.

The [CPU run](cross-layout/time.json) used the same four seven-input
programs and settings as [round 63](cross-motion.md#cpu-checks-and-cost).
Each program had one warmup followed by ten timed calls at 48
segments and one height segment. Reverse includes the gradient of
the sum of mean squared positions and mean split normals. The
measurements are separate runs on the shared CPU host.

| Operation | Previous median ms | Median ms | p95 ms | Max ms |
| --- | ---: | ---: | ---: | ---: |
| Forward with capture | 18.00 | 17.20 | 19.46 | 20.34 |
| Reverse | 1.80 | 1.84 | 2.04 | 2.05 |
| Retained STEP | 1.71 | 1.73 | 1.90 | 2.02 |

Peak process RSS of 724,060 KiB includes the Python runtime,
PyTorch and CAD libraries. The measurements do not isolate kernel
allocation or establish a speed advantage.
