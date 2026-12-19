# Rotated openings in ordinary single-precision meshes

At `97003ed4`, both native mesh assemblers pass all 56 published
cases and all 64 independent cases. The previous kernel returned
3,894 nonpositive roof triangles on these same inputs. The new
meshes return zero and retain the same shared boundary positions,
face owners, vertex counts and triangle counts.

This result covers one square or circular through cut on a rotated
bicubic height graph. It applies to `tessellate_solid` and
`tessellate_brep_with` using explicit segment counts. The
[differentiable path](opening-replay.md) keeps its frozen layout.
Use f64 for fitting at tight clearances. Casting the result to f32
can still invert triangles. It bypasses the ordinary mesh construction
tested here.

## What failed

A tiny gap on one side shrank the inset on all four sides of a
rectangle. On a rotated 60 mm part, rounding even made some of the
interior and outer vertices coincide. The circular grid had a second
problem. Matching row indices by fraction connected samples far
apart along the stock edge. A small transverse rounding error at
one end of a long triangle can change its projected sign. The
[location breakdown](opening-replay/locations.json) found no bad
triangles entirely in the grid interior. All original meshes had
paired directed edges, including the 34 with invalid roof triangles.

The [spacing trial](rotated-mesh/spacing.json) moved the outermost
private rows. This alone left 21 invalid square triangles and caused
14 circular cases to fall back to a coarser mesh. The circular roof
triangle count fell from 422,352 to 267,276. The trial failed the
preservation checks.

The [first triangulation](rotated-mesh/prototype.json) restored the
counts and passed 56/56. It searched all four square strips. Further
testing exposed an [off-center bore](rotated-mesh/off-center.json)
where the single sample on the narrowest ray moved halfway to the
rim. Its neighbors moved only half a radial step. This dent in the
row prevented the outer strip from connecting and triggered fallback.
At 24 segments the mesh had 1,014 vertices instead of 5,848.
The final rule restored the original counts at 24, 31, 48 and 96.

## Construction

For [rectangles](../../crates/vcad-kernel-tessellate/src/opening.rs)
the outermost grid rows use half the available gap on each side,
capped by the usual resolution-dependent padding. All interior
stations keep their original spacing. Only the tight rim strips need
a different choice of triangles. For [disks](../../crates/vcad-kernel-tessellate/src/trim_ring.rs)
the pad is capped at half the gap. Move the first ring inward by
the same fraction of each ray, half a radial step. Apply that fraction
even when the next interior station is absent.

Each strip has two ordered rows. Start with a bridge connecting their
first vertices. Each step advances exactly one row by one interval
and emits a triangle. Disallow a step if the triangle has nonpositive
signed area in the graph plane either before or after rounding the
vertices to f32. Among the remaining paths, choose one minimizing
the sum of squared 3D bridge lengths. A dynamic program stores one
row of costs and a predecessor bit at each pair of stations. For
rows of length m and n the time and storage scale as O(mn).
The approach follows the minimum-cost contour connection of
[Fuchs, Kedem and Uselton (1977)](https://doi.org/10.1145/359842.359846),
with the graph projection and rounding checks added here.

The structured mesher declines a strip if no admissible path exists.
The ordinary assembler can then try the general mesher. The tests
compare boundary and face data to detect changed layouts. This
method does not guarantee representability after arbitrarily large
translations or certify every fallback.

## Evidence

The [protocol](../kernel-targets.md#rotated-single-precision-opening-meshes)
and [generator](../../scripts/validate_rotated_mesh.py) were frozen
at `47222ad2`. The [native example](../../crates/dcad-core/examples/inspect_opening_mesh.rs)
calls each assembler and compares the two position and index buffers.
For each input, validation checks directed edge pairing, face coverage,
all shared stations, signed volume, triangle area and the number of
nonpositive projections. The comparison also requires unchanged
triangle ownership, all non-roof triangles and bitwise equal f32
coordinates on all vertices used outside the roof. The expected volume
comes from [integrating the polynomial height](../../scripts/validate_roof_cuts.py)
over the stock and subtracting the opening.

| Inputs | Previous passes | Final passes | Nonpositive roof triangles before → after | Roof triangles |
| --- | ---: | ---: | ---: | ---: |
| Published squares | 22/28 | 28/28 | 82 → 0 | 87,200 |
| Published disks | 0/28 | 28/28 | 2,430 → 0 | 422,352 |
| Independent squares | 32/32 | 32/32 | 0 → 0 | 103,778 |
| Independent disks | 0/32 | 32/32 | 1,382 → 0 | 482,688 |

The [published baseline](rotated-mesh/before.json) includes four
zero-area triangles. The [final run](rotated-mesh/dev.json) has none.
Seed 482193 was first evaluated after committing the candidate. The
[independent run](rotated-mesh/reserved.json) used 16 stock shapes,
four nearest sides, both cutters and 24 and 48 segments. Widths
were drawn from 8–60 mm and clearances from 1.1e-5–0.003 mm.
The [previous binary](rotated-mesh/reserved-before.json) was measured
again on those same inputs. No cases were excluded.

| Per-mesh metric | Published median / p95 / max | Independent median / p95 / max |
| --- | ---: | ---: |
| Relative volume error at 48 segments | 5.11e-5 / 6.93e-5 / 7.18e-5 | 2.12e-5 / 4.04e-5 / 4.94e-5 |
| Maximum private sample motion in mm | 0.104 / 1.47 / 2.27 | 0.120 / 1.74 / 2.23 |
| Maximum roof aspect ratio | 29,898 / 374,273 / 1,263,890 | 11,342 / 202,834 / 282,074 |

Interior sample motion measures the change in tessellation at a fixed
vertex index. All shared vertices stayed fixed. Aspect ratio is longest
edge divided by its corresponding altitude. The smallest signed
projected areas were 7.76e-10 and 3.50e-8 mm² respectively. These
high aspect ratios limit the usefulness of the meshes for simulation.

The [additional normal probe](../../scripts/probe_rotated_normals.py)
evaluated the analytic slope at every roof corner. The [results](rotated-mesh/normals.json)
show positive agreement for all 1,096,018 roof triangles, computing
cross products in both f32 and f64 from the same f32 positions.
The lowest corner cosines using f32 were 0.285 on published inputs
and 0.786 on independent inputs. The largest absolute height residual
was below 1.04e-6 mm. This is a winding check. It does not establish
accurate shading normals on the thinnest triangles.

## Regression coverage

All [49 historical reports](rotated-mesh/regressions.json) matched,
including replay on moving openings, gradient checks, previously
recorded refusals and edited STEP measurements. A second build of the
example during the workspace test run (SHA-256 prefix `b98efa6df81b`)
reproduced the 120 validation rows exactly. The full release suite
passed 1,144 Rust tests with four ignored and the existing unreachable
pattern warning in `seam_conformity.rs`. Python passed 145 tests with
five CUDA and nvdiffrast skips. GPU behavior remains unverified.

The [paired-cut probe](rotated-mesh/paired.json) also matched all
18 [previous outcomes](roof-clearance.md#a-second-opening). The four
plain-block pairs build. All eight graph pairs still receive explicit
refusals. The [Boolean recognizer](../../crates/vcad-kernel-booleans/src/roof.rs)
currently requires a six-face stock and the structured roof tessellators
expect one inner loop. The [next milestone](../kernel-targets.md#two-separated-square-through-cuts)
starts with two separated squares.

## CPU cost

The [prototype](rotated-mesh/prototype-cost.json) increased the
24-segment square B-rep assembly median by 13.8%. The search processed
all four rectangular strips, even those with ample clearance. The
final version limits it to tight sides and preserves the original
interior grid spacing.

The [final timings](rotated-mesh/cost.json) compare the two binaries
on the same 56 inputs. Each assembler runs once for warm-up and five
times for measurement on an existing B-rep. Each cell gives milliseconds
on `47222ad2` → `97003ed4`, using the median of 14 per-case medians.
Each case starts a process for each build. The driver alternates
which build runs first by case, so within each resolution the order
is fixed. Small differences can include process and ordering effects.

| Tool and segments | tessellate_solid | tessellate_brep_with |
| --- | ---: | ---: |
| Square 24 | 0.918 → 0.944 | 1.587 → 1.573 |
| Square 48 | 2.733 → 2.702 | 4.961 → 4.895 |
| Disk 24 | 9.448 → 9.550 | 14.675 → 14.661 |
| Disk 48 | 14.166 → 14.358 | 24.087 → 24.238 |

The largest measured increase was 2.9% for 24-segment square solid
assembly. No median exceeded the 10% investigation threshold in this
run. This test measures native meshing on CPU. It does not compare
end-to-end CAD performance or memory use.

## Reproduce

The host ran Linux x86-64 on an AMD EPYC 9V74 with four vCPUs, Rust
1.100.1, Python 3.12.14, CPU PyTorch 2.16.0, CadQuery 2.8.0 and
cadquery-ocp 7.9.3.1.1. The example SHA-256 prefixes were `7fbff87cafa7`
on `47222ad2` and `58122db00492` on the candidate. For the historical
checks the rebuilt `python/dcad/_dcad.abi3.so` had prefix `0899b03fa387`.
A report's revision is the checkout running the driver. Its executable
hash identifies the native build, including for the independent baseline
run from the candidate checkout.

Build the baseline in a separate checkout of `47222ad2` with
`cargo build --release --locked -p dcad-core --example inspect_opening_mesh`.
Set `BEFORE` to the absolute path of its
`target/release/examples/inspect_opening_mesh`. Use the current scripts
and example with the candidate kernel. Give the recheck script a new
output directory.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
d=target/rotated-review
mkdir -p "$d"
cargo build --release --locked -p dcad-core --example inspect_opening_mesh
maturin develop --release --locked --uv
python scripts/validate_rotated_mesh.py "$d/dev.json" --previous "$BEFORE"
python scripts/validate_rotated_mesh.py "$d/reserved.json" --previous "$BEFORE" --reserved
python scripts/probe_rotated_normals.py "$d/normals.json" "$d/dev.json" "$d/reserved.json"
python scripts/validate_rotated_mesh.py "$d/cost.json" --previous "$BEFORE" --timing
python scripts/check_rotated_reports.py "$d"
python scripts/probe_paired_openings.py "$d/paired.json"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
bash scripts/recheck_openings.sh "$d/verified"
python scripts/verify_kernel_rechecks.py docs/results/rotated-mesh/regressions.json --compare "$d/verified"
```

To obtain the two earlier results, replace `--previous` with
`--binary` in the first two validation commands and choose different
output files. Both exit nonzero after saving all rows.
[Trial sources](rotated-mesh/trials.json) include the base revisions
and patches for the discarded experiments. Apply a trial patch in
a scratch checkout of its base, rebuild the example, then use
`--details` on the spacing trial or the validation driver on the
prototype. For the off-center comparison run the example with
`--audit` and pass each recorded `case` object on standard input.
The vertex and triangle counts are the lengths of `vertices` and
`indices` divided by three. The off-center table labels the discarded
single-ray rule `candidate` and the final rule `uniform`.
