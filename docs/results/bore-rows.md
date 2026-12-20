# Single-bore wall subdivision through zero lift

At kernel `a7707845`, a through bore keeps its requested height
segments as a flat bicubic roof starts to curve. On the two development
stocks the full check improved from **8/24 to 24/24**. All **144/144**
checks on 12 additional stocks passed. The old six-case single-bore
probe improved from 2/6 to 6/6. All 12 mixed cases still pass.

| Input | Stocks | Layout and generators | Replay directions | Ten-parameter motion | STEP imports |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Previous kernel](bore-rows/before.json) | 2 | 8/24 | 16/48 | 0/2 | 4/4 |
| [Development](bore-rows/dev.json) | 2 | 24/24 | 48/48 | 2/2 | 4/4 |
| [Independent](bore-rows/reserved.json) | 12 | 144/144 | 288/288 | 12/12 | 24/24 |

The [previous six-case control](mixed-openings/flat.json) and
[full development failure](bore-correspondence/flat-baseline.json)
were reproduced with kernel `3bc53da0`. The [new probe](bore-rows/flat.json)
also exercises the mixed cases. The [protocol](../../scripts/validate_bore_rows.py)
was committed at `ccf53215`. Seed 842639 was first run after the
candidate commit. These are now regression inputs.

## Why wall rows disappeared

The old cylinder sampler recognized the matching rails on flat stock.
A change of 1e-5 mm to a single lift could exceed the 1e-9 flatness
test, so the curved wall reverted to one height interval. With two
or four requested intervals this removed 384 or 1,152 vertices
respectively. Both ten-parameter motion checks stopped on the first
control direction because the fresh layout changed.

The [sampler](../../crates/solidgrad-tessellate/src/lib.rs) now
uses the same geometric fact for single and multiple openings. Each
edge around an inner loop on the marked graph must have a twin on the
current cylindrical wall's outer loop. The wall must also pass the
existing checks on chain sizes and station angles. Counting openings
could not establish which cylinder owned a trim. Increasing the
flatness threshold would have moved the transition to another lift.

For corresponding samples *a*, *b*, the ruling point at row *k* of
*N* is `(1 − k/N) a + (k/N) b`. The same weights apply to the
endpoint velocities. The existing ruling code computes both. The
general curved-cylinder fallback is unchanged. Each circular rim
here uses four 96-interval rational arcs. Each additional row
inserts 384 vertices and 768 triangles even when the roof curves.

| Circle segments | Height intervals | Vertices | Triangles |
| ---: | ---: | ---: | ---: |
| 24 | 1 | 2,116 | 4,232 |
| 24 | 2 | 2,500 | 5,000 |
| 24 | 4 | 3,268 | 6,536 |
| 48 | 1 | 5,764 | 11,528 |
| 48 | 2 | 6,148 | 12,296 |
| 48 | 4 | 6,916 | 13,832 |

## What the checks measure

For each resolution and row count, change one lift by ±1e-5 mm,
cycling controls by stock. A separate Cartesian calculation evaluates
the rational circle, the bicubic graph and the two rotations. Identify
all 384(N+1) distinct wall samples once on the flat stock. Keep those
indices for the curved roof. Compare positions and the active lift
velocity to this calculation, using a 1e-20 imaginary step for the
reference derivative. Require closure, positive signed volume,
consistent corner normals and exact signature, triangle and normal
index agreement. Compare fresh and frozen positions and split normals
in both directions. All four component error limits are 1e-7.

| Maximum component error | Development worst | Independent median | Independent worst |
| --- | ---: | ---: | ---: |
| Generator position (mm) | 5.33e-15 | 4.44e-15 | 5.33e-15 |
| Generator velocity | 1.10e-10 | 7.12e-11 | 1.37e-10 |
| Replay position (mm) | 7.11e-15 | 7.11e-15 | 1.07e-14 |
| Replay split normal | 2.64e-15 | 1.30e-15 | 2.92e-15 |

Generator summaries use one maximum over both states per test.
Replay summaries count directions. The smallest triangle area across
the fresh and replayed meshes exceeded 0.000163 mm².

At two height intervals the [single-cut checks](../../scripts/validate_roof_cuts.py)
also perturb every parameter at 24 segments using central differences
at 1e-5 and 5e-6 mm or degrees. Across 280 parameter and step pairs
the largest discrepancy was 1.35e-9 for vertex velocities, 1.25e-9
for frozen versus fresh differences and 1.46e-11 for the two reverse
projections against fresh or frozen differences. The limit was 1e-6.
The [native diagnostic](bore-rows/native.json) checked the flat and
both edited states at both resolutions. In all 84 runs the two
ordinary one-interval mesh paths agreed with paired directed edges.
The two-interval captures reported 28 analytical steps, eight Boolean
provenance steps, zero local probes and zero fallback parameters.
The [Rust tests](../../crates/solidgrad-core/src/program/bicubic.rs) also
exercise both ordinary paths at two and four intervals, including a
2 mm lift. The [Python tests](../../tests/test_bicubic_cuts.py) cover
posed replay and forward and reverse motion.

At 48 segments, compare the flat mesh to polynomial volume quadrature
and complex-step shape derivatives. Across all 14 stocks the worst
relative volume error was 5.77e-6 and the worst scaled shape error
was 9.60e-4, both below 1%. The largest absolute pose derivative
was 2.12e-14 mm³/degree. For STEP, repeat after increasing one lift
by 0.4 mm, shifting the bore left by 0.2 mm and increasing the radius
by 0.2 mm. All 28 Open CASCADE imports gave one valid solid, with
relative volume error below 1.34e-15 and center error below 4.36e-12 mm.
The STEP limits are 1e-6 relative and 1e-5 mm.

## Earlier reports

The [49 rechecks](bore-rows/regressions.json) include 35 reports
that match the earlier evaluated fields, allowing timing and run
metadata to vary. The other 14 are stored [in full](bore-rows/history/).
The [comparison](../../scripts/check_bore_row_history.py) uses the
[previous sources](bore-diagonals/regressions.json). It requires the
exact subdivision increment and rejects changes outside a short list
of floating-point fields with explicit limits. The new reports also
serve as exact references for future rechecks.

Of 388 rows in these 14 reports, 192 changed. All were curved
single-bore meshes. All 194 square rows, one flat bore and one
refusal at 0.000005 mm clearance remained identical. All 846
affected vertex counts increased by 384 and all 812 reported
triangle counts by 768. The same mesh can occur in several fields.

| Field | Largest absolute change |
| --- | ---: |
| Signed volume (mm³) | 4.55e-13 |
| Relative mesh volume error | 4.45e-16 |
| Volume gradient component | 2.28e-13 |
| Scaled or relative gradient error | 3.13e-15 |
| Absolute pose gradient | 2.51e-14 |
| Replay normal discrepancy | 1.50e-15 |
| Frozen normal difference error | 2.14e-10 |
| Reverse projection error, fresh or frozen | 1.01e-11 |

The extra wall samples change the number and weights of random
projection terms. The comparison also checks the original pass
and refusal outcomes, input data, STEP results and orientation.
The [18 stock and tool controls](bore-rows/paired.json) changed
only for the raised single bore relative to the [two-bore
study](two-bores/paired.json). Its mesh volume error was unchanged,
and no gradient component moved by more than 1e-13.

The other evaluated fields matched in the [axis-separated study](bore-rows/bores.json),
[mixed cases](bore-rows/mixed.json), [square pairs](bore-rows/squares.json)
and [120 rotated meshes](bore-rows/rotated.json). The 18 [narrow-gap
and diagonal reports](bore-rows/narrow.json) matched as well.
The strict checker still fails both orders of stock 4 in the
[previous confirmation](bore-diagonals/confirmation.json). The
same four signed radius edits switch layouts. The 312 local and
1,664 earlier reserved edits still pass.

The full release suite passed 1,149 Rust tests with four ignored,
and 184 Python tests with five skipped for unavailable CUDA and
nvdiffrast. The [manifest](bore-rows/regressions.json) includes
test names and skip reasons.

## CPU cost

Three fresh processes per build ran the [same profiler](../../scripts/profile_bore_rows.py)
on the second development stock. Compare its flat roof with lifts
of 1, −0.5, 1.8 and −1.2 mm. The order was previous then candidate
in runs one and three, reversed in run two. Use the median of the
three process medians in milliseconds, each after one warm-up and
five measured calls. Replay changes the third lift by 1e-5 mm.
Velocity covers that lift. Reverse includes positions and split
normals. Both derivative times exclude capture. The raw timings,
output hashes and memory measurements are in the
[study directory](bore-rows/).

Each time is previous → candidate. Counts describe the candidate.
All eight buffer hashes matched across builds for the six flat and
two one-interval curved cases. The hashes cover positions, normals,
their indices, both replay buffers, one velocity and a reverse
gradient. Peak process RSS including libraries was 683,060 KiB
before and 682,884 KiB after.

| Stock | Segments | Intervals | Vertices | Split normals | Build + STEP | Capture | Positions | Normals | Velocity | Reverse |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| flat | 24 | 1 | 2116 | 2992 | 2.72 → 3.08 | 17.01 → 17.64 | 3.03 → 3.14 | 10.84 → 11.11 | 6.89 → 6.99 | 25.19 → 25.15 |
| flat | 24 | 2 | 2500 | 3376 | 2.86 → 2.84 | 18.58 → 18.77 | 3.09 → 2.96 | 11.51 → 12.24 | 7.58 → 7.38 | 24.46 → 25.67 |
| flat | 24 | 4 | 3268 | 4144 | 2.74 → 3.08 | 19.71 → 21.59 | 3.15 → 3.38 | 11.34 → 13.31 | 7.31 → 7.49 | 24.53 → 26.40 |
| flat | 48 | 1 | 5764 | 6736 | 2.76 → 2.84 | 42.90 → 44.97 | 6.15 → 6.28 | 32.19 → 33.61 | 14.40 → 14.74 | 52.82 → 54.38 |
| flat | 48 | 2 | 6148 | 7120 | 2.83 → 2.85 | 43.80 → 45.97 | 6.37 → 6.22 | 32.41 → 32.92 | 14.59 → 14.25 | 53.39 → 53.63 |
| flat | 48 | 4 | 6916 | 7888 | 2.80 → 2.88 | 46.70 → 46.93 | 6.36 → 6.62 | 33.17 → 32.17 | 15.13 → 14.48 | 54.26 → 54.61 |
| curved | 24 | 1 | 2116 | 2992 | 2.97 → 2.91 | 25.33 → 24.42 | 3.68 → 3.84 | 18.01 → 17.79 | 8.71 → 8.79 | 34.33 → 34.21 |
| curved | 24 | 2 | 2500 | 3376 | 2.75 → 2.97 | 24.36 → 25.85 | 3.76 → 3.86 | 18.19 → 17.58 | 8.87 → 8.55 | 34.25 → 34.40 |
| curved | 24 | 4 | 3268 | 4144 | 2.84 → 3.08 | 24.21 → 26.88 | 3.61 → 4.00 | 17.67 → 19.52 | 9.04 → 9.01 | 35.56 → 38.05 |
| curved | 48 | 1 | 5764 | 6736 | 2.81 → 2.85 | 63.04 → 66.08 | 8.30 → 7.66 | 52.01 → 52.77 | 15.71 → 17.05 | 74.35 → 75.10 |
| curved | 48 | 2 | 6148 | 7120 | 2.97 → 3.02 | 65.20 → 64.48 | 8.05 → 7.71 | 50.50 → 51.91 | 16.21 → 16.18 | 71.92 → 75.90 |
| curved | 48 | 4 | 6916 | 7888 | 2.94 → 2.89 | 61.56 → 64.75 | 7.57 → 7.84 | 48.64 → 53.09 | 15.27 → 16.68 | 77.44 → 80.46 |

Four curved cases now compute extra rows. At 24 segments and four
intervals, capture took 11.1% longer, position replay 10.7% longer
and normal replay 10.5% longer for the 54% larger vertex buffer.
At 48 segments and four intervals, the increases were 5.2%, 3.6%
and 9.1% respectively for 20% more vertices.

Across the 48 matched stage medians the median candidate to previous
ratio was 1.019. Three increases exceeded 10%, all on flat stock at
24 segments. Build and STEP rose by 13.1% and 12.2% at one and four
intervals. Normal replay rose by 17.4% at four intervals. Neither
the STEP exporter nor the normal replay routine calls the new
topology check during these timed operations.

The [follow-up](bore-rows/paired-timing.json) alternated which build
ran first for six batches on each affected stock, checking all
eight hashes every time. The increases did not repeat. Build and
STEP medians were 2.87 → 2.84 ms and 2.98 → 2.91 ms. Normal replay
was 11.78 → 11.52 ms, with paired ratios from 0.931 to 1.061.
These runs show variability on the shared CPU. They do not establish
a speedup or comparisons with other kernels.

## A separate radius boundary

The [new development probe](../../scripts/probe_bore_cost_boundary.py)
measures a different problem on two-bore stock. The
[baseline](bore-rows/boundary.json) retains every failure. The
layout search in [opening.rs](../../crates/solidgrad-tessellate/src/opening.rs)
rounds centers and radii before computing the cost of each strip
between the bores. Changing one rounded radius can change the best
path and the triangulation of a nonplanar roof. The true solid
varies smoothly. A central difference across this change includes
the jump in mesh volume divided by the step width.

Use the larger bore on stock 4 of seed 934817 and the smaller
one on the two ±45° transition stocks. Set the tested radius to
132.5/64 or 38.5/64 mm respectively and add offsets of 0, ±2e-6
and ±2e-5 mm. Test both orders, original and zero rotations and
uniform scales of 0.5, 1 and 2. Scale both radii, the entire
stock, cutters, offsets and the two difference steps together.
Differentiate the integrated volume at unit scale by complex
step and multiply by scale squared. Compare against the native
volume gradient, fresh central differences and frozen differences
at 24 segments. Each case includes four signed edits.

| Radius | Complete cases | Matching edits | Worst native error | Worst fresh difference error | Worst frozen difference error |
| --- | ---: | ---: | ---: | ---: | ---: |
| Large | 24/60 | 168/240 | 0.1293% | 0.1293% | 0.1293% |
| Small, +45° | 24/60 | 168/240 | 0.0603% | 11.331% | 0.0603% |
| Small, −45° | 24/60 | 168/240 | 0.0603% | 11.331% | 0.0603% |

Errors in this table are relative to the integrated solid derivative.
All 720 fresh and frozen pairs were valid with matching topology
signatures. **Only 72/180 cases passed.** The 216 index changes
all occurred in the three central offset groups. At fixed cutting
order and offset the index hashes agreed across scales and poses.
Each of the 36 sequences exhibited two layouts across its offsets.

On the smaller radius, 144 of 240 fresh central differences failed
the 1% solid reference test. The largest volume jump relative to
frozen evaluation was 0.000312 mm³ at 2× scale. The worst discrepancy
between a frozen difference and the native derivative across all 360
comparisons was 1.21e-9 times the absolute reference derivative.
The native derivative remains useful locally. Optimizers that
retessellate every iterate can see a different objective at these
boundaries. Keep seed 627841 unused until a new candidate is
committed. The next step is to compare unrounded projected costs
with a consistent rule for ties and retain the visibility and
orientation checks.
## Reproduce

Use this checkpoint's scripts with release kernel `a7707845`.
The runs used four AMD EPYC 9V74 vCPUs, Linux x86-64, Rust 1.100.1,
Python 3.12.14, CPU PyTorch 2.16.0, CadQuery 2.8.0 and cadquery-ocp
7.9.3.1.1. The loaded `python/dcad/_dcad.abi3.so` had SHA-256
prefix `4b09ee8bf94a` before and `ed5a8c7fbd4c` after. The original
baseline run preserved the installed release package at the start
of the study. To reconstruct it, use a separate wheel as below.
The native binary has its own hash. Headers record the source
checkout at run time. In particular, the two binaries can differ
when the scripts are the same.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=$PWD
d=target/review-rows
p=docs/results/bore-rows
mkdir -p "$d"/{old,rotated}
git archive 3bc53da0 Cargo.lock Cargo.toml crates python pyproject.toml LICENSE README.md | tar -x -C "$d/old"
(cd "$d/old" && maturin build --release --locked --compatibility linux --out "$root/$d/wheels")
python -m zipfile -e "$d"/wheels/*.whl "$d/oldpkg"
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_square_pair --example inspect_opening_mesh
PYTHONPATH="$root/$d/oldpkg" python scripts/probe_flat_bore.py "$d/flat-before.json"
PYTHONPATH="$root/$d/oldpkg" python scripts/validate_bore_rows.py "$d/before.json"
```

The last command should report eight passes and exit nonzero.
Use a new output directory on each run. The commands below group
the same independent checks that ran concurrently on the candidate.

```bash
python scripts/probe_flat_bore.py "$d/flat.json"
python scripts/validate_bore_rows.py "$d/dev.json"
python scripts/validate_bore_rows.py "$d/reserved.json" --reserved
python scripts/check_bore_rows.py "$d" --probe target/release/examples/inspect_square_pair
python scripts/check_bore_rows.py "$p"
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
bash scripts/recheck_openings.sh "$d/verified"
python scripts/check_bore_row_history.py "$p/history"
bash scripts/recheck_bores.sh "$d/bores"
bash scripts/recheck_paired.sh "$d/mixed"
python scripts/verify_kernel_rechecks.py "$p/squares.json" --compare "$d/mixed/squares"
```

Set `BEFORE` to the diagnostic built at `47222ad2` as in the
[rotation study](rotated-mesh.md#reproduce). The strict
confirmation command still exits nonzero on stock 4. Check the
specific failures and compare the complete reports.

```bash
python scripts/validate_rotated_mesh.py "$d/rotated/dev.json" --previous "$BEFORE"
python scripts/validate_rotated_mesh.py "$d/rotated/reserved.json" --reserved --previous "$BEFORE"
python scripts/probe_rotated_normals.py "$d/rotated/normals.json" "$d/rotated/dev.json" "$d/rotated/reserved.json"
bash scripts/recheck_bore_correspondence.sh "$d/narrow" --confirmation
for group in bores mixed rotated narrow
do
    python scripts/verify_kernel_rechecks.py "$p/$group.json" --compare "$d/$group"
done
python scripts/probe_bore_cost_boundary.py "$d/boundary.json"
```

The final radius probe is a failing development baseline. Run
timings with no other study jobs active.

```bash
for i in 1 2 3
do
    if test "$i" = 2; then python scripts/profile_bore_rows.py "$d/cost-$i.json"; fi
    PYTHONPATH="$root/$d/oldpkg" python scripts/profile_bore_rows.py "$d/baseline-$i.json" --kernel-revision "$(git rev-parse 3bc53da0)"
    if test "$i" != 2; then python scripts/profile_bore_rows.py "$d/cost-$i.json"; fi
done
```

The [paired recheck](../../scripts/recheck_bore_row_cost.py) automatically
selects matched configurations where any stage's median changes by
more than 10% in either direction. Selection may vary with timing.
Use the reports from the same builds as the installed packages.

```bash
python scripts/recheck_bore_row_cost.py "$d" "$d/oldpkg" "$d/paired-timing.json"
```
