# One through-hole in rounded stock

Round 43 preserves the motion of a filleted box when an independent
cylindrical tool cuts through two planar caps. All 3,456 signed edits
passed on 48 programs. The smallest whole-box round now meets the
continuous slope budget at 48 segments. The [two-hole screen](#second-through-hole)
still fails on two of three stocks.

## Development cases and reserved tests

The [protocol](../kernel-targets.md#drilling-rounded-boxes) covers
one corner parallel to Z, four such edges and all twelve edges.
Repeat the [original cases](box-blends.md#drilling-after-rounding)
with a second rigid placement. The 18 development programs have
12 × 10 × 8 mm stock, a 1.5 mm bore at (6.2, 5) mm and fillet
radii 0.25, 1.25 and 2.5 mm. The 30 additional programs vary
dimensions, both radii, bore position and pose. Seed 814327 was
run after committing `ead54831` and is now regression data.

| Check | Previous development | Repaired development | Reserved |
|---|---:|---:|---:|
| Native STEP in OCCT | 36/36 | 36/36 | 60/60 |
| Independent OCCT builds | 36/36 | 36/36 | 60/60 |
| Native volume gradients | 36/36 | 36/36 | 60/60 |
| Within 1% at 24 | 12/18 | 12/18 | 20/30 |
| Within 1% at 48 | 16/18 | 18/18 | 30/30 |
| All motion checks per capture | 12/36 | 36/36 | 60/60 |
| Passing two-sided probes | 552/648 | 648/648 | 1,080/1,080 |
| Worst scaled fillet slope error at 48 | 1.0295% | 0.7760% | 0.7705% |
| Median largest scaled slope error per part at 48 | 0.311% | 0.230% | 0.383% |

The [original](drilled-rounds/static-before.json),
[repaired](drilled-rounds/static.json) and
[reserved](drilled-rounds/static-reserved.json) runs compare an
independent CadQuery fillet and cut and a native STEP reimport with
the analytic rounded stock after subtracting πb²z and its first
moment at (u, v, z/2). Transform the result into the requested pose.
Each export pair includes a 0.01 mm increase in bore radius. The
largest relative volume error in the two candidate runs across both
consumers was below 2e−14. Center, transformed local bounds, stock
vertices, circular rim centers, arc lengths and radii were within
2e−14 mm. Tangency normal and axis discrepancies were below 3e−14.
Bore seam azimuth is free. All solids retained the required planes,
cylinders, spherical patches, lines, arcs and contacts.

The continuous test uses relative volume error and absolute slope
error divided by max(1, |reference|). In the candidate runs the
largest fine volume, dimension slope and drill radius slope errors
were 0.135%, 0.055% and 0.210% respectively, rounded up. At 24 the
worst fillet slope error was 3.056%. All 16 misses were whole-box
rounds. Changing the stock tessellation resolution leaves the tool's
48-segment input unchanged.

## Failure mechanism and repair

On `7579faf0`, all [baseline meshes](drilled-rounds/motion-before.json)
were oriented and closed. Four parallel fillets lost cap indices
on 96 signed Y-size and bore-Y edits. With twelve rounds, 32
pitch or yaw edits missed the position tolerance, reaching
2.19e−7 mm. Another 32 pairs passed endpoint checks but missed the
derivative tolerance, with maximum error 0.04364. These are separate
failure modes. A stable signature alone cannot certify either one.

1. The Boolean reconstruction clears `rounded_box`. The staggered
   middle row reverted to aligned cylinder samples, and removing
   axial velocity and spin treated material coordinates as arbitrary
   surface parameters. [Frame recovery](../../crates/vcad-kernel-booleans/src/rounded_bore.rs)
   in `bfe17df5` verifies unchanged parameter frames and oriented
   outer rings up to cyclic shift. It requires one additional
   reversed cylinder paired to both hole loops on opposing planar
   walls, with rails on the cylinder, a seam and no extra cuts.
   Keep the tool independent and preserve spin, cylinder midpoint
   velocity, material UVs and staggered tessellation on the original
   blends. Half-edge or loop insertion clears the association.
   Three of the five [focused tests](../../tests/test_drilled_rounds.py)
   now passed. Both cap layout cases still failed.
2. A generic hole bridge can switch even when the vertex buffers
   agree. The [convex strip](../../crates/vcad-kernel-tessellate/src/convex_ring.rs)
   in `ead54831` walks both projected rings counterclockwise,
   merging their edge directions. Each outer edge connects to the
   inner support point and each inner edge to the outer support
   point, with the latter triangle wound oppositely along the hole.
   Resolve near-parallel ties outer first. A translation or uniform
   scaling of a ring leaves edge directions unchanged. This takes
   linear work, uses existing vertices and runs only on verified
   drilled stock. A failed convex turn or nonpositive signed
   triangle falls back to the previous triangulator. No intersection
   geometry changed.

The Rust five-parameter optimization test supplied hand-written
seeds that omitted axial motion of a blend parallel to an edited
side. Its first node test missed by 0.5 after restoring the
material row. For a side L the midpoint of [r, L−r] moves at
half rate. Adding that term to the fixture brought all five
errors below 1.3e−9 at the unchanged 1e−7 gate. An additional
Python test uses automatic seeds and fresh builds at 16 segments
on the same centered model, independently checking all three
dimension directions.

## Motion accuracy

The [development](drilled-rounds/motion.json) and
[reserved](drilled-rounds/motion-reserved.json) runs use float64,
24 and 48 segments and steps ±5e−6 and ±1e−6 mm or degrees. Test
three sides, fillet radius, bore radius and center, pitch and yaw,
holding translation fixed. Require analytical seeding without local
probes or full fallback. Compare fresh and frozen meshes, checking
signature, layout, oriented closure, normal alignment and orientation
after rounding positions to float32. Test each forward position
velocity against central differences and use separate fixed random
weights for reverse position and split-normal losses.

| Maximum discrepancy across 1,728 pairs | Fresh | Frozen |
|---|---:|---:|
| Forward position | 5.73e−9 | 6.39e−9 |
| Reverse position | 1.82e−10 | 2.18e−10 |
| Reverse normal | 1.15e−10 | 7.33e−11 |

Values rounded up. Position adjoint error stayed below 1.67e−16.
Largest fresh versus frozen position and normal discrepancies
were below 1.43e−14 mm and 2.19e−14 respectively. All tests keep
the fixed-topology and correspondence assumptions. They do not
cover a drill touching a blend, blind pockets, tilted cutters,
second derivatives or large optimization steps.

## Second through-hole

[Before](drilled-rounds/double-before.json) and
[after](drilled-rounds/double.json) the repair, the three
two-hole records match exactly, including failures. Use the same
stock with r = 1.25 mm, centers (4, 5) and (8, 5) mm, two
1 mm radii and the second placement. Each of the three nominal
STEP files reimported as a valid single solid with relative volume
error below 1.6e−14. Each fine mesh passed the 1% gate. Twelve
independent directions at both steps gave 144 signed edits.

| Fillets | Passing pairs | Layout changes | Position misses |
|---|---:|---:|---:|
| One | 24/24 | 0/48 | 0/48 |
| Four vertical | 20/24 | 8/48 | 0/48 |
| All | 6/24 | 23/48 | 4/48 |

Counts overlap. The second difference invalidates the single-tool
proof. The next study must preserve multiple tool frames and
triangulate a cap with two inner loops. This pilot checks STEP
validity and volume only. It supplies no general two-hole result.

## Size and timing

Release builds on a four-vCPU EPYC 9V74, Rust 1.100.1, Python
3.12.14, PyTorch 2.16.0 CPU and CadQuery 2.8.0. Use two Rayon
threads, one OpenMP and one OpenBLAS thread. Compare the same
18 development programs at 48 segments. Drop the first of six
trials per part, then take the median of the five remaining
times. Build and plan are components of the full capture.
Replay evaluates positions and normals for a fillet radius
decrease of 1e−6 mm. Reverse uses fixed random position and
normal weights. The staggered row costs one vertex and two
triangles per blend. Median mesh size grows from 529 to 533
vertices and 1,058 to 1,066 triangles.

[Previous](drilled-rounds/cost-before.json) and
[candidate](drilled-rounds/cost.json) results include a 15%
capture increase on program 15 and a 42% reverse increase on
program 7. Repeat all cases in reverse build order, running
the [candidate](drilled-rounds/repeat.json) first and the
[previous binary](drilled-rounds/repeat-before.json) second.
Each column gives medians over the 18 parts in milliseconds.

| Measure | Previous | Repaired | Previous repeat | Repaired repeat |
|---|---:|---:|---:|---:|
| Build | 10.616 | 9.357 | 9.175 | 10.064 |
| Plan | 1.841 | 1.602 | 1.773 | 1.677 |
| Capture | 12.781 | 11.642 | 11.067 | 11.818 |
| Replay | 21.172 | 20.715 | 19.084 | 21.048 |
| Reverse | 1.440 | 1.399 | 1.300 | 1.430 |

On repeat the capture and reverse increases on programs 15 and 7
fell to 0.18% and 1.52%. The initial candidate's five retained
observations spanned 9.23–40.24 ms and 1.39–4.57 ms respectively.
The largest increases in the repeat moved to other cases, reaching
23.5% for capture and 22.2% for reverse. No case exceeded 10%
in both runs for the same measure. Median paired capture ratios
were 0.884 and 1.044, replay 0.915 and 1.064, reverse 0.936
and 1.061. Construction accounts for most of the shift in full
capture. The order dependence and short runs leave a speed
comparison unresolved. These trials do not establish a memory
budget or measure cold compilation.

## Regression coverage

The [control runs](drilled-rounds/controls) include the original
nine drilled stocks and three motion probes, 18 initial blends,
selective and all-edge chamfers and fillets, plus 24 bore array
cases and ten refusal checks. The four undrilled edge families
passed 324 STEP imports and 11,664 signed edits.

The full release rerun passed 1,160 Rust tests with four ignored,
including successful five-parameter L-BFGS recovery among the
passes. Python passed 333 tests with five CUDA and nvdiffrast
skips. GPU behavior remains unverified.

## Reproduction

Run `python scripts/check_drilled_rounds.py docs/results/drilled-rounds`
to audit the archived case lists, geometry, slopes, motion, negative
controls, timings and binary identities. The [suite record](drilled-rounds/suites.json)
lists revisions, extension SHA-256 hashes and exclusions. The JSON
revision records the checkout at launch. The old binary used for the
second cut and repeat timing was loaded from a saved package under
the candidate checkout.

To regenerate, start with this checkpoint and an active environment.
Use separate clean output paths. The first three runs against the
previous kernel use the new scripts. Development static and motion
and both two-hole screens are expected to exit one. The candidate
kernel is unchanged since `ead54831`. Run the full suites at this
checkpoint to include the additional midpoint tests.

```bash
set -e
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
here=$PWD
d=$(mktemp -d)
q="$d/controls"
mkdir -p "$q" "$d/saved"
git worktree add --detach "$d/previous" 7579faf0
(
  cd "$d/previous"
  maturin develop --release --locked --uv
  cp -R python/dcad "$d/saved/"
  for mode in static motion; do
    python "$here/scripts/validate_drilled_rounds.py" "$d/$mode-before.json" --mode "$mode" || test $? = 1
  done
  python "$here/scripts/validate_drilled_rounds.py" "$d/cost-before.json" --mode cost
)
maturin develop --release --locked --uv
for mode in static motion; do
  python scripts/validate_drilled_rounds.py "$d/$mode.json" --mode "$mode"
  python scripts/validate_drilled_rounds.py "$d/$mode-reserved.json" --mode "$mode" --reserved
  for pair in "box_fillets round" "all_chamfers all" "selective_chamfers selective" "selective_fillets fillet"; do
    set -- $pair
    python "scripts/validate_$1.py" "$q/$2-$mode.json" --mode "$mode"
  done
done
python scripts/probe_drilled_fillets.py "$q/drilled.json"
python scripts/probe_drilled_motion.py "$q/motion.json"
python scripts/probe_box_blends.py "$q/blends.json"
python scripts/validate_bore_arrays.py "$q/arrays.json" --mode static
python scripts/validate_bore_arrays.py "$q/refusals.json" --mode controls
python scripts/probe_double_drilled_rounds.py "$d/double.json" || test $? = 1
PYTHONPATH="$d/saved" python scripts/probe_double_drilled_rounds.py "$d/double-before.json" || test $? = 1
python scripts/validate_drilled_rounds.py "$d/cost.json" --mode cost
python scripts/validate_drilled_rounds.py "$d/repeat.json" --mode cost
PYTHONPATH="$d/saved" python scripts/validate_drilled_rounds.py "$d/repeat-before.json" --mode cost
python scripts/check_drilled_rounds.py "$d"
CARGO_BUILD_JOBS=2 cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```
