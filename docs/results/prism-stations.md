# Motion along a nearly straight sketch wall

The sliding corner checks improved from **36/147 to 147/147**.
They cover 972 signed edits on direct polygon extrusions. A separate
cap repair preserved index order and positive orientation on all
600 mesh checks. These are local [kernel targets](../kernel-targets.md#sliding-sketch-vertices).
A moving point on an exactly straight edge can leave the whole
solid unchanged. Its position may be useful to an indexed loss
even when the silhouette gives no information about that parameter.

## How the motion is recovered

The [previous build](prism-motion.md#lost-motion-on-nearly-straight-walls)
correctly moved the supporting planes. The intersection solve
discarded a dependent wall constraint, and the plane translation
seeds discarded in-plane motion. Both forward and reverse mode
could report a stationary point that moved one mm per mm on rebuild.

The [dcad capture](../../crates/solidgrad-core/src/diff.rs) now marks
a direct extrusion with only line segments in all loops. Translation,
ordinary or arbitrary-axis rotation, scaling and reflection preserve
the mark. The analytical path retains the velocity of each plane
origin. Where a numerical probe is required, the [seeding code](../../crates/solidgrad-core/src/seed/extrude.rs)
recovers the tangent component from the same two perturbed builds.
The retained and rebuilt captures have separate [tests](../../tests/test_sliding_stations.py).

A [station](../../crates/solidgrad-diff/src/prism.rs) is an
editable sketch point at one end of the extrusion. Use its coordinates
only on a marked plan with the expected vertex count, two incident
wall planes and one of the final two cap planes. The wall unit normals
must differ by at most the existing dependency tolerance of 1e-6.
The point must match exactly one wall origin within 1e-9 mm after
subtracting the cap displacement for the upper endpoint.

With wall origin A and cap origins B and T, the positions are A and
A + T − B. Differentiate these coordinates first and keep the plane
equations as consistency checks. The reverse pass makes the same
geometric decision with no active seeds. A load on the upper
point contributes to A and T and subtracts from B. The [Rust
test](../../crates/solidgrad-diff/tests/prism_stations.rs) checks
velocity 2, acceleration 6 and a combined pullback of 4 for
x(t) = 4 + 2t + 3t². It also checks the unmarked plan and a
conflicting wall velocity in both modes.

The new public `FrozenPlan::line_prism` flag defaults to false in low-level
plans. Only dcad enables it automatically for eligible programs.
Opting in requires this specific prism construction
and complete origin seeds, including explicit acceleration seeds
for the second-order calculation. The test does not establish
general second derivatives through dcad. Ambiguous matches,
very large coordinates, other plane parameterizations, curved
segments and Boolean outputs can still lack material correspondence.
The usual surface solver remains in place outside the verified case.

## Measurements

| Sliding cases | Previous | First fix | Both fixes | Worst velocity error after |
| --- | ---: | ---: | ---: | ---: |
| [11 offsets](prism-stations/slide.json) | [5](prism-motion/slide.json) | [11](prism-stations/initial/slide.json) | 11 | 1.20e-10 |
| [72 variants](prism-stations/stations.json) | [24](prism-motion/stations.json) | [72](prism-stations/initial/stations.json) | 72 | 2.46e-12 |
| [24 from 683729](prism-stations/confirmation.json) | [3](prism-stations/confirmation-before.json) | [23](prism-stations/initial/confirmation.json) | 24 | 2.06e-10 |
| [24 from 462113](prism-stations/additional.json) | [4](prism-stations/additional-before.json) | — | 24 | 1.16e-10 |
| [16 moving frames](prism-stations/frames.json) | [0](prism-stations/frames-before.json) | — | 16 | 7.11e-15 |

The [profile validator](../../scripts/validate_prism_stations.py)
uses rotated unit motion at the two endpoints and zero elsewhere.
The variants change scale, wall bend, shear, depth sign, loop
orientation and whether the point is in a hole. Seed 683729 was
reserved until the first fix at `0862329d`. Its layout failure
motivated the regression test and second seed at `92cc71b3`.
Seed 462113 was first run after the repair at `78659129`.
Both are now regression samples. The [offset normal checks](prism-stations/offsets.json)
repeat the 11 positions and add no cases to the count. Some input
geometries overlap across the different tests.

All final captures kept their layout under both signs of 1e-5
and 5e-6 in each active parameter's units. In the first four groups,
the worst deviation from explicit position motion was 3.93e-9 for
fresh or frozen central differences, 3.86e-11 for the projected
reverse pass and 2.36e-11 for forward versus reverse. The maximum
projected split-normal discrepancy was 2.72e-12. The [checker](../../scripts/check_prism_stations.py)
also bounds the projected reverse discrepancy against the differences
using the explicit reference and the triangle inequality.

The [additional frame tests](../../scripts/validate_station_frames.py)
are exploratory. They vary two consecutive sliding points, shear,
signed depth, sketch tilt, origin and rotation angle independently.
They exercise holes and outer edges with ordinary rotation, rotation
about an offset axis, reflection or nonuniform scaling. The explicit
coordinate map uses a complex step of 1e-20. Each of the four
endpoints has a separate load. Maximum velocity error fell from
0.913 to 7.11e-15. Maximum reverse error was 1.78e-15. Across 448
edits, velocity and projected normal errors against fresh and frozen
differences reached 5.88e-10 and 1.32e-11. None of the retained
captures in the five groups used a local probe or full fallback.

## Thin cap triangles

On case 17 of seed 683729 two negative edits changed the index
arrays. The [first cap measurements](prism-stations/initial/caps.json)
also include a retrospective run of the second sample. Case 1 of
462113 changed indices once and case 13 kept its indices while
all five ordinary meshes had a reversed triangle. All three index
changes preserved the oriented triangle sets up to cyclic permutation.
Index checks and geometric validity catch different failures.

Connecting the neighbors of an almost straight hole corner makes
a triangle whose signed area can change sign after f32 rounding.
The [small holed cap path](../../crates/solidgrad-tessellate/src/planar_cap.rs)
now excludes that diagonal when the middle point projects strictly
inside the chord and its distance to the chord is at most f32
epsilon times chord length. The ring must have more than three
vertices. This is a local rule for the existing directed front
with at most 64 total boundary vertices. Larger or incomplete
triangulations retain the fallback. Precision at arbitrary world
offsets and stable indices across larger edits remain open.

[After repair](prism-stations/caps.json) layouts passed 600/600
versus 597/600, including one unedited reference per profile.
The two ordinary mesh paths agreed and passed 600/600 versus
591/600. Minimum signed area improved from −2.75e-4 to +5.00e-6 mm².
The [native check](../../crates/solidgrad-core/examples/inspect_prism.rs)
also requires closure, positive volume and directed boundary coverage.

## Controls and limits

All [development](prism-stations/final/edits.json), [seed 921463](prism-stations/final/independent.json)
and [seed 134259](prism-stations/final/polygons.json) programs
passed. Across 72 programs this includes 3,096 signed edits and
144 valid Open CASCADE STEP imports before and after editing.
At seeding sizes 1e-4, 1e-6 and 1e-8, the worst absolute volume
gradient error was 3.41e-13 with zero probes or full fallbacks.
Both [direction](prism-stations/final/directions.json) and
[confirmation direction](prism-stations/final/confirmation-directions.json)
checks passed. The 3,816 ordinary mesh rows including the
[scaled cases](prism-stations/final/extra-native.json), the
[feature checks](prism-stations/final/features.json) and
[seed audit](prism-stations/final/feature-seeds.json) match
[round 31](prism-motion.md). The derivative study on the new
147 cases measures mesh motion. STEP checks here apply to the
earlier 72-program control set.

The [six three-bore reports](prism-stations/final/web.json)
reproduce all prior outcomes including 112 motion checks and
3,206/3,216 stable edits. [Ten index changes](prism-stations/final/switches.json)
at stock 15 remain. Each changes four oriented triangles at
Z = 0 while material positions match frozen replay to 3.56e-15 mm.
This separate base uses a projected Earcut sweep. The remaining
historical single and paired bore matrices were last run in round
31. No broad commercial comparison or GPU measurement was made.

## Cost

The [ordinary profile timings](prism-stations/paired.json) use
the same setup as [round 31](prism-motion.md#cost-on-the-three-measured-programs).
Three separate processes per build each make one initial and
five warm calls. The table shows the median of the warm medians
in ms for previous → final. Peak RSS including Python ranged from
654.8–655.3 MiB before to 656.5–658.2 MiB after.

| ID | STEP build | Capture | Replay | Normal replay | Velocity | Reverse |
| --- | --- | --- | --- | --- | --- | --- |
| 14 | 0.209 → 0.216 | 0.122 → 0.135 | 0.053 → 0.053 | 0.057 → 0.055 | 0.035 → 0.036 | 0.201 → 0.180 |
| 18 | 0.312 → 0.313 | 0.197 → 0.186 | 0.074 → 0.073 | 0.081 → 0.081 | 0.052 → 0.051 | 0.237 → 0.232 |
| 20 | 0.307 → 0.284 | 0.185 → 0.174 | 0.069 → 0.067 | 0.076 → 0.077 | 0.054 → 0.051 | 0.237 → 0.208 |

The separate [paired measurement](../../scripts/profile_polygon_caps.py)
alternates worker order for 12 batches per case. Derivative timing
excludes capture. Velocity and replay use parameter index 3, shear
Y for these controls and signed depth for the moving frames.
Reverse uses combined position and split normal loads from seed
237. The apparent 11% increase in capture time on control 14
was 2% in the paired medians with individual ratios 0.871–1.251.
Paired median velocity ratios were 1.046, 1.046 and 1.035.
Reverse ratios were 1.020, 1.062 and 0.997.

On [sliding frames](prism-stations/paired-stations.json), the
mirrored part 7 had the largest forward cost increase, 19.7 to
22.0 µs. Its median paired ratio was 1.148, with all 12 batches
slower. A [repeat](prism-stations/paired-stations-repeat.json)
gave 1.092. The reverse ratio varied from 0.923 to 1.143 across
those runs. The following ratios show the effect of [bending the
two points](prism-stations/paired-bent.json) by +0.1 and −0.1 mm
while preserving the same parameter count and transforms.

| Frame | Straight velocity, two runs | Bent velocity | Straight reverse, two runs | Bent reverse |
| --- | --- | --- | --- | --- |
| 0 | 1.089, 1.099 | 1.007 | 1.068, 1.083 | 1.002 |
| 7 | 1.148, 1.092 | 0.968 | 0.923, 1.143 | 0.975 |
| 14 | 1.037, 1.043 | 0.980 | 1.001, 1.082 | 0.948 |

This is consistent with extra work to assemble and check three
coordinate rows at each of the four affected endpoints. The bent
part uses ordinary transverse intersections. The original straight
part had incorrect motion. The added forward cost on these small
parts is a tradeoff for recovering that motion. The measurements
do not isolate instruction costs or establish a general speedup.

## Reproduction

The [suite record](prism-stations/suites.json) lists hashes,
revisions, failed controls and test skips. Rust passed 1,156 tests
with four ignored. Python passed 236 with five skips requiring
CUDA and nvdiffrast.
Linux x86-64, four AMD EPYC 9V74 vCPUs, Rust 1.100.1, Python
3.12.14, PyTorch 2.16.0 CPU, CadQuery 2.8.0 and cadquery-ocp
7.9.3.1.1. The loaded extension was `python/dcad/_dcad.abi3.so`,
with SHA-256 prefixes `aa56e56a` (baseline), `5ecb29e3`
(first fix) and `54de6016` (final). Reports record Git HEAD when
run. Archived extensions and native examples are identified by
hash even when run from a later checkout. Rebuild hashes can differ.

Use the scripts in this checkpoint with the prepared environment
and an empty results directory. For the recorded builds, save
the baseline package at `a32443f1` and first package at `0862329d`
before installing the next release. The following archive recipe
also works in a single checkout. Run timings without competing jobs.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/review-stations
d=$t/results
out=$d/final
mkdir -p "$out" "$d/initial"
for rev in a32443f1 0862329d; do
    dir="$t/$rev"
    mkdir -p "$dir/src" "$dir/wheels"
    git archive "$rev" Cargo.toml Cargo.lock pyproject.toml crates python README.md LICENSE NOTICE | tar -x -C "$dir/src"
    (cd "$dir/src" && maturin build --release --locked --compatibility linux -j 2 --out ../wheels)
    python -m zipfile -e "$dir"/wheels/*.whl "$dir/pkg"
done
(cd "$t/0862329d/src" && cargo build --release --locked -p dcad-core --example inspect_prism)
maturin develop --release --locked --uv
cargo build --release --locked -p dcad-core --example inspect_prism --example inspect_square_pair
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

Keep nonzero results from negative controls. The first three tests
failed on the old package at protocol `e2a9b361`. The fourth failed
on the first build after adding it at `92cc71b3`. Both randomized
samples and the frame study fail on the baseline. The first build
fails the confirmation and cap checks.

```bash
old=$PWD/$t/a32443f1/pkg
(
    export PYTHONPATH="$old"
    python -m pytest -q tests/test_sliding_stations.py -k 'not almost_straight'
    python scripts/probe_prism_slide.py "$t/slide.json"
    python scripts/validate_prism_stations.py "$t/stations.json"
    for name in confirmation additional; do
        python scripts/validate_prism_stations.py "$d/$name-before.json" "--$name"
    done
    python scripts/validate_station_frames.py "$d/frames-before.json"
    for i in 1 2 3; do
        python scripts/inspect_polygon_caps.py "$d/before-$i.json" --mode cost
    done
)
(
    export PYTHONPATH="$PWD/$t/0862329d/pkg"
    python -m pytest -q tests/test_sliding_stations.py
    python scripts/probe_prism_slide.py "$d/initial/slide.json"
    python scripts/validate_prism_stations.py "$d/initial/stations.json"
    python scripts/validate_prism_stations.py "$d/initial/confirmation.json" --confirmation
    python scripts/inspect_station_caps.py "$d/initial/caps.json" --binary "$t/0862329d/src/target/release/examples/inspect_prism"
)
python scripts/probe_prism_slide.py "$d/slide.json"
python scripts/validate_prism_stations.py "$d/stations.json"
for name in confirmation additional offsets; do
    python scripts/validate_prism_stations.py "$d/$name.json" "--$name"
done
python scripts/validate_station_frames.py "$d/frames.json"
python scripts/inspect_station_caps.py "$d/caps.json"
python scripts/validate_polygon_extrusion.py "$out/edits.json"
python scripts/validate_polygon_extrusion.py "$out/independent.json" --reserved
python scripts/validate_polygon_extrusion.py "$out/polygons.json" --confirmation
python scripts/validate_prism_directions.py "$out/directions.json"
python scripts/validate_prism_directions.py "$out/confirmation-directions.json" --confirmation
python scripts/probe_kernel_features.py "$out/features.json"
python scripts/probe_feature_seeds.py "$out/feature-seeds.json"
for name in dev reserved confirmation extra; do
    python scripts/inspect_polygon_caps.py "$out/$name-native.json" --mode "$name"
done
bash scripts/recheck_web_edits.sh "$t/web"
python scripts/verify_kernel_rechecks.py docs/results/prism-motion/web.json --compare "$t/web" --record "$out/web.json"
python scripts/inspect_divider_switches.py "$t/web/independent.json" "$out/switches.json"
for i in 1 2 3; do
    python scripts/inspect_polygon_caps.py "$d/after-$i.json" --mode cost
done
python scripts/profile_polygon_caps.py "$d/paired.json" "$old"
python scripts/profile_polygon_caps.py "$d/paired-stations.json" "$old" --stations
python scripts/profile_polygon_caps.py "$d/paired-stations-repeat.json" "$old" --stations
python scripts/profile_polygon_caps.py "$d/paired-bent.json" "$old" --bent
python scripts/check_prism_stations.py "$d"
```

To check only the committed evidence run
`python scripts/check_prism_stations.py docs/results/prism-stations`.
