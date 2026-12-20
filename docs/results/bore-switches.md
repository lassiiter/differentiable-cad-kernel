# Why small center edits can flip a diagonal

The new [optional layout check](#protecting-an-indexed-loss)
kept all 115 observed changes and 12 new changes out of a trial
loss. It accepted shorter steps on all 127 and took every stable
proposal at full length. Fresh tessellation itself is unchanged.
Nine attempted replacements for the triangle cost regressed
earlier motion checks.

## Reproduction and scope

The [previous study](bore-costs.md) measured 40 layout changes on
stock 7 of seed 627841. Both cutting orders failed. Start with
kernel `07587a11` at checkpoint `1052d56e`. The
[protocol](../kernel-targets.md#fresh-tessellation-and-local-motion)
retains all 102 earlier ordered motion cases, 180 radius tests,
native probes, quality comparisons, STEP checks and prior regression
suites. Protocol commit `e01dd3ae` added the
[screen](../../scripts/probe_bore_switches.py) and reserved 16 new
stocks under seed 375219.

The [development baseline](bore-switches/baseline.json) varies the
gap, radii, stock height, control heights and pose on 256 extra
stocks from seeds 704000 through 704015. It uses ±45° separation
and one cutting order per stock. At 24 segments, update each of the
four center coordinates and both radii by ±1e-5 mm. Compare fresh
index buffers for positions and normals. Of 3,072 edits, 75 changed
both buffers across nine stocks. Separately, take the first 128
stocks and vary the absolute angle uniformly from 32° to 58°,
retaining the original sign, radii, central midpoint and gap.
The [oblique baseline](bore-switches/oblique-baseline.json)
had 58 changes across 14 stocks in 1,536 edits. The two screens
share stock parameters. Neither includes the full replay,
differentiation and export checks of the motion evaluation.

## Measuring competing triangulations

The [diagnostic](../../scripts/diagnose_bore_switches.py) reproduces
the 75 changes at ±45° and the 40 changes on the earlier stock 7.
It matches vertices to the 1,536 analytical rim stations at the
original parameters, holds that assignment fixed and checks the
edited positions. For each changed triangle the two vertices on
the same circle must form a single chord. Evaluate the old and new
triangles on **both** sides of the edit, using the original rational
stations in the unrotated stock plane. For chord length *l*, radius
*r*, signed altitude *h* relative to the oriented cap and gap *g*,
the clearance margin is `h + l²/(8r) − g`. For edge vectors *a* and
*b* from one vertex the cost is

```text
(a·a + b·b − a·b) / |a × b| = √3 / Q
```

Here Q is the [mean ratio](bore-costs.md#a-cost-for-the-triangles-themselves).
Sum only over changed triangles. [All 115](bore-switches/crossings.json)
edits reversed the cost ordering. Both choices were positively
oriented and met the stronger clearance criterion before and after.
For these observed flips it is the quality objective that changes
the decision. No visibility relaxation is justified.

| Edits | Changed triangles per edit | Minimum area (mm²) | Minimum clearance margin (mm) | Largest absolute relative cost difference |
| --- | --- | ---: | ---: | ---: |
| 75 development | 8 × 2, 56 × 4, 11 × 8 | 7.53e-6 | 0.00115 | 0.150% |
| 40 stock 7 | 32 × 4, 8 × 8 | 8.37e-4 | 0.184 | 0.00101% |

For example, moving the first X coordinate of stock 7 by +1e-5 mm
changes a diagonal on each cap. On the base, the old pair costs
35.740550 and the competing pair costs 35.740596. After the edit
the respective costs are 35.739574 and 35.739383. The shorter
altitude still exceeds the clearance threshold by over 0.18 mm.
A [reproducer](bore-switches/reproducer.patch) keeps the
centers and radii, removes the rotations and uses equal control
heights. Both orders failed on the original extension.

## Comparing nine alternatives

Keep the [visibility and orientation checks](bore-diagonals.md#clearance-measured-against-the-curved-rim)
on physical points in every trial. Only the relative costs change.
For each version, compare both wider screens with the baseline.
Also run the same 12-edit screen on each of the four earlier seeds.
Each of these contributes 192 edits using one cutting order per
stock. These are early rejection tests. Even one switch on the
three earlier motion sets rules out the stricter motion gate.
Keep the special development set 74109 as an additional check.

The first four trials retain the actual projected positions.
Minimizing a sum of powers of 1/Q penalizes thin triangles more
heavily as the exponent increases. The aspect ratio trial instead
uses the longest edge divided by the shortest altitude. Higher
powers increase the range of the costs. An expensive shared part
of two paths can dominate the relative comparison at their ends.
The trend in switches is not monotone.

The remaining trials change the relative projected positions for
scoring. Each moves the rims equally in opposite directions, with
fixed stock corners. Let *p* be π divided by twice the station count
per quarter, *r* the smaller radius and *R* the sum of the radii.

- **Gap** replaces *g* by hypot(*g*, *rp*).
- **Anchor** uses max(*g*, *rp*) and the radial spoke nearest
  the center direction. The closest spoke can change abruptly.
- **Curvature** keeps the spoke choice, uses the smaller floor
  *Rp²* for the gap and squares the inverse mean ratios.
- **Smooth** keeps the *Rp²* floor and uses first powers. Between
  bounding spokes, replace the linear weight *w* by *w²(3−2w)*,
  normalizing the resulting direction. Fade the shift by a factor
  min(1, *rp/g*) for large gaps.
- **Smooth cubic** uses the same projection and third powers.

Each value below counts changed edits. The first column links to
the trial patch. The next two columns link to full screen results.
The last four columns each have 192 edits. The earlier baseline
entries use the published [motion](bore-costs.md#narrow-gap-evaluation)
and [development](bore-costs/layouts.json) subsets with matching IDs,
order, parameters and step.

| Trial | ±45° / 3,072 | Oblique / 1,536 | 627841 | 516293 | 934817 | 74109 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Published | [75](bore-switches/baseline.json) | [58](bore-switches/oblique-baseline.json) | 10 | 0 | 0 | 0 |
| [Squared](bore-switches/squared.patch) | [38](bore-switches/squared.json) | [59](bore-switches/oblique-squared.json) | [0](bore-switches/squared-627841.json) | [8](bore-switches/squared-516293.json) | [6](bore-switches/squared-934817.json) | [0](bore-switches/squared-74109.json) |
| [Cubed](bore-switches/cubic.patch) | [24](bore-switches/cubic.json) | [26](bore-switches/oblique-cubic.json) | [0](bore-switches/cubic-627841.json) | [10](bore-switches/cubic-516293.json) | [0](bore-switches/cubic-934817.json) | [10](bore-switches/cubic-74109.json) |
| [Fourth power](bore-switches/fourth.patch) | [79](bore-switches/fourth.json) | [34](bore-switches/oblique-fourth.json) | [9](bore-switches/fourth-627841.json) | [0](bore-switches/fourth-516293.json) | [8](bore-switches/fourth-934817.json) | [4](bore-switches/fourth-74109.json) |
| [Aspect ratio](bore-switches/aspect.patch) | [38](bore-switches/aspect.json) | [34](bore-switches/oblique-aspect.json) | [0](bore-switches/aspect-627841.json) | [4](bore-switches/aspect-516293.json) | [0](bore-switches/aspect-934817.json) | [0](bore-switches/aspect-74109.json) |
| [Gap](bore-switches/gap.patch) | [70](bore-switches/gap.json) | [50](bore-switches/oblique-gap.json) | [0](bore-switches/gap-627841.json) | [10](bore-switches/gap-516293.json) | [10](bore-switches/gap-934817.json) | [0](bore-switches/gap-74109.json) |
| [Anchor](bore-switches/anchor.patch) | [8](bore-switches/anchor.json) | [17](bore-switches/oblique-anchor.json) | [0](bore-switches/anchor-627841.json) | [1](bore-switches/anchor-516293.json) | [1](bore-switches/anchor-934817.json) | [0](bore-switches/anchor-74109.json) |
| [Curvature](bore-switches/curvature.patch) | [10](bore-switches/curvature.json) | [14](bore-switches/oblique-curvature.json) | [0](bore-switches/curvature-627841.json) | [2](bore-switches/curvature-516293.json) | [5](bore-switches/curvature-934817.json) | [0](bore-switches/curvature-74109.json) |
| [Smooth](bore-switches/smooth.patch) | [5](bore-switches/smooth.json) | [35](bore-switches/oblique-smooth.json) | [0](bore-switches/smooth-627841.json) | [0](bore-switches/smooth-516293.json) | [2](bore-switches/smooth-934817.json) | [0](bore-switches/smooth-74109.json) |
| [Smooth cubic](bore-switches/balanced.patch) | [6](bore-switches/balanced.json) | [43](bore-switches/oblique-balanced.json) | [0](bore-switches/balanced-627841.json) | [6](bore-switches/balanced-516293.json) | [0](bore-switches/balanced-934817.json) | [0](bore-switches/balanced-74109.json) |

### Quality and decision

Each [mesh comparison](../../scripts/compare_bore_triangle_quality.py)
uses the 204 ordered meshes from the previous study. The 24- and
48-segment captures must have identical vertex sets and triangle
counts. Compare only the triangles in the set difference between
the baseline and the trial. The two improvement columns count meshes
whose minimum increased. Ratios are trial divided by baseline, computed
per changed mesh. These minima describe different subsets in each
trial. They are not whole-mesh extrema.

| Trial | Changed meshes | Higher minimum area | Higher minimum Q | Median minimum Q ratio | Worst minimum Q ratio |
| --- | ---: | ---: | ---: | ---: | ---: |
| [Squared](bore-switches/squared-quality.json) | 36 | 36 | 36 | 1.0023 | 1.0001 |
| [Cubed](bore-switches/cubic-quality.json) | 54 | 54 | 54 | 1.0041 | 1.0001 |
| [Fourth power](bore-switches/fourth-quality.json) | 82 | 80 | 78 | 1.0053 | 0.8455 |
| [Aspect ratio](bore-switches/aspect-quality.json) | 192 | 192 | 16 | 0.9978 | 0.9536 |
| [Gap](bore-switches/gap-quality.json) | 192 | 104 | 20 | 0.9865 | 0.5506 |
| [Anchor](bore-switches/anchor-quality.json) | 192 | 104 | 20 | 0.9865 | 0.5506 |
| [Curvature](bore-switches/curvature-quality.json) | 42 | 42 | 34 | 1.0002 | 0.9671 |
| [Smooth](bore-switches/smooth-quality.json) | 18 | 4 | 4 | 0.9932 | 0.7661 |
| [Smooth cubic](bore-switches/balanced-quality.json) | 66 | 58 | 58 | 1.0037 | 0.9671 |

The smooth objective resolved the 75 development switches and
introduced five on other edits. It retained all
[180 radius cases](bore-switches/smooth-boundary.json). Its
[two regressions](bore-switches/smooth-crossings.json) on seed
934817 both changed the radius ratio. At this alignment the spokes
remain fixed. The virtual gap floor changes the preferred diagonal,
even though the physical costs favor the original choice throughout.
This moves the boundary again.

**Keep the published solver.** Every alternative regressed at least
one earlier motion case. Additional changes to the exponent or
projection based on these examples risk tuning to a finite list of
nearly tied pairs. All nine patches are experimental evidence. None
ships in the tessellator. The strict motion check continues to fail on
stock 7. Seed 375219 is still unused. A future approach should
evaluate explicit continuity of material indexing across a sequence
of edits, with a way to detect when the old layout loses validity.

## Protecting an indexed loss

A loss may use the value of a particular mesh vertex or the samples
of a particular triangle. A matching topology signature by itself
cannot certify those indices. A solver can check a proposed step
before using its loss. This policy is independent of which diagonal
the tessellator prefers.

The [implementation](../../crates/solidgrad-core/src/diff.rs) in
`b870a830` compares two captures directly in Rust. It requires the
same program instance, effective tessellation settings and B-rep
signature, equal position and split-normal counts, and exact equality
of the ordered vertex triangles, normal triangles and per-triangle
face IDs. Geometry values and parameters can change. The comparison
does not copy buffers into Python. It can take linear time when the
arrays agree. It does not certify material correspondence or allow
stale capture reuse.

Use `a.same_mesh_layout(b)` on two capture handles, or set
`require_same_mesh_layout=True` in [TrustRegionAdam](../../python/solidgrad/optim.py).
The option defaults to false. When enabled, it rejects incompatible
trials before the trial loss, even if the loss ratio check is off.
It uses the optimizer's existing bisection and rollback. The count
`step.layout_rejections` is part of `step.backtracks`. A trial that
already failed construction or the separate B-rep signature check
does not reach the layout comparison. The [tests](../../tests/test_mesh_layout.py)
include a real flip with unchanged triangle count, changed program
and segment settings, strict reuse validation, rollback of extra
parameters and gradients through subsequent cached steps.

### One-step experiment

The [experiment](../../scripts/validate_mesh_guard.py) uses the
115 observed switches, including both orders of the earlier stock.
For each active dimension choose a vertex coordinate of maximum
absolute native velocity and place its target 0.1 mm away in the
direction that requests the signed change. Minimize the squared
coordinate error with one Adam step, holding the other dimensions
fixed by bounds. Use a learning rate equal to the probe size,
24 segments, eight attempts, the default loss ratio of 2.5 and
`allow_topology_change=False`. Measure the actual step after Adam's
normalization. Independently compare each pair of index buffers,
face ownership, counts and topology. Check the face array seen by
the callback separately.

The [baseline](bore-switches/guard-before.json) passed every one
of the 115 changed layouts to the trial loss and accepted all 115.
The [new default](bore-switches/guard-default.json) reproduced
every recorded field other than elapsed time, plus the new
diagnostics. In the [guarded run](bore-switches/guard-after.json)
all 115 steps were shortened and accepted with the original layout.

Seeds 804625 and 804626 were first used after the implementation
commit. These are 32 new stocks and 12 proposals each with the
same order convention as the wider screen. The [ordinary run](bore-switches/independent-default.json)
accepted 12 changed layouts on stocks 6 and 8 of seed 804625. The
[guarded run](bore-switches/independent-guarded.json) shortened those
12 steps, preserving all 372 unchanged proposals at full length.

| Set | Proposals | Full | Half | Quarter | Eighth | Sixteenth | Rolled back | Changed layouts at guarded loss |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Prior changes | 115 | 0 | 43 | 28 | 36 | 8 | 0 | 0 |
| Independent | 384 | 372 | 3 | 1 | 4 | 4 | 0 | 0 |

The [checker](../../scripts/check_mesh_guard.py) requires exact
agreement with the buffer comparison, the expected number of loss
calls and the corresponding fraction of the ordinary step to within
1e-12 mm. There were 239 and 33 rejected attempts respectively.
Every accepted step was nonzero. This experiment measures a single
step. Repeated bisection near a layout boundary can stall a fit.
A caller that needs to cross it may need to rebuild its loss and
establish new correspondences.

A [separate check on open shells](bore-switches/shell-layout.json)
matched all 192 earlier observations and correctly identified the
20 index changes on rotated boxes. The original shell motion gate
remains open.

## Cost and regression checks

The [timing run](bore-switches/timing.json) uses a stable height
edit on the 45° development pair. Compare two existing captures
100 times per measurement. The Python reference materializes
index and ownership buffers and compares counts and signatures.
The native path compares the underlying vectors in place and
also requires the same program and settings. Separately, run
a complete one-step fit with only height free, checking equal
parameters, best loss and gradient norm between ordinary and
guarded runs. Alternate order, discard one warm-up pair and report
medians over ten pairs. Peak process RSS was 763,344 KiB.

| Segments | Python comparison (µs) | Native comparison (µs) | Ordinary step (ms) | Guarded step (ms) |
| ---: | ---: | ---: | ---: | ---: |
| 24 | 61.70 | 3.09 | 71.15 | 68.74 |
| 48 | 91.42 | 5.22 | 83.51 | 82.53 |

Median paired guarded-to-ordinary step ratios were 0.975 and
0.998. Individual ratios ranged from 0.512 to 1.131. There is
no clear end-to-end speedup. A rejected proposal incurs another
capture on each retry. The concurrent one-step study records its
own timings but did not isolate machine load.

The [suite record](bore-switches/suites.json) has 1,149 Rust passes
and four ignored tests. During concurrent compilation and validation,
one Python assertion measured 11.18 ms against a 10 ms limit for
gradient synthesis on a linear pattern. The isolated run passed
194 tests with five skips for CUDA and nvdiffrast. No threshold
changed. A [standalone repeat](bore-switches/pattern.py) uses
three process pairs, reversing order for the middle pair. Each
has one warm-up and 20 timed calls. Median process medians
were 0.0979 ms on the previous build
([1](bore-switches/pattern-previous.json), [2](bore-switches/pattern-previous-2.json),
[3](bore-switches/pattern-previous-3.json)) and 0.0984 ms on the
current build ([1](bore-switches/pattern-current.json),
[2](bore-switches/pattern-current-2.json), [3](bore-switches/pattern-current-3.json)).
All gradients matched exactly. The maximum including warm-ups
was 0.390 ms. These repeats did not reproduce the concurrent
timing failure.

## Reproduce

Use this checkpoint's scripts. The run used four AMD EPYC 9V74
vCPUs, Linux x86-64, Python 3.12.14, CPU PyTorch 2.16.0, Rust
1.100.1, CadQuery 2.8.0 and cadquery-ocp 7.9.3.1.1. The extension
`python/dcad/_dcad.abi3.so` had SHA-256 prefix `ed706a49998e` at
the baseline and `b87e873b09c3` at `b870a830`. The original run
saved each installed release package in its own directory. Build
isolated equivalents with the following commands. Report headers
identify the script checkout. For uncommitted alternatives the
binary hash and patch identify the actual native code.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=$PWD
p=docs/results/bore-switches
d=target/review-switches
mkdir -p "$d"
maturin develop --release --locked --uv
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
python scripts/check_mesh_guard.py "$p"
python scripts/check_bore_correspondence.py docs/results/bore-costs --audit
```

The last check still reports both orders of stock 7. Recreate the
earlier package with the function below. Use a fresh directory per
run. No branch changes are necessary.

```bash
build_release_package() {
    local name=$1 rev=$2
    local dir="$root/$d/$name"
    mkdir -p "$dir/src"
    git archive "$rev" Cargo.lock Cargo.toml crates python pyproject.toml LICENSE README.md | tar -x -C "$dir/src"
    if [[ $name != baseline ]]; then
        git apply --directory="$d/$name/src" "$p/$name.patch"
    fi
    (cd "$dir/src" && maturin build --release --locked --compatibility linux --out "$dir/wheels")
    python -m zipfile -e "$dir"/wheels/*.whl "$dir/pkg"
}
build_release_package baseline 1052d56e
old="$root/$d/baseline/pkg"
PYTHONPATH="$old" python scripts/diagnose_bore_switches.py "$p/baseline.json" "$d/crossings.json"
```

The diagnostic rejects mismatched binary hashes. If the rebuilt
binary differs, regenerate the baseline screen locally using
`PYTHONPATH="$old" python scripts/probe_bore_switches.py "$d/baseline.json"`
and pass that file to the diagnostic. The [reproducer](bore-switches/reproducer.patch)
applies to `e01dd3ae`. With the original kernel the two tests selected
by `-k unequal_rim_diagonal` fail. Their detection and rollback
counterparts in [test_mesh_layout.py](../../tests/test_mesh_layout.py)
run with the current suite.

Run all optimizer comparisons without building the discarded trials.
The study ran multiple case groups concurrently. For performance
measurements run only one command at a time.

```bash
PYTHONPATH="$old" python scripts/validate_mesh_guard.py "$d/guard-before.json"
python scripts/validate_mesh_guard.py "$d/guard-default.json"
python scripts/validate_mesh_guard.py "$d/guard-after.json" --guarded
python scripts/validate_mesh_guard.py "$d/independent-default.json" --independent
python scripts/validate_mesh_guard.py "$d/independent-guarded.json" --independent --guarded
python scripts/check_mesh_guard.py "$d"
python scripts/profile_mesh_guard.py "$d/timing.json"
PYTHONPATH="$old" python "$p/pattern.py" "$d/pattern-previous.json"
python "$p/pattern.py" "$d/pattern-current.json"
python "$p/pattern.py" "$d/pattern-current-2.json"
PYTHONPATH="$old" python "$p/pattern.py" "$d/pattern-previous-2.json"
PYTHONPATH="$old" python "$p/pattern.py" "$d/pattern-previous-3.json"
python "$p/pattern.py" "$d/pattern-current-3.json"
python scripts/probe_shell_replay.py "$d/shell-layout.json"
```

The shell diagnostic exits nonzero on the 20 earlier changes.
To repeat the alternative search, build the trials from the same
base. The [runner](../../scripts/recheck_bore_switches.sh) checks
the complete input sequences, counts and case-wise differences.
The fourth-power screen fails the reduction criterion. The runner
finishes the other comparisons and returns nonzero.

```bash
packages=("baseline:$old")
for name in squared cubic fourth aspect gap anchor curvature smooth balanced; do
    build_release_package "$name" e01dd3ae
    packages+=("$name:$root/$d/$name/pkg")
done
bash scripts/recheck_bore_switches.sh "$d/screens" "${packages[@]}"
```

For the smooth variant check both affected radii and the published
rounding boundaries separately.

```bash
smooth="$root/$d/smooth/pkg"
PYTHONPATH="$smooth" python scripts/diagnose_bore_switches.py "$d/screens/smooth-934817.json" "$d/smooth-crossings.json" --smooth
PYTHONPATH="$smooth" python scripts/probe_bore_cost_boundary.py "$d/smooth-boundary.json"
python scripts/check_bore_cost_boundary.py "$d/smooth-boundary.json"
```
