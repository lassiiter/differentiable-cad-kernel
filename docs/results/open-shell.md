# Open box shells and stable rim triangles

Round 25 evaluates [the open box targets](../kernel-targets.md#open-box-shells).
The candidate `35e81a5c` passes the selection, mesh, motion and exchange
checks on both cohorts. **Analytical propagation remains open.** Every
four-parameter capture takes four local probe steps at the shell node.
The new diagnostic counts nine analytical steps upstream, zero Boolean
provenance steps and zero full fallbacks per capture.

## Paired evidence

Each row below covers 12 boxes. Each box gets three selectors and two
STEP exports per selector. The separate replay check uses the scoped name,
four parameters, two step sizes and both signs. Baseline binaries come
from `d29dbeba`. Their development rows reproduced the earlier
[selection](bore-costs/shell-before.json), [layout](bore-switches/shell-layout.json),
[feature](bore-costs/features.json) and [selector](bore-costs/selectors.json)
reports before changing the code. We ran seed 683971 only after committing
the candidate. It is now regression data.

| Cohort | Complete cases | Valid STEP checks | Signed layout and replay checks |
| --- | --- | --- | --- |
| Development before | [14/36](open-shell/dev-before.json) | 48/72 | [172/192](open-shell/dev-replay-before.json) |
| Development after | [36/36](open-shell/dev.json) | 72/72 | [192/192](open-shell/dev-replay.json) |
| Seed 683971 before | [2/36](open-shell/reserved-before.json) | 48/72 | [143/192](open-shell/reserved-replay-before.json) |
| Seed 683971 after | [36/36](open-shell/reserved.json) | 72/72 | [192/192](open-shell/reserved-replay.json) |

The previous build refused 24/24 normal-only requests across the two
cohorts. All 48 other selections already yielded the correct solid on both
exports. Of those, 32 failed the full motion check. All 69 signed layout
changes were confined to one eight-triangle rim per edit. Face ownership
stayed fixed. In 66 edits the unordered triangle sets changed and three
changed ordering alone. Fresh and frozen positions agreed even in these
cases. Checking only the topology signature misses this failure.

## Design and limits

* The [Python API](../../python/dcad/cad.py) accepts a normal alone.
  [Resolution](../../crates/vcad-kernel/src/lib.rs) previously required
  a name or point. It now compares finite nonzero directions, normalized
  after scaling, against oriented planar B-rep faces. One face must match
  within 1e-8 Euclidean unit-vector distance. This avoids tessellation,
  sampled directions on curves and arbitrary picks between parallel walls.
  A valid persistent name wins. A stale name requires a point to recover.
  The compiled first cube has a face called `n0:top`. The old example
  `cube:top` is still rejected. A supplied zero or nonfinite normal now
  raises a build error in geometric lookup, including with a point.
* The projected inner loop can have two equally extreme corners.
  [earcutr 0.4.3](https://docs.rs/earcutr/0.4.3/src/earcutr/lib.rs.html)
  bridges holes using a leftmost vertex. Ties can change after rotation
  and projection. We extended the existing [support construction](../../crates/vcad-kernel-tessellate/src/trim_ring.rs)
  to a convex four-sided frame with four matching supports. For each outer
  side the two inner endpoints must be tied within 1e-13 times the squared
  longest outer edge in projected determinant units. Pick the first endpoint
  in clockwise order even when the edge crosses the loop seam. The ring
  must be strictly nested and consistently oriented, and the fan must
  contain eight positive triangles. Other four-sided holes keep the general
  fallback. No snapping, added vertices or cached previous mesh is needed.
* [Rust](../../crates/vcad-kernel/tests/shell_open_faces.rs) and
  [Python tests](../../tests/test_shell_selectors.py) cover ambiguity,
  curved walls, extreme scales of the direction, stale names, dynamic
  expressions, and the rotated index regression. These checks concern
  stable selections. They give no derivative guarantee when the chosen
  face changes or the opening ceases to be valid.

## Accuracy

The [validator](../../scripts/validate_shell_faces.py) checks signed volume
against the outer box minus a cavity displaced by half the thickness
toward the opening. Complex-step derivatives use 1e-20. The nominal and
edited STEP solids are reimported with CadQuery and Open CASCADE. The
four edited dimensions change by (+0.25, −0.10, +0.15, +0.10) mm.
Every base mesh has 16 vertices, 28 triangles, paired directed edges and
positive signed volume. Minimum triangle area exceeds 3.94 mm². Minimum
corner-normal cosine exceeds 0.999999999999999.

| Maximum absolute error unless relative | Development | Seed 683971 |
| --- | ---: | ---: |
| Mesh volume, relative | 8.89e-16 | 1.78e-15 |
| Volume gradient, relative | 1.41e-9 | 2.43e-9 |
| STEP volume, relative | 7.78e-16 | 2.67e-15 |
| STEP centroid, mm | 1.98e-14 | 2.69e-14 |
| Fresh or frozen corner vs formula, mm | 7.11e-15 | 1.43e-14 |
| Corner velocity vs formula | 1.12e-9 | 2.11e-9 |
| Velocity vs fresh central difference | 1.28e-9 | 2.96e-9 |
| Reverse position vs either difference | 1.93e-10 | 2.37e-10 |

Values are rounded upward. At signed steps of 1e-5 and 5e-6 mm, median
per-step maximum velocity errors were 1.15e-9 and 9.29e-10 respectively
for the development and random cohorts. Reverse position medians were
6.51e-11 and 7.35e-11. The [replay check](../../scripts/probe_shell_replay.py)
compares all 16 corners to independently rotated coordinates. Fresh and
frozen positions and normals matched exactly. Normal pullback error was
zero. The poses are fixed, so the true normal derivatives with respect
to the four dimensions vanish. Moving normals need separate tests.

The [feature screen](open-shell/features.json) improved from 10/13 to
12/13 including the drilled opening and closed shell. The third bore
still fails with an uncertified B-spline and cylinder intersection.
The [selector screen](open-shell/selectors.json) improved from 6/10
to 8/10. Both remaining failures use the stale name. Neither screen
drops negative cases. These tests do not establish general shell support
or comparative performance against other kernels.

## CPU cost

Each of three fresh Python processes per build ran one first call and
five warm calls per operation on the rotated left opening. Process order
was old/new, new/old, old/new. The middle five-call median across the
three launches is shown in microseconds. The range in parentheses spans
the three medians. Velocity is for thickness. Reverse contracts all four
parameter gradients with position and normal weights. Those two operations
use new captures prepared outside the timer. Replay edits thickness by
1e-5 mm on one capture. These small CPU measurements are descriptive.

| Build and selector | STEP bytes | Capture | Position replay | Normal replay | Velocity | Reverse |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Before name | 257.2 (248.0–264.9) | 159.0 (157.9–245.4) | 105.2 (105.0–109.5) | 107.9 (106.5–108.3) | 266.2 (252.1–271.3) | 657.3 (646.3–768.4) |
| Before point | 249.6 (244.1–283.8) | 159.7 (157.6–168.1) | 107.7 (106.8–158.5) | 112.6 (111.0–118.8) | 279.8 (242.6–288.4) | 682.6 (581.6–812.3) |
| After name | 291.6 (241.1–322.8) | 158.2 (152.7–171.0) | 103.0 (102.9–105.2) | 104.9 (103.4–106.5) | 281.1 (243.6–397.9) | 689.7 (587.1–700.8) |
| After point | 280.8 (246.7–294.8) | 154.7 (154.5–165.1) | 108.1 (104.0–108.6) | 109.5 (108.0–111.7) | 263.8 (257.2–293.2) | 768.4 (692.7–821.1) |
| After normal | 247.6 (234.0–278.1) | 147.1 (147.0–185.6) | 99.3 (98.6–109.3) | 103.7 (103.1–104.0) | 366.0 (270.8–374.3) | 806.7 (631.5–1537.9) |

Process peak RSS including Python and imports ranged from
663.2 to 665.3 MiB before and 662.5 to 664.9 MiB after.
The previous build could not capture by normal alone. See raw times
[before 1](open-shell/before1.json), [before 2](open-shell/before2.json), [before 3](open-shell/before3.json) and
[after 1](open-shell/after1.json), [after 2](open-shell/after2.json), [after 3](open-shell/after3.json).

The first comparison showed a 13% increase in the point selector’s
median reverse time and 12–13% higher STEP medians despite overlapping
ranges. We repeated in the opposite launch order with 11 rounds per
process. The table below uses 55 warm calls per process per operation
and the same median and range convention, in microseconds.

| Build and selector | STEP bytes | Capture | Velocity | Reverse |
| --- | ---: | ---: | ---: | ---: |
| Before name | 250.0 (246.6–254.2) | 160.5 (157.9–161.3) | 279.2 (270.4–294.2) | 639.1 (609.7–660.8) |
| Before point | 258.5 (248.5–262.4) | 164.1 (160.6–166.5) | 280.1 (278.1–283.5) | 666.6 (634.5–731.2) |
| After name | 252.8 (249.8–254.7) | 154.1 (152.7–164.9) | 275.4 (273.3–282.8) | 650.5 (620.8–711.5) |
| After point | 257.6 (248.5–263.1) | 157.3 (156.6–170.4) | 279.4 (267.9–284.3) | 683.6 (630.8–726.7) |
| After normal | 250.2 (242.7–251.5) | 152.4 (152.2–156.8) | 263.1 (261.5–274.4) | 669.2 (668.3–712.8) |

Second measurements are in
[before 4](open-shell/before4.json), [before 5](open-shell/before5.json), [before 6](open-shell/before6.json) and
[after 4](open-shell/after4.json), [after 5](open-shell/after5.json), [after 6](open-shell/after6.json).

In the longer run the point selector’s median reverse time rose 2.6%.
Both STEP medians changed less than 1.2% and the ranges overlap.
The initial slowdown did not reproduce at that magnitude. These timings
do not establish a speedup. Use the longer series as the comparison
for the next analytical shell candidate.

## Regression suites

The [release suite record](open-shell/suites.json) shows 1,151 Rust
passes and four ignored checks, including two diagnostics, external
void fixtures and the long flywheel test. Python passed 199 tests.
Five inverse rendering tests require CUDA and nvdiffrast and were
skipped. No GPU behavior was evaluated.

## Reproduce

The release build used Rust 1.100.1, Linux x86-64 on AMD EPYC 9V74,
Python 3.12.14, CPU PyTorch 2.16, CadQuery 2.8.0 and cadquery-ocp
7.9.3.1.1. Run from the evidence checkout in the prepared environment.
Use separate clean worktrees and copy the baseline Python package before
installing the candidate. The JSON `revision` records the script checkout
(`35e81a5c` in the saved runs) and `sha256` identifies the loaded binary.
Files labeled before use the `d29dbeba` extension and Python layer.
The suite record identifies the candidate extension. The second timing
series uses the evidence revision’s profiler with the added rounds option. Absolute binary
hashes may differ across worktrees and builds.

```bash
source /workspace/activate.sh
cd /workspace/differentiable-cad-kernel
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
root=$PWD
tmp=$(mktemp -d)
d=$tmp/results
mkdir -p "$d" "$tmp/oldpkg"
git worktree add --detach "$tmp/base" d29dbeba
git worktree add --detach "$tmp/candidate" 35e81a5c
(cd "$tmp/base" && maturin develop --release --locked --uv)
cp -a "$tmp/base/python/dcad" "$tmp/oldpkg/"
cd "$tmp/candidate"
maturin develop --release --locked --uv
python -c 'import dcad._dcad; print(dcad._dcad.__file__)'
sha256sum python/dcad/*.so "$tmp"/oldpkg/dcad/*.so

for cohort in dev reserved; do
    flags=()
    if [ "$cohort" = reserved ]; then flags=(--reserved); fi
    for phase in -before ""; do
        if [ "$phase" = -before ]; then export PYTHONPATH="$tmp/oldpkg"
        else export PYTHONPATH="$PWD/python"; fi
        python scripts/validate_shell_faces.py "$d/$cohort$phase.json" "${flags[@]}"
        python scripts/probe_shell_replay.py "$d/$cohort-replay$phase.json" "${flags[@]}"
    done
done
python scripts/probe_kernel_features.py "$d/features.json"
python scripts/probe_kernel_features.py "$d/selectors.json" --selectors
python "$root/scripts/check_shell_faces.py" "$d"
cargo test --release --locked --no-fail-fast
for j in before1 after1 after2 before2 before3 after3; do
    case "$j" in
        before*) PYTHONPATH="$tmp/oldpkg" python scripts/profile_shell_faces.py "$d/$j.json" ;;
        *) python scripts/profile_shell_faces.py "$d/$j.json" ;;
    esac
done
python -m pytest -q -rs tests
for j in after4 before4 before5 after5 after6 before6; do
    case "$j" in
        before*) PYTHONPATH="$tmp/oldpkg" python "$root/scripts/profile_shell_faces.py" "$d/$j.json" --rounds 11 ;;
        *) python "$root/scripts/profile_shell_faces.py" "$d/$j.json" --rounds 11 ;;
    esac
done
```

The four before validations and both feature screens intentionally
return status 1. Run without shell exit-on-error and inspect every
report. The [checker](../../scripts/check_shell_faces.py) verifies
the complete geometry and motion cohorts. Adding `--analytical`
should fail until the local probes are removed. The baseline timing
records include the normal-only build refusal.
