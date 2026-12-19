# Joined bore cap triangulation

Round 48 tests the [cap correspondence target](../kernel-targets.md#joined-cap-correspondence)
on the experimental `joined-bore-study` path. Rebuilding after
small edits now preserves the indexed mesh on all 112 development
programs and 64 independent confirmation programs. Deliberately
aligning the bores with a rounding threshold still changes the
mesh. The public exact path continues to refuse these overlaps.

## Indexed edits

One program is a stock, pose, pair of drills and drill order.
Apply two step sizes in each of six bore inputs and record both
signs separately. Compare the full index buffer, face IDs and
vertex count against the base, at 24 and 48 segments. Each
resolution gave the counts below. The combined column requires
all checks including the ordinary wall derivative threshold
of 1e−6. All runs include both tool orders.

| Study | Signed layout changes | Ordinary two-sided misses | Combined programs passing |
| --- | ---: | ---: | ---: |
| [Baseline](joined-caps/before.json) | 272 / 2,688 | 608 / 1,344 | 32 / 112 |
| [First partition](joined-caps/initial.json) | 16 / 2,688 | 608 / 1,344 | 42 / 112 |
| [Final partition](joined-caps/fresh.json) | 0 / 2,688 | 608 / 1,344 | 44 / 112 |
| [Confirmation](joined-caps/fresh-confirm.json) | 0 / 1,536 | 360 / 768 | 28 / 64 |
| [Extra angle stress](joined-caps/phase.json) | 104 / 1,344 | 0 / 672 | 48 / 56 |

The [previous layout study](joined-bores/layout.json) showed a
plain stock with a 0.00001 mm overlap. Reducing the first
radius by 0.000001 mm replaced 39 triangles on one cap with
all 392 vertex IDs retained. The [new regression](../../crates/vcad-kernel/examples/joined_bores.rs)
failed before the fix. The previous fresh and layout rows
also reproduced exactly. Archive headers differed because the
checkout advanced and the final diagnostic binary includes
vertex output.

## Partition

The [opt-in triangulator](../../crates/vcad-kernel-tessellate/src/convex_ring/joined.rs)
takes one strictly convex outer boundary and one hole.
It finds two junctions from changes of inward cylinder owner
along the hole. Each wall contributes 96 consecutive edges
here. It connects the facing chains outward from each junction
for 24 layers, forming a pocket of 47 triangles. The last
cross edge of each pocket joins the remaining arcs into a ring.

Sweep that ring against the outer boundary in angular order.
Use a virtual semicircle per remaining arc, with one step per
material edge. Set the phase from the perpendicular to the
shared chord in the stock frame. Only the order is virtual.
All triangles use the input wire vertices. Interior edges
cancel in opposite pairs and the original outer and inner
wires remain. Given simple nested coplanar wires, their net
winding is one inside the material and zero elsewhere. Positive
orientation of every triangle therefore excludes overlapping
interiors and gaps. Check orientation in projection and again
along the cap normal on the final f32 positions. Decline an
unsupported partition and retain the ordinary tessellation
fallback. This check assumes valid input wires.

The [first attempt](joined-caps/partition-initial.json) used
pairwise angular ties. Seed 821493 case 5 still switched one
diagonal on four edits. Six ordered programs lacked a full
pocket. With unequal radii a final cross edge could fall past
a tangent. Seed 967213 case 7 contributed the other 12 changes.
Commit `35da674f` rounds one phase to the nearest material
step and retries the projected partition at depth 18 if depth
24 fails. The step is 3.75° or 3° respectively. It also checks
wall lengths once per wall to keep the traversal linear.

An independent [triangle probe](../../scripts/probe_joined_partition.py)
matched 384 distinct posed stations within 2e−6 mm on each
mesh. The four pockets had depth 24 on 106 [development](joined-caps/partition.json)
and 62 [confirmation](joined-caps/partition-confirm.json)
programs. The other six and two respectively had depth 18.
Seed 619783 was run after committing the kernel. Seed 364877
remains reserved for integrated replay.

## Solid and motion checks

- All 176 overlaps passed STEP reimport, validity, geometry
  and independent OCCT comparison. Worst STEP relative
  volume error was below 9e−16 and endpoint error below
  5e−14 mm. The [development run](joined-caps/static.json)
  includes the 112 separated and eight tangent controls.
  [Confirmation](joined-caps/static-confirm.json) adds 64
  overlaps. The [116 public capture and STEP controls](joined-caps/guards.json)
  reproduced their [prior rows](bore-web.md) except elapsed
  time. The manifest stores row digests and the new timings.
- All 4,224 edited meshes at each resolution had paired
  directed edges at exact f32 coordinates and the expected
  genus-one counts. Relative volume errors were below 0.168%
  and 0.040% respectively. Minimum face-wise corner cosines
  exceeded 0.98310 and 0.99573. A single welded normal at
  a sharp crease still gave a nonpositive minimum on every
  edited mesh. Keep face-wise normals for fitting.
- All 1,056 local directions on [development](joined-caps/motion.json)
  and [confirmation](joined-caps/motion-confirm.json) passed.
  Position and wall normal errors against complex step were
  below 2.3e−9 absolute and 8.9e−12 relative. Extrapolated
  long-double errors were below 1.11e−8. The maximum adjoint
  residual was 1.07e−14, reverse discrepancy below 2.76e−10
  and relative fine mass slope error below 0.096%.
  The square-root dependence near contact still limits
  ordinary differences. The worst discrepancy reached 0.411.
  Only 72 of 176 programs passed the combined gate. These
  measurements cover local bore motion with fixed stock
  and pose. Full native replay, stock derivatives and solver
  integration remain open.

## Angles at a phase switch

The [stress test](../../scripts/probe_joined_phase.py) sets both
radii to 1 mm and overlap to 0.1 mm. It tests four stocks in
both orders at 0°, 1.875°, 28.125° and 0.001° either side of
the last two. Only the exact ties changed layout, with 48
and 56 signed changes respectively on plain and fully rounded
stock. The stock frame depends on the first outer edge.

The [reuse probe](../../scripts/probe_joined_reuse.py) applied
the old cap triangles to fresh edited f32 positions. It checked
station IDs, all fixed vertices, oriented cap boundaries,
positive signed areas and total area against the new cap within
1e−8 mm². All 104 changes [passed](joined-caps/reuse.json)
at both resolutions. Minimum retained area exceeded 0.000417 mm².

Rotating the center line around the stock midpoint gave 32
trials per magnitude. All passed at 0.00001°, 0.001°, 0.1°,
1°, 3° and 6°. At 12° only 30 passed, at 24° eight passed
and at 48°, 90° and 180° none passed. Material IDs and
boundary agreement alone missed 122 inversions in 352 trials.
The [next gate](../kernel-targets.md#guarded-joined-cap-reuse)
requires native geometric validation before a solver uses a
retained layout.

## Cost

The [paired timings](joined-caps/time.json) cover `to_mesh`
alone on the 112 development overlaps. Both release workers
shared CPU 0 with only one processing a request at a time.
Each input had two warmup pairs then four measured pairs in
AB, BA, BA, AB order. Exclude mesh validation, STEP, fitting
and transport. Take each worker's median per input first.

| Segments | Baseline median µs | Candidate median µs | Median paired ratio | Worst paired ratio |
| --- | ---: | ---: | ---: | ---: |
| 24 | 942.4 | 836.5 | 0.879 | 1.319 |
| 48 | 944.1 | 822.7 | 0.874 | 1.165 |

Four programs exceeded a 10% slowdown at either resolution.
A [repeat](joined-caps/recheck.json) of five blocks per
program with the same warmups gave ratios of 0.836 to 0.975
across both resolutions using 20 measured pairs each. The
slowdowns did not persist. This measures the study meshes
on one CPU with a fixed wall subdivision. General scaling,
peak memory and commercial kernel performance remain unverified.

## Reproduction

The [suite manifest](joined-caps/suites.json) maps each
binary to its source and the checkout reported at measurement
time. For the historical controls build the example at
`4927d19c` and `6d71269e` in separate checkouts with the
same release command below. Save executables as `$old` and
`$initial` respectively. Run the drivers from this checkpoint.
The kernel source for `$p` is `35da674f`. Use a new folder
to avoid resuming a prior binary's records. The fresh and
phase drivers return one on documented failures, as does
the first partition probe.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export CARGO_BUILD_JOBS=3
d=$(mktemp -d)
p=target/release/examples/joined_bores
cargo build --release --locked -p vcad-kernel --example joined_bores --features joined-bore-study
cargo test --release --locked -p vcad-kernel --example joined_bores --features joined-bore-study
python scripts/validate_joined_caps.py "$old" "$d/before.json" --mode fresh || test $? = 1
python scripts/validate_joined_caps.py "$initial" "$d/initial.json" --mode fresh || test $? = 1
python scripts/probe_joined_partition.py "$initial" "$d/partition-initial.json" || test $? = 1
for flag in '' --confirm; do
    suffix=${flag/-/}
    for mode in static motion fresh; do
        python scripts/validate_joined_caps.py "$p" "$d/$mode$suffix.json" --mode "$mode" $flag || { test $? = 1 && test "$mode" = fresh; }
    done
    python scripts/probe_joined_partition.py "$p" "$d/partition$suffix.json" $flag
done
python scripts/probe_joined_phase.py "$p" "$d/phase.json" || test $? = 1
python scripts/probe_joined_reuse.py "$p" "$d/phase.json" "$d/reuse.json"
python scripts/time_joined_caps.py "$old" "$p" "$d/time.json"
python scripts/time_joined_caps.py "$old" "$p" "$d/recheck.json" --recheck "$d/time.json"
```

The public controls use a fresh production Python build.
The guard comparison omits elapsed time. For a fresh archive,
place the new results directory beside `bore-web` and
`joined-bores` and pass `--write-guards` together with
`--guards` to record new timings. Omit both options for
standalone verification of the committed archive.

```bash
maturin develop --release --locked --uv
sha256sum python/dcad/_dcad*.so
python -m pytest -q tests/test_bore_web.py
for flag in '' --reserved --confirm; do
    suffix=${flag/-/}
    python scripts/validate_bore_web.py "$d/guard$suffix.json" --mode static $flag
done
python scripts/check_joined_caps.py docs/results/joined-caps --guards "$d"
python scripts/check_joined_bores.py docs/results/joined-bores
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests
```

On an AMD EPYC 9V74, Python 3.12.14, Rust 1.100.1,
CadQuery 2.8.0 and CPU PyTorch 2.16.0, the three opt-in
example tests and 17 focused Python tests passed. The default
suites passed 1,165 Rust tests with four ignored and 368 Python
tests with five CUDA and nvdiffrast skips. The rebuilt module
`python/dcad/_dcad.abi3.so` had SHA-256
`5d2d4afb21b16a666887cae7d6f40f27e52fd0800d4e6bccd806c81838071957`.
No downstream reconstruction was run.
