# A5 · Closed box fillets and replay across edits

[Kernel 7e1d1e6d](https://github.com/lassiiter/solidgrad/tree/7e1d1e6d3a84127049fe867763ed96227d1924a2)
fixes a failure missed by the [motion study](fillet-motion.md). The
position rates were accurate even when the triangle mesh was open.
The [evidence](https://github.com/lassiiter/solidgrad-benchmarks/tree/6924412969503ac9c59d65cca670284b4bb666f7/results/architecture/a5-replay-7e1d1e6d) includes the original failures and the same
cases after the fix.

## Mesh integrity

On a cube of side 10 at radius 4.9999, the straight span is only
0.0002. At 24 circle segments and two height segments, a frozen plan
had 416 positions and 792 triangles. Of its edges, 84 had one incident
triangle and 180 had more than two. The corrected plan has the same
416 positions, 828 triangles and 1,242 edges, each traversed twice in
opposite directions.

In the [frozen tessellator](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-tessellate/src/frozen.rs),
spherical corners already used a tight comparison. Some adjacent
planes and strips welded distinct samples inside the ordinary 0.001
tolerance. Precise samples on the 26 faces of an intact rounded box
now share the 10⁻⁸ comparison. The spatial index still uses coarse cells.

Capture checks that every position is used, the triangle count is
twice the position count minus four, each edge has one use in each
direction and each triangle faces away from the mean position. This
last check uses convexity. These tests apply to ordinary and recorded
frozen captures of this family. They make no general claim about
self-intersections, the display mesh or other fillets.

| Radius on side 10 | Defective before | Defective after |
| --- | ---: | ---: |
| 1.5 and 4.99 | 0/16 | 0/16 |
| 4.999 | 3/8 | 0/8 |
| 4.9995 | 4/8 | 0/8 |
| 4.9998, 4.9999 and 4.99995 | 24/24 | 0/24 |
| Total | 31/56 | 0/56 |

Each radius used two poses and four grids. The [regression](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/fillet_replay.rs)
counts edge uses independently of the production guard. Separate tests
remove, duplicate and reverse triangles.

## Material correspondence

[Recorded replay](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/fillet_motion/replay.rs)
takes a newly constructed graph for the edited parameters. It requires
the same program object, output, tessellation settings, topology and
indexed layout. For each face it compares the ordered generating walls
of the original box, including their signs, and the vertex slots around
the trim. It re-evaluates the original surface coordinates and ruling
fractions on the trial. Surface coordinates must agree to 10⁻⁹, allowing
a full turn on the periodic coordinate. Replayed positions must match
the fresh ones to 10⁻⁹. Derivatives remain local to each graph.

The [20 boxes](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/common/rounded_box.rs)
include four controls and 16 seeded cases. Each used grids (12, 1),
(24, 2), (24, 3) and (48, 4). The table counts accepted edits. Generic
replay retains its original ambiguity check.

| Edit | Generic | Recorded |
| --- | ---: | ---: |
| Scale two side lengths and the radius together | 0/80 | 80/80 |
| Rotate by 181° on X and −23° on Z, translate by 20 on Y | 0/80 | 80/80 |
| Add 10⁻⁵ to radius | 80/80 | 80/80 |

The maximum recorded error over 158,160 positions was 1.35 × 10⁻¹³
or less. At radius 4.9999, generic replay refused both signs of
all 16 width and radius directions. Recorded replay accepted 32/32.
Central differences at step 10⁻⁵ agreed with analytic velocities to
3.23 × 10⁻¹⁰ across 10,544 positions, within the 10⁻⁷ limit. The
earlier 244 motion rows and 20 rigid controls reproduced exactly.
Both independent fresh differences at radius 4.9999 still passed.

Foreign programs, changed grids or chord tolerance, exchanged corner
walls and shifted surface samples failed the checks. A full turn of
the meridian passed. Matching triangle indices alone would have
missed the wall and sample changes.

## Optimizer behavior

The [Python tests](../../tests/optimization/test_fillet_events.py)
exercise ordinary capture. A finite objective with a singular auxiliary
derivative reached Adam before this fix. [TrustRegionAdam](../../python/solidgrad/optim.py)
now checks all parameter groups, clears invalid gradients and raises
before the step, including when trial loss checks are disabled.

At radius 4.9999, two trials past contact exhausted the backtracking
budget. The radius and auxiliary variable were restored. A new run
with a smaller step backtracked once and accepted 4.99996 with the same
indexed layout. This passed with the loss ratio disabled and set to 2.5.
The Python solver still uses the existing layout check. Recorded replay
is opt-in Rust functionality. A finite but unsupported derivative needs
a separate validity test.

## Cost and reproduction

All ten workloads passed the [A0 limits](architecture.md#migration-budgets)
in both timing runs and the separate heap check. Nine plate traces
matched the previous checkpoint byte for byte. Median box timings
are in milliseconds per call.

| Phase | Ordinary | Recorded | Ordinary repeat | Recorded repeat |
| --- | ---: | ---: | ---: | ---: |
| Build | 1.2835 | 1.2735 | 1.3397 | 1.3664 |
| Capture setup | 0.8600 | 0.7796 | 0.8445 | 0.7872 |
| First backward | 0.5936 | 0.4950 | 0.6260 | 0.5183 |
| Cached backward | 0.5096 | 0.4767 | 0.5236 | 0.5029 |

For the rounded box, recorded live heap was 113,952 bytes after
capture and 113,952 after the first backward. Peak requested heap
was 655,856 bytes against the A0 baseline of 722,404. All workloads
returned to baseline after drop. Ordinary capture also clones the
body and computes corner normals. The recorded path covers positions.
These measurements include the shell check in both captures. They
exclude the separate edit replay call.

The [manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/6924412969503ac9c59d65cca670284b4bb666f7/results/architecture/a5-replay-7e1d1e6d/manifest.json) pins the baseline, driver, tool versions,
hashes, commands and tolerances. Run the targeted checks from the
kernel root with the release extension installed.

```sh
cargo test --release --locked -p solidgrad-core --test fillet_replay -- --nocapture --test-threads=1
python -m pytest -q tests/optimization/test_fillet_events.py tests/geometry/test_mesh_layout.py
```
