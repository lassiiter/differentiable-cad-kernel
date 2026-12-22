# A1 · Shared-tool construction history

[Kernel 7c5adf75](https://github.com/lassiiter/solidgrad/tree/7c5adf75f89dda2e07c633da467e20c42dd50027)
adds an optional history to a full program evaluation.
[Before this change](https://github.com/lassiiter/solidgrad/tree/0024a6e00a1351f6a9ddb578cf6229dbb1b394e7)
a standalone cut could identify its newest rim. The graph discarded the
record and a later cut could replace the earlier cap loops. The
[decision](../decisions/0002-through-cut-history.md#bind-the-records-to-the-evaluated-graph)
explains how to follow those loops through the surviving walls.

## What the tests establish

The [A0 input](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/fixtures/shared_tool.json)
uses one cylinder twice at x and 20 − x on a 20 × 10 × 6 mm plate. Python
checks the serialized program against the benchmark. The [Rust tests](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/shared_tool_history.rs)
check both cutting orders over five evaluations each, including a repeat
at identical parameters, an exchange of sides and a return to the start.

- All seven first-cut output faces resolve through the second stock
  operand. Both walls resolve to the same cylinder through distinct
  placements. Other operations and previous builds cannot supply keys.
- The original station order, cap and wall twins and separate seam and
  grid witnesses survive both cuts. A third cut preserves all six rims.
- On separate branches at x = 10, the cutter supports coincide. The
  actual translation expressions have rates +1 and −1 with respect to x.
  The records retain both origins. This checks input identity and scalar
  rates. The Boolean derivative rule is still pending.
- Tangency preserves the construction error. A disjoint second cut
  returns a solid with no second through-cut record.

## Seeded comparison

Use [the archive manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/07a99b0e784cd1fc289564a881db82db53742660/results/architecture/a1-shared-7c5adf75/manifest.json) for the driver, measurements, exact commands
and hashes. Seed 175903 gives 16 pairs of radii and offsets with radii
in [0.5, 2) mm and x in [2.5, 7.5) mm. Cycle through 24, 32, 64 and
128 cutter segments. Rotate the first instance only. Check both operations
against the ordinary build for identical names, fidelity, mesh positions,
normals, indices and face IDs. For each verified rim check the center,
radius, axial height, distance to the expected circle and seam position
against analytic values within 1e-8 mm. Require exact survival of the
earlier vertex positions and station kinds.

| First cutter spin | Construction parity | Verified history | Ambiguous rim |
| --- | ---: | ---: | ---: |
| Aligned | 16/16 | 16 | 0 |
| Signed arc ±2e-5 mm | 32/32 | 32 | 0 |
| Random angle in [−0.5, 0.5) radians | 16/16 | 16 | 0 |
| Arc 5e-7 mm | 16/16 | 0 | 16 |

Across 64 verified builds, 23,216 final stations include 256 seams.
Of those, 160 share a grid point and 96 are separate insertions.
The median per-build maximum error was 1.44e-15 mm and the worst was
2.00e-15 mm. All 16 offsets inside the fine weld tolerance retained
the solid and refused correspondence. No case was skipped.

## Cost of keeping history

Run the [native counter](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/examples/architecture_trace.rs)
with one Rayon worker. Both builds retain all six intermediate solids.
Resolution keeps the recorded build live and materializes four rims
with 348 stations. The three samples after two warm-ups agreed.

| Phase | Live requested bytes | Peak requested bytes | Full builds | Nodes built |
| --- | ---: | ---: | ---: | ---: |
| Ordinary build | 177,356 | 524,909 | 1 | 6 |
| Recorded build | 203,084 | 553,869 | 1 | 6 |
| Resolve all rims | 213,180 | 213,244 | 0 | 0 |

The record adds 25,728 live bytes and 28,960 peak bytes. Each build
released its measured allocations. These measurements exclude Python,
allocator overhead and stack space. They measure construction only.
The [A0 migration budgets](architecture.md#migration-budgets) cover
capture and differentiation. Repeat those checks when derivatives use
the history. No speedup is claimed.

## Reproduction

From the kernel root with the rebuilt CPU extension installed, run

```bash
cargo test --release --locked -p solidgrad-core --test shared_tool_history
cargo test --release --locked -p solidgrad-booleans --test through_cut_history
python -m pytest -q tests/differentiation/test_architecture.py
cargo build --release --locked -p solidgrad-core --features architecture-trace --example architecture_trace
RAYON_NUM_THREADS=1 target/release/examples/architecture_trace --shared-history
```

## Scope

This closes construction correspondence for the supported independent
through-cuts. Composition across a transform of an already drilled plate,
general face merges and derivative validity remain outside this result.
The [tool-end fallbacks, near-seam sampling and spin limitations](through-cut-rims.md)
remain open. Geometry and gradient paths are still independent of the
optional records in ordinary builds.
