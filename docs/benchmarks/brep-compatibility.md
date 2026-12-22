# A2 · Shared B-rep compatibility

[386e92bb](https://github.com/lassiiter/solidgrad/commit/386e92bbd7ee9243f070617ec96c0348fd8a9a6d)
moved the existing solid type. [5fc1566e](https://github.com/lassiiter/solidgrad/tree/5fc1566e3bd6f9bfc3a16ab130548dceee566bbf)
moved the shared face reference and operation identity. Compare with
[84eabb88](https://github.com/lassiiter/solidgrad/tree/84eabb88c1284bf9684a026b3a2e2ea00bee50cc).
See the [design and remaining topology readers](../decisions/0003-shared-brep.md)
and the [archive manifest](https://github.com/lassiiter/solidgrad-benchmarks/blob/66d2cd8df0e05773b8f29816af0abb5c6558f72c/results/architecture/a2-brep-5fc1566e/manifest.json) for commands, versions and hashes.

## Compatibility checks

The [Rust checks](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/brep_compatibility.rs)
use both import paths for one object, including struct literals.
They load the serialized A0 shared-tool program, save and load it again,
then build at (radius, x) = (1.5, 4) and (1.2, 5.5) mm. After discarding
history and all intermediate solids, both cases resolve the named top cap
to the face with two holes. Each agrees with a value-only evaluation for
fidelity, mesh positions, normals, triangle and face indices and STEP bytes.
The native STEP reader returned one eight-face solid in each case.

[Open CASCADE](../../tests/integration/test_shared_tool_step.py) independently
checked both configurations. Direct and captured STEP exports agreed byte
for byte. Both files imported as one valid solid with two cylindrical walls.
Check volume against 1200 − 12πr² and each wall area against 12πr at
relative tolerance 1e-9. Check the plate bounds within 1e-6 mm and wall
centers within 1e-8 mm.

The three architecture controls agreed exactly across revisions for the
serialized program, topology signature, positions, triangle indices,
triangle face IDs, split-corner normals, attribute indices and STEP bytes.
The table shows topology counts and the first 12 digits of each STEP SHA-256.

| Program | Vertices | Edges | Faces | Loops | STEP digest |
| --- | ---: | ---: | ---: | ---: | --- |
| Single through-cut | 208 | 213 | 7 | 9 | `82f712b3bc23` |
| Shared tool | 356 | 362 | 8 | 12 | `0518511a6ada` |
| Fillet | 24 | 48 | 26 | 26 | `bdedeab21fc9` |

## Construction identity and replay

The [identity test](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-brep/src/identity.rs) reused a
single face key across two arenas and 256 additional operations on four
threads. All parallel operation IDs were distinct. Existing stale-reference
and coincident-motion checks also passed.

- The [174 seam and tool-end cases](through-cut-rims.md) and [80 shared-tool cases](shared-tool-history.md)
  reproduced both archived CSV files exactly. This preserves all refusals
  and the 12 tool-end triangle fallbacks.
- All nine spin cases agreed after checking each extension's hash separately.
  The neighboring spin probes also matched. Opposite near-seam spins still
  produce different mesh sample counts.
- All ten A0 workloads and the prism control matched the A1 kernel
  for derivative outputs, work counts and requested heap bytes. The
  shared-tool history run retained the same additional 25,728 bytes,
  with zero residual allocations after drop.

The first Python run overlapped Rust compilation. The circular-pattern
test measured 24.214803 ms against a 15 ms synthesis limit. The focused
rerun passed with the same binary and threshold. The full
repeat passed 1,145 tests with 18 optional or GPU skips.
This is a compatibility check. A paired runtime comparison under the
[A0 budgets](architecture.md#migration-budgets) remains due after migration.

## Reproduce

Run in a release environment with the [benchmark checkout](../../validation/README.md)
next to the kernel. Repeat the Python digest command at the baseline and
candidate revisions with each revision's rebuilt extension.

```bash
cargo test --locked --release -p solidgrad-brep
cargo test --locked --release -p solidgrad-core --test brep_compatibility --test shared_tool_history
cargo test --locked --release -p solidgrad-booleans --test through_cut_history
maturin develop --locked --release --uv
python -m pytest -q tests/integration/test_shared_tool_step.py
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 RAYON_NUM_THREADS=1
PYTHONPATH=. python ../solidgrad-benchmarks/experiments/architecture/brep_compatibility.py
```
