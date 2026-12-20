# Contributing to SolidGrad

Start with the [CPU setup](README.md#cpu-quick-start). Use a clean virtual
environment. Python tests exercise an installed wheel or an editable build.
Rebuild the extension after native changes and restart Python.

## Check a change

```bash
cargo test --release --locked --no-fail-fast
maturin develop --release --locked --uv
python -m pytest -q -rs tests
python scripts/check_repository.py
```

For a fast iteration, run the owning crate or Python test directory first.
For example, use `cargo test --release --locked -p solidgrad-diff --test rational`
and `python -m pytest -q tests/differentiation`. Install CadQuery for the
full Python suite. The optional solver tests need a separate build with
`--features extension-module,joined-bore-study`. Live rendering needs CUDA
and nvdiffrast. Report skips and explain their scope.

## Where changes belong

- Keep a minimal regression with the owning Rust crate or in the matching
  Python area under [tests](tests). Use a small documented fixture when
  generation in the test is impractical. Assert geometry and derivative
  correctness separately. Include failure and boundary cases.
- Reuse [benchmark drivers](benchmarks/README.md) for measurements and
  [validation tools](validation/README.md) for independent comparisons.
  Put raw output in `target/review/` or `artifacts/`. A report should link
  to the immutable evidence commit and its checksums.
- Keep a concise [decision record](docs/decisions/0001-evidence.md) for
  changes to the architecture, interface or evidence policy. Record the
  problem, alternatives, decision, limitations and verification plan.

The repository check examines the Git index. Run it after staging. The
budget is 25 MiB for tracked content and 1 MiB per file. A larger fixture
requires an explicit policy review. Keep run archives in
[solidgrad-benchmarks](https://github.com/lassiiter/solidgrad-benchmarks).

## Test tiers

Pull requests and main pushes run the core Rust and installed-wheel suites
on Linux and Windows. Scheduled Linux validation also checks revolved solids
and cavity STEP exchange. A manual dispatch adds pinned benchmark verification
and adOCCT report replay. Regenerating the independent adOCCT measurements
requires the [optional native build](validation/adocct/README.md).
