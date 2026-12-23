# Contributing

Follow the [install steps](README.md#installation), then add the test tools:

```bash
uv pip install pytest pytest-xdist cadquery uharfbuzz fonttools
```

## Check a change

```bash
cargo test --release --locked --no-fail-fast
maturin develop --release --locked --uv
python -m pytest -n auto -q -rs tests
python scripts/check_repository.py      # after staging
```

Rebuild with `maturin develop` after every Rust change, and restart Python. For a quick check, run
one crate or folder, such as `cargo test --release --locked -p solidgrad-kernel --test parts` or
`python -m pytest -q tests/differentiation`.

Tests that render need an NVIDIA GPU, CUDA and nvdiffrast. They are skipped without them.

## Build a package

`maturin build --release --locked --sdist --out dist` makes a wheel for this machine and a source
package. The [wheels workflow](.github/workflows/wheels.yml) makes them for Linux, macOS and Windows
when it is started by hand or a version tag is pushed. It keeps them as files of the run and
uploads nothing to PyPI.

## Where things go

- **Tests** go with the Rust crate or in the matching folder under [tests](tests). Test the shape and
  its gradient separately, and include cases that must fail.
- **Timings** go in [benchmarks](benchmarks/README.md), and **checks against other kernels** in
  [validation](validation/README.md).
- **Raw output** goes to `target/review/` or `artifacts/`, which Git ignores. Files over 1 MiB are
  rejected. Keep large data in [solidgrad-benchmarks](https://github.com/lassiiter/solidgrad-benchmarks).
- **Results** worth reading go in [docs/results.md](docs/results.md).

Pull requests are tested on Linux and Windows.
