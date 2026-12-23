# Instructions for coding agents

SolidGrad is a CAD kernel with gradients built in. Read the [goals](KERNEL_GOAL.md) before
changing the kernel, and [how it works](docs/architecture/new-core.md) before changing the core.

This repository owns modeling, gradients, export and the Python API.
[IDR](https://github.com/lassiiter/inverse-differentiable-renderer) uses it to turn photos into
CAD parts, and owns photos, losses and scoring.

## Working rules

- Work on a branch. Do not merge to `main` without Tristan's approval. Never force-push.
- Check the status and diff before you edit, and preserve unrelated work. Leave NVlabs/USDCraft
  PR branches untouched.
- Write the pass criteria before you implement.
- Give every fixed defect a small permanent test, in the crate or test folder it belongs to.
- Rebuild the Python extension after Rust changes, and restart Python.
- Run one CUDA job at a time on the shared GPU.

## What to check

- **Gradients.** Compare with rebuilt parts and, where possible, a formula or Open CASCADE.
  Agreement on a fixed mesh alone can hide a wrong gradient of the solid.
- **Refusals.** Never replace an unsupported case with an approximate mesh, and never reuse a
  capture for another program or other settings.
- **Export.** Read STEP files back with Open CASCADE and check validity, volume and bounds. After
  changing USD, MJCF or URDF, check mass and joints, and load the file in its simulator.
- **The gate.** Run [`validation/occt/gate.py`](validation/README.md) and report correct, refused and
  wrong counts. The count of wrong parts must never rise.

## Evidence

- Report counts with totals. Include failures, refusals and skipped cases.
- Write raw output to `target/review/` or `artifacts/`, which Git ignores. Data worth keeping goes to
  [solidgrad-benchmarks](https://github.com/lassiiter/solidgrad-benchmarks), after a check for
  privacy and licensing.
- Update [Results](docs/results.md) in place. Keep it short, and state the tested commit.
- Run `python scripts/check_repository.py` after staging.

## Writing docs

The README follows the form of a research repository: abstract, method, results, limitations and
citation. Keep the tone neutral, number the tables, state the protocol behind every number, and claim
nothing that was not measured. Write for a reader who is new to the project, in plain words. Keep pages
short, and delete what is out of date. Git keeps the history.
