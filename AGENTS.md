# SolidGrad · Layer 1

## What we are building

Recover an accurate, editable CAD program from **one RGB photograph**. A user should
be able to change a dimension, rebuild the solid, export it and use it in simulation.
Judge progress by 3D and feature accuracy, valid solids and faithful edits. Record
runtime as a cost. More optimizer steps or a better silhouette alone do not establish
better reconstruction.

This repository owns **SolidGrad**. The sibling **inverse-differentiable-renderer** owns
the reconstruction experiment. Its `CadAssembly` is a separate implementation and
remains the default pending a verified end-to-end comparison. Distinguish the CAD
backend from the gradient method when reporting results.

The [single-photo reconstruction goal](docs/single-photo-reconstruction-goal.md)
is for the renderer thread. The kernel-completeness thread owns SolidGrad internals
and independent kernel validation. Share reproducers and verified fixes between them.

## How the four layers work together

1. **Geometry here.** Python authors a parametric B-rep. Rust builds and tessellates
   it on CPU. A local fit differentiates positions and split-corner normals on a
   frozen plan. Return geometry, face provenance where available, topology status
   and actionable build errors. Preserve the accepted parameters through export.
2. **Vision and physics in the renderer.** Render the proposed CAD from the input
   camera. Fit dimensions and pose against visible evidence and physical constraints.
   Distinguish differentiable penalties from simulator checks performed after fitting.
3. **Observability in the renderer.** Estimate which combinations of dimensions,
   pose and scale the image constrains. The goal is to guide weak directions with
   explicit priors and report ambiguity. The existing Gauss-Newton report is post-fit.
4. **Structural reasoning in the renderer.** The agent proposes programs, bounds
   and initial guesses. The continuous solver refines numbers and returns residuals,
   uncertainty, convergence and failure diagnostics. A structural edit starts a
   fresh build and fit. Ranking a fixed menu does not exercise this feedback loop.

## What to verify here

- **Gradients.** Compare autograd with same-plan central differences, fresh
  rebuilds and an independent analytic or OpenCASCADE reference where feasible.
  Record probe sizes, scale, topology changes and unsupported probes. Check pose
  and normals separately. Agreement on a frozen mesh alone can hide a wrong solid
  derivative. Some operations use numerical probes. Avoid blanket exactness or
  constant-time backward claims.
- **Topology.** Reuse captures only for the originating program, parameters and
  compatible evaluation settings. Reject invalid reuse. On topology changes,
  expose the failure so the solver can reject the step or rebuild. In exact mode,
  distinguish unsupported intersections from proved disjointness. Never silently
  substitute sampled geometry.
- **Export.** Reimport fitted and edited STEP with OpenCASCADE. Check validity,
  expected solid count, bounds, volume and geometry against the fit. Track units
  and placement. Report native SolidGrad and external rebuilds separately. Check
  mass, joint frames and loading in the relevant USD, MJCF or URDF consumer when
  changing simulation exports.

Start with the [roadmap](docs/solidgrad-layer-1-roadmap.md). Historical reproducers
cover [full revolutions and pose](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/revolved-solids.md),
[rounded profile gradients](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/occt_inner/geometry.md) and
[controlled recovery](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/occt_inner/README.md). Check the tested revision
before treating an old failure as current. Rebuild the Python extension for native
changes and record which binary the tests loaded.

## Shared experiment rules

- Use only the input image, its declared calibration and disclosed priors to fit,
  select programs or stop. Keep other views, scans and reference dimensions out
  of the entire loop. Freeze predictions before validation. Report scale ambiguity
  without a metric anchor. Multi-image reconstruction is a separate future mode.
- The [single-photo pilot](https://github.com/lassiiter/inverse-differentiable-renderer/blob/68ee0f779efc10adeee73159dc76f66d8f5930db/docs/results/single_photo/README.md)
  improved input overlap on all six objects while mean 3D error rose from 4.19 to
  4.84 mm. These are development cases. The next integration target is a recorded
  fit → diagnosis → structural edit → refit using one photograph.
- Run one CUDA job at a time on the shared 8 GB RTX 2080 SUPER. Coordinate with
  other threads. Keep independent CPU tests running when useful.
- Inspect status and diffs before editing. Preserve unrelated work. Keep
  NVlabs/USDCraft PR branches untouched. Follow the evidence policy below for empirical claims. Commit and push
  verified rounds on the authorized branch, scoped to the task.

## Kernel development loop

- Resume the first open phase in the [checkpoint](docs/architecture/kernel-continuation.md).
  Follow the [A0–A6 roadmap](KERNEL_GOAL.md#architecture-milestone). Keep
  feature expansion paused until the [acceptance checks](KERNEL_GOAL.md#when-to-resume-feature-expansion)
  pass. Fix regressions and migration blockers as they arise.
- Measure the through-cut first. Prove its history survives construction before
  extracting shared types into `solidgrad-brep`. Keep feature details local
  and preserve value-only callers, the Rust and Python APIs and export.
- Apply the [hybrid derivative rules](KERNEL_GOAL.md#extend-the-existing-hybrid-approach).
  Check admissible motions independently of the loss. Test shared inputs,
  cancellation and separate mesh and continuous validity. Verify actual
  execution paths and compare both feature families against the A0 budgets.
- Record the active phase, evidence and next action in the checkpoint. Follow
  the [engineering cycle](KERNEL_GOAL.md#8-repeat-the-engineering-cycle) to
  verify and push each kernel checkpoint to `codex/kernel-development` and
  `main`. Check both remote tips before continuing.

## Repository and evidence policy

- Minimize each defect to a permanent regression under the owning crate or
  Python test area. Reuse a benchmark or validation driver before adding one.
- Write intermediate logs, JSON, models and sweeps to ignored `target/review/`
  or `artifacts/`. Keep small test inputs in a documented fixture directory.
- Put selected reproducibility data in [solidgrad-benchmarks](https://github.com/lassiiter/solidgrad-benchmarks).
  Record source and tool versions, commands, seeds, tolerances, SHA-256 hashes,
  failures, skipped cases and denominators. Review data for privacy and licensing.
  Verify the published revision before citing it. If publication is blocked,
  retain local outputs and mark the evidence pending.
- Summarize verified results in [docs/benchmarks](docs/benchmarks/README.md)
  with immutable evidence links. Update the checkpoint in place. Keep historical
  experiments separate from the build and the default regression suite.
- Run `python scripts/check_repository.py` after staging changes.
