# Build a world-class, natively differentiable CAD kernel

Develop **SolidGrad** into a general-purpose CAD kernel that matches or exceeds
leading alternatives in correctness, capability, robustness and speed, with
gradients built into every operation.

A user should be able to build a complex solid, fit its dimensions with
gradients, edit a feature, rebuild reliably and export the result.

## 1. Rules that do not change

- **Fail honestly.** Never silently return a misleading gradient or a wrong shape,
  and never pass off mesh geometry as exact. Refuse with a reason and a location.
- **Stay native.** Use Open CASCADE and other kernels only to check answers.
- **Prefer general fixes.** Remove whole classes of failure, not single cases.
- **Keep evidence strict.** Report counts with denominators, include failures and
  refusals, hold parts back for testing, and never loosen a tolerance or drop a
  case to improve a score.
- **Add no special-case fields.** No type or field may be named after a feature or
  surface pair, such as `second_drill`. The 21 existing ones must go.

## 2. Architecture

The [new core](docs/architecture/new-core.md) is the foundation. It replaces the
current geometry core one operation at a time.

1. **Shapes are defined by equations.** An edge is where two surfaces meet. Its
   stored curve is an approximation with a measured tolerance. Geometry and
   gradients share the definition.
2. **All surfaces answer the same questions.** Intersection and Boolean code may
   not test for a surface type. Shortcuts are allowed but never required.
3. **Decisions are separate from measurements.** Yes/no questions use error
   bounds. Gradients flow only through measurements.
4. **Gradients come from two methods.** Automatic derivatives for construction,
   and by default for every new builder. Implicit equations for solved geometry.
   Numerical probes are for checking only.
5. **Identity is permanent.** Every face and edge records the feature that made it.
6. **Topology changes are announced.** The kernel reports how close a parameter
   is to making a hole vanish or faces merge, so an optimizer can react.

Keep solid gradients separate from mesh gradients. Volume, area and moments are
integrated on the solid. Rendering losses use a frozen mesh with its own checks.

## 3. Order of work

Each step finishes before the next begins, apart from fixes to wrong answers.

| Step | Work | Finished when |
| --- | --- | --- |
| 1. Clean crossings | Planes, cylinders, cones, spheres | Done in the prototype |
| 2. Coincident and tangent faces | Flush, shared and touching faces | Done. L-bracket, boss on plate and equal tee pass, and a rate that does not exist is reported as undefined |
| 3. Freeform trial | Time-boxed: closest points and intersection for B-spline surfaces | Done. A freeform block with a side hole and with a boss match references, and so do 400 random variants |
| 4. Meshing and Python | Mesh, names and gradients through the existing API | Done. The IDR programs pass on the new core without edits, with `SOLIDGRAD_CORE=new` |
| 5. Construction | Sketch, extrude, revolve, sweep, loft, full freeform coverage | Done. All carry derivatives with no rule per operation, and 33 further parts and their random variants match references |
| 6. Fillets, shells, offsets | Blends as surfaces with their own equations | Done. Curved-edge fillets match an independent integral to 1e-11, and no blend or shell in the gate is wrong |
| 7. Retire the old core | Move remaining callers | Special-case fields deleted |

Step 2 comes first because flush faces occur in most real parts. Step 3 is the
largest risk, so it is tried early. It passed, so there is no need to
ask Tristan about using an existing kernel.

Until step 7, fix wrong answers in the old core but add no features to it, and do
not convert its builders to automatic derivatives.

## 4. Progress gate

Progress is measured on a fixed set of varied everyday parts, not on example
families. Start from the 26 parts in the kernel evaluation, plus 14 held-out parts
chosen before work begins. For every part, report one of:

- **Correct.** Clean edges, volume, area and gradients match, and STEP reads back
  as valid in Open CASCADE.
- **Refused.** A clear error and no result.
- **Wrong.** Anything else.

A step may not increase **wrong**. The new core replaces the old one for an
operation once it has at least as many correct parts and no wrong ones.

| Check | Target |
| --- | --- |
| Volume and area | 1e-8 relative to a closed form where one exists |
| Gradients, every parameter | 1e-6 relative to independent rebuilds |
| Edges | One per real curve, after discounting seams |
| Random variants | At least 50 per part, no wrong results |
| Speed | Reported against the old core and Open CASCADE |

When a reference disagrees, find the cause with a second method. Record which one
was wrong.

## 5. Branches

- Build the new core on its own branch. Merge to `main` when Tristan approves,
  after the gate passes for the operation being replaced.
- Push verified fixes for the old core as before.
- Never force-push. Keep NVlabs/USDCraft PR branches untouched.

## 6. Working with IDR

[IDR](https://github.com/lassiiter/inverse-differentiable-renderer) is the main
user. It owns photos, losses, prompts and scoring, and chooses its kernel version.
SolidGrad owns modeling and the Python API. Keep the shared CAD programs as
permanent regression tests, and record the tested revision at each handoff.

## 7. Each cycle

1. Pick the next problem in the current step. Write the pass criteria first.
2. Reproduce it and record the baseline.
3. Implement the most general fix that is justified, with a permanent test.
4. Run the gate, nearby variants and the regression suites.
5. Record results, failures and the next action in the
   [checkpoint](docs/architecture/kernel-continuation.md).

Earlier milestones A0 to A6 and the detailed benchmark matrix are in the
[previous version of this file](https://github.com/lassiiter/solidgrad/blob/42ed27047/KERNEL_GOAL.md),
the checkpoint and the [target matrix](docs/kernel-targets.md).
