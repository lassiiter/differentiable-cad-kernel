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
  surface pair, such as `second_drill`.

## 2. Architecture

The [geometry core](docs/architecture/new-core.md) is the foundation.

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

## 3. Where the work stands

The new core is finished and has replaced the old one. It covers sketches, extrusions, revolves,
lofts, sweeps, Booleans, fillets, chamfers, shells, freeform tops, meshes and the Python API.

The work now is to build what is still refused, without ever adding a wrong answer:

1. Fix any wrong shape first.
2. Then fix the refusals that real designs run into. See [what is not covered](docs/architecture/new-core.md#not-covered-yet)
   and the [results](docs/results.md).

## 4. Progress gate

Progress is measured on a fixed set of varied everyday parts, not on example
families. The [gate](validation/README.md) has 151 of them. Large samples of real designs,
drawn before the kernel runs on them, show how well it does on unseen parts. For every
part, report one of:

- **Correct.** Clean edges, volume, area and gradients match, and STEP reads back
  as valid in Open CASCADE.
- **Refused.** A clear error and no result.
- **Wrong.** Anything else.

A change may not increase **wrong**.

| Check | Target |
| --- | --- |
| Volume and area | 1e-8 relative to a closed form where one exists |
| Gradients, every parameter | 1e-6 relative to independent rebuilds |
| Edges | One per real curve, after discounting seams |
| Random variants | At least 50 per part, no wrong results |
| Speed | Reported against Open CASCADE |

When a reference disagrees, find the cause with a second method. Record which one
was wrong.

## 5. Branches

- Work on a branch. Merge to `main` when Tristan approves, after the gate passes.
- Never force-push. Keep NVlabs/USDCraft PR branches untouched.

## 6. Working with IDR

[IDR](https://github.com/lassiiter/inverse-differentiable-renderer) is the main
user. It owns photos, losses, prompts and scoring, and chooses its kernel version.
SolidGrad owns modeling and the Python API. Keep the shared CAD programs as
permanent regression tests, and record the tested revision at each handoff.

## 7. Each cycle

1. Pick the next problem. Write the pass criteria first.
2. Reproduce it and record the baseline.
3. Implement the most general fix that is justified, with a permanent test.
4. Run the gate, nearby variants and the regression suites.
5. Update the [results](docs/results.md) and the list of
   [what is not covered](docs/architecture/new-core.md#not-covered-yet).
