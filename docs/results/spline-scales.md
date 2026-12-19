# Spline parameter scale audit

**Changing only the knot range can silently change the reported normal.**
An initial [baseline on `e456b65c`](spline-scales/before.json) passed
6/42 development probes. All six unit-domain probes passed. Each domain
was tested at three points on both a B-spline surface and a NURBS surface.
These are deliberately extreme reparameterizations of two patches.
The failure rate measures this stress set alone.

## What to reproduce

The Rust [surface probe](../../crates/vcad-kernel-nurbs/examples/parameter_scales.rs)
builds a degree (1,1) tensor product over [0,a] × [0,b]. Its poles are
(0,0,0), (0,1,0), (0,0,1), (h,1,1) in row-major order. Second-column
weights are w and all other weights are 1. For normalized coordinates
u,v, let y = wu/(1+(w−1)u). The physical surface is
(hyv, y, v). Its unit normal is proportional to (1, −hv, −hy).
Each JSON input is [a,b,u,v,w,h]. The [validator](../../scripts/validate_spline_scales.py)
compares position, the position returned by the partial derivative routine,
the unit normal and all first and second partials after converting them to
the normalized domain. Require finite Euclidean errors below 1e-10 for
every vector. A null discrepancy identifies a nonfinite result.

| Domains a,b | Probes passed | First observable issue |
| --- | ---: | --- |
| 1, 1 | 6/6 | No discrepancy above tolerance |
| 1e9, 1e9 and 1e18, 1 | 0/12 | Correct positions and partials, wrong normals |
| 1e-30, 1 | 0/6 | Position and derivative evaluation disagree |
| 1, 1e-35 and 1e-40, 1e-40 and 1e40, 1e-40 | 0/18 | Basis functions discard nonzero spans |

For example at u = v = 0 and a = b = 1e9 the correct normal is +X.
[Both surface implementations](../../crates/vcad-kernel-nurbs/src/lib.rs)
substitute +Z for a cross product shorter than 1e-15. At a = 1e-30
the basis routine treats the denominator as nonzero but the derivative
routine discards it. Below that value both routines discard it.
These checks are absolute in parameter units. A regular surface can
therefore produce collapsed basis values or nonfinite rational derivatives.

## Scope and next tests

This probe exercises the Rust primitives directly. The public Python
[model API](../../python/dcad/cad.py) includes a helical sweep built
from spline panels. It has no general tensor-product surface constructor.
[STEP export](../../crates/vcad-kernel-step/src/writer.rs) dispatches on
both polynomial and rational support types. These observations do not
establish a failure on any particular exported solid. Test repeated
knots, higher degrees and downstream seam and normal derivatives
separately. A rank-deficient tangent frame needs a documented policy.

Run the development probe from the repository root. The baseline writes
all discrepancies then exits 1. The reserved mode uses seed 426117 for
96 fresh pairs of independent log-uniform domain sizes from 1e-40 to
1e40, interior coordinates, heights and two weight settings. Keep the
192 reserved probes unseen until a candidate passes development.

```bash
mkdir -p target/scales
python scripts/validate_spline_scales.py target/scales/dev.json
```
