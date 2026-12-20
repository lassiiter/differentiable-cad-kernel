# Gradient benchmarks

Run `python benchmarks/gradients/audit_ops.py` from the repository root
after [installing SolidGrad](../README.md#cpu-quick-start). The driver times
the forward and reverse passes and checks 19 operations against central
differences of signed mesh volume on the captured plan. The per-parameter
error is `abs(reverse - FD) / max(1, abs(FD))` with a limit of 1e-4.
Nonfinite values and exceptions fail the run. The same cases are
[pytest regressions](../tests/differentiation/test_operation_audit.py).

A frozen plan can agree with its own finite differences while missing a
topology change or a continuous geometry error. Use [independent checks](../validation/README.md)
to investigate these separately. Save new measurements under
`target/review/` and follow the [evidence policy](../AGENTS.md#repository-and-evidence-policy).

## Architecture baseline

Run the A0 controls from the repository root with a release extension.

```bash
mkdir -p target/review
RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python -m benchmarks.gradients.architecture > target/review/architecture.json
python -m pytest -q tests/differentiation/test_architecture.py
```

The [driver](gradients/architecture.py) reuses the audit's cylindrical cut
and box fillet and adds two cuts sharing one cylinder. It compares a weighted
mesh pullback with forward velocities and frozen differences. Plate controls
also check raw moments and rates against formulas, fresh builds and a second
mesh with a different vertex count. Errors use the maximum component
`abs(actual - reference) / max(1, abs(reference))`. Limits and step sizes
are included in the output. A diagnostic seeding call repeats work outside
the timed pass.

The translation sweep fixes the output mesh, varies history depth at one
parameter and varies parameter count at depth 64. It checks analytical
moment derivatives for all seven configurations. All translations are
collinear. This measures the cost of redundant parameterizations.

Each workload uses two warm-ups and 15 samples in alternating order. Each
sample builds a fresh capture. Build, capture and mesh backward are native
timers in milliseconds. The second backward reuses the capture. The moment
Jacobian uses wall time around the Python binding. Compare distributions
on like hardware. These times exclude model authoring and process startup.
