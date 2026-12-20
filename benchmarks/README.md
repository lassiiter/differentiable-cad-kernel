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
