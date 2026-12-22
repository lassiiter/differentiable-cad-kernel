# Kernel architecture

The [Python API](../../python/solidgrad/) builds parametric programs.
[PyO3](../../crates/solidgrad-py/) connects them to the
[program evaluator](../../crates/solidgrad-core/src/evaluate.rs), which calls the
[geometry core](../../crates/solidgrad-kernel/) for every operation. A
[capture](../../crates/solidgrad-core/src/capture.rs) keeps the solid, its mesh and the
rates of both.

A derivative of the mesh holds for the captured triangles. A
[measurement](../../crates/solidgrad-kernel/src/measure.rs) is integrated over the moving
faces of the solid and does not depend on the mesh.

The [design record](new-core.md) explains the representation, how decisions are bounded,
where the gradients come from and what has been checked. Maintain decisions under
[decisions](../decisions/). The [previous core's record](../history/kernel-continuation.md)
is history.
