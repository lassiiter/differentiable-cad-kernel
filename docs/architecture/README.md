# Kernel architecture

The [Python API](../../python/solidgrad/) builds parametric programs.
[PyO3](../../crates/solidgrad-py/) connects them to the
[Rust feature graph](../../crates/solidgrad-core/src/program.rs). Construction
uses the [B-rep kernel](../../crates/solidgrad/) and its modeling crates.

For derivatives, follow [surface seeding](../../crates/solidgrad-core/src/seed.rs)
into the [differentiation crate](../../crates/solidgrad-diff/) and
[reverse pass](../../crates/solidgrad-core/src/diff.rs). A frozen mesh
derivative depends on the captured correspondence. A continuous
[plate moment](../../crates/solidgrad-core/src/seed/plate.rs) uses the
moving boundary of a supported solid and has its own validity conditions.

## Work in progress

The [shared operation contract](https://github.com/lassiiter/solidgrad/blob/42ed27047/KERNEL_GOAL.md#target-architecture)
is the design target. Start with the [plate and through-cut trace](kernel-continuation.md#next-milestone).
Feature expansion is paused until the
[acceptance checks](https://github.com/lassiiter/solidgrad/blob/42ed27047/KERNEL_GOAL.md#when-to-resume-feature-expansion)
have recorded evidence. Maintain decisions under [decisions](../decisions/).

The [new geometry core](new-core.md) is a separate prototype that tests a
different foundation for edges and intersections.
