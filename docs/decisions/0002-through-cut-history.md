# 0002. Record face ancestry during a through-cut

**A1 prototype.** A [measured difference](../benchmarks/architecture.md#native-trace)
discarded a stock disk and retained a cutter band with the same arena key.
A surface comparison can also conflate coincident supports driven by
different parameters. Neither a slot number alone nor geometric coincidence
establishes how a face was constructed.

## Decision

Offer [an opt-in exact difference](../../crates/solidgrad-booleans/src/history.rs)
in the Boolean crate. Run the existing operation once. Keep a separate map
for each operand. On a split replace the parent with its children, carrying
the original input face through subsequent splits. At sewing, consume the
actual copy maps and orientation changes. A classified fragment without a
copy records a discard. Verify coverage, unique output ownership, support
frame and orientation after repair. Reject the history if they disagree.

Each face reference identifies the recording, the arena and its local key.
Cloning a history preserves its scope. A new evaluation creates another
scope, including when the inputs are identical. An operation consuming a
previous output needs an explicit link from its input to that output.

The original construction error and fidelity report still apply. A valid
difference may have no supported history. Existing callers can keep using
the value-only API without allocating a recorder or changing the B-rep.
The existing independent-bore certificate restricts the supported domain.
The recorder checks already mapped frames directly. It does not search for
candidate parents.

## Limits and verification

This prototype represents a retained or discarded fragment with one input
face. General merges, generated surfaces, persistent naming and derivative
validity require additional information. Keep the record local to Booleans
until the rim constraints, correspondence and composition tests pass.
The graph and gradient paths still use their existing implementations.

Run the [history regressions](../../crates/solidgrad-booleans/tests/through_cut_history.rs)
with `cargo test --release --locked -p solidgrad-booleans --test through_cut_history`.
Compare against the ordinary operation, exercise edits and repeated cuts,
and check both the disjoint shortcut and an exact-mode refusal.
