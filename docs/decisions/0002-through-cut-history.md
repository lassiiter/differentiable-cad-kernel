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

## Follow the rim through construction

The [rim record](../../crates/solidgrad-booleans/src/history/rim.rs)
uses the actual plane–cylinder circle passed to the cap splitter. Check that
the cutter splitter received the same center and radius on the selected
wall. Order the two circles by axial parameter and keep the tool limits,
fine weld tolerance and the final cap and wall references. This resolves
both supporting faces through their original operands. Contact within the
fine weld tolerance of either tool end returns `AmbiguousRim`. At exact
contact a small axial edit can change which plane owns the trim.

The new hole's half-edges identify the grid before sewing. Follow their
copy map into the result, checking the original points and reciprocal
twins. The wall seam is the pair of half-edges that both belong to the
wall. Verify each endpoint against the cutter's chart meridian. On each
rim the seam may occupy an existing grid point or add one point during
repair. Reject missing samples, extra insertions and inconsistent mates.

These origins matter under cutter spin. The cap grid stays in place while
the seam follows the tool. When both share one vertex keep both witnesses.
A future derivative rule must check whether their motions agree before
using a shared point. The current recorder only establishes correspondence
for this build. It cannot certify a frozen plan across a change in point
count.

## Limits and verification

This prototype represents a retained or discarded fragment with one input
face. General merges, generated surfaces, persistent naming and derivative
validity require additional information. Keep the record local to Booleans
until the shared-tool composition tests pass.
The graph and gradient paths still use their existing implementations.

Run the [history regressions](../../crates/solidgrad-booleans/tests/through_cut_history.rs)
with `cargo test --release --locked -p solidgrad-booleans --test through_cut_history`.
Compare against the ordinary operation, exercise edits and repeated cuts,
and check both the disjoint shortcut and an exact-mode refusal.
