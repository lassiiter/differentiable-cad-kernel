# solidgrad-brep

The shared boundary representation for [SolidGrad](../../README.md).
Geometry and topology depend on math. This crate combines the two without
depending on a feature constructor, tessellator, derivative engine or binding.

The original `solidgrad_primitives::BRepSolid` import remains a re-export of
the same type. See [NOTICE](../../NOTICE) for upstream credits.

For optional history, create one `BuildScope` per operation. Pass a
copyable arena label and a local key to `scope.face(arena, key)`.
Carry the reference in the operation's own record. Its build ID only
identifies one execution. See the [decision](../../docs/decisions/0003-shared-brep.md)
for the distinction between identity, selection and derivative validity.
