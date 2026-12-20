# solidgrad-brep

The shared boundary representation for [SolidGrad](../../README.md).
Geometry and topology depend on math. This crate combines the two without
depending on a feature constructor, tessellator, derivative engine or binding.

The original `solidgrad_primitives::BRepSolid` import remains a re-export of
the same type. See [NOTICE](../../NOTICE) for upstream credits.
