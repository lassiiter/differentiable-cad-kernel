# 0004. Solve sketch constraints as equations between expressions

## Problem

A sketch needed a formula for every coordinate. Relations such as "these lines are
parallel" or "this arc is tangent to that line" had to be worked out by hand, and an
optimizer could not drive a sketch by its dimensions alone.

## Alternatives

- A fixed list of constraint kinds in the kernel, each with its own derivatives. Every
  new kind, and every new kind of curve, would need more kernel code.
- An existing solver, such as SolveSpace's or FreeCAD's. They give no derivatives of the
  solution in the dimensions.

## Decision

A program can hold systems of unknowns and expressions that must be zero. The solved
values are expressions, so sketches, frames and dimensions can all read them. Constraint
kinds are a few lines of Python that write equations. Rust knows only expressions.

- **Which solution.** The one closest to the drawn values, among those nearby. This is
  defined even if the constraints leave the sketch some freedom, and does not depend on
  the solver's path.
- **Derivatives.** From the equations at the solution and their second derivatives, by
  the implicit function theorem. Nothing is probed.
- **Repeated constraints.** A constraint that follows from others is recognized and
  reported. A parameter that would break it has no derivative, and asking for one raises
  `DiffError`.
- **Refusals.** Constraints that rule each other out are reduced to a smallest set that
  still does, and that set is named. A solution that is about to vanish or split in two
  is refused, because it has no derivative there.

## Limits

- "Cannot all hold" means near the drawing. It is not a proof that no solution exists.
- A line that is shorter than the drawing is rough can shrink to a point, because that is the
  closest way out. This is refused.
- An arc whose end lies on a line by `on`, and not by a shared or `coincident` point,
  should not also be `tangent` to it. The two only just hold together and are refused.
- There are no inequalities. The drawing decides which side of a line a point is on.
- A drawing that does not move with its dimensions can end in another solution once they
  have changed a lot.
- The work grows with the cube of the size of a system. 100 points take about 0.04 s.

## Verification

[Tests](../../tests/modeling/test_sketch_constraints.py) compare areas and derivatives with
closed forms, and derivatives of 60 random sketches with fresh solutions. In a larger run of
the same kind, 13 of 3,000 were refused and none was wrong. In 3 more, with too many
dimensions, a changed dimension was refused with another reason than the test expects. The dimensions there
come from an exact sketch and the points are drawn up to 0.5 off in a field 10 wide.
