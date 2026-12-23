# Method

`crates/solidgrad-kernel` is SolidGrad's geometry core. It is written in Rust, has no
dependencies, and builds every Python program. This page describes its representation, how it takes
decisions, and where its derivatives come from. See [Results](../results.md) for the evaluation and
the [user guide](../guide.md) for the Python API.

## Principles

- An edge is defined as the place where two surfaces meet. Shape and gradients both follow
  from that one definition.
- Yes/no decisions, such as "do these touch?", use error bounds. Gradients never pass
  through them.
- All surfaces go through the same method. Simple pairs, such as two planes, have a direct formula as a
  shortcut.
- What cannot be decided is refused, with a reason.

[`solidgrad-core`](../../crates/solidgrad-core/src/evaluate.rs) evaluates Python programs on this
core, and [`solidgrad-py`](../../crates/solidgrad-py/) connects it to Python.

## Representation

- **Surface.** One generic function, `point<T>(u, v)`, defines a surface for any
  scalar `T`. `project(x)` returns the closest point, its normal and a signed
  distance. `normal_change(x, r)` bounds how far that normal can turn in a ball.
  Intersection and Boolean code see only these.
- **Freeform surface.** A B-spline net. It is divided into pieces, each with a box
  that contains it, a cone that contains its normals and a bound on its curvature,
  all from Bézier control points. The closest point is found by discarding pieces
  that are too far away, so it is closest on the whole surface and not only locally.
  Where that cannot be promised, the surface returns a lower bound on distance and
  says that its normal is unknown, and the caller looks closer. The surface
  continues 10% past its edges, so that its neighbours cross it cleanly. Control points can have
  weights. The normals are then bounded from tangents times the squared weight, which are again
  polynomials.
- **Edge.** The definition is "where surfaces A and B meet". The stored curve
  is a cubic Hermite approximation with a measured tolerance. Evaluating an edge
  starts from the stored curve and solves back onto both surfaces, so geometry
  and gradients share one definition.
- **Vertex.** Where an edge meets a third surface.
- **Face.** A surface, a side, and loops of directed edges. A cylinder has no
  seam edge, and a full circle is an edge with no vertex.
- **Identity.** Every surface records the feature and the role that made it,
  such as `drill/side`. Faces and edges are named from their surfaces.

## Decisions are bounded, measurements are smooth

Every yes/no question about intersection uses one fact: a signed distance changes
by at most the distance travelled.

- A box whose centre is further from a surface than its half-diagonal cannot
  touch that surface. It is discarded.
- A box is accepted when bounded normal change proves the two surfaces cross
  cleanly throughout. The curve there is a single arc with no hidden loop.
- Two nearly parallel surfaces are compared directly. The difference of their
  distances changes slowly, so a small gap is enough to rule out a meeting.
- Anything else is split. A box still undecided at the size floor is reported as
  tangent or coincident, with its location. It is never guessed.

The same bound isolates the points where an edge crosses a surface, and drives
the inside/outside test. Bounds are evaluated in ordinary floating point with a
safety margin. They are not interval arithmetic, so this is an error-bounded
decision and not a formal proof.

Gradients never pass through a decision.

## Gradients

- **Construction** runs on a derivative-carrying number. New builders get
  gradients without extra rules.
- **Solved geometry** uses the implicit rule. On surface `S` at fixed `(u, v)`,
  the normal velocity is `n · ∂S/∂p`. An edge point moves so that it stays on both
  surfaces, and a vertex so that it stays on all three.
- **Properties** use shape derivatives over the moving faces. The reverse pass
  collects one adjoint per surface parameter, then applies construction
  derivatives once, so cost does not grow with a full geometry pass per parameter.

## Boolean

1. Give surfaces that coincide one shared identity, so the rest of the algorithm
   never compares two copies of the same plane or cylinder.
2. Intersect each edge with the other solid's faces. Each hit is one shared vertex.
3. Trace each pair of surfaces once. Cut these curves, and all existing edges, at
   every vertex that lies on them.
4. On each piece, list the wedges of material that both solids have around it and
   combine them. Two remaining faces make an edge. One surface continuing through
   makes no edge. Four or more faces are material that touches along a line. Each
   body of material there gets its own edge, in the same place.
5. Join pieces that continue each other smoothly, link them into loops, and group
   loops into faces.

Step 4 has no separate rule for flush or touching faces. Where two faces leave an
edge at the same angle, their curvature decides which is on the outside.

**Touching faces.** An edge where two faces are tangent cannot be defined by those
two faces. It keeps the pair of surfaces that first defined it, and records the
two faces it separates. Around such an edge there is a measured distance within
which the gap can only grow, so nothing else needs to be searched there.

**Junctions.** Two surfaces can also be tangent at a single point, as in a tee with
equal radii. The core solves for that point, reads the directions of the curves
through it from how the surfaces bend, and makes it a vertex. If no curves pass
through it, the solids touch only there and nothing changes.

**Contact.** Surfaces can touch along a line, and an edge can graze a face. Neither
defines its own line or point, so one more surface that stands square to the contact
does, and it moves with the parameters. Crossings with no more than the tolerance
between them count as one contact. A corner of a solid that only touches the other
one is placed by looking around it.

**Area at a contact.** Where two surfaces are tangent and both or neither stay in the
result, moving them apart changes area on one side only, or like `h log h` if they
also cross there. The area rate is then `None`. The volume rate exists.

**Rates to either side.** Where faces are flush, growing and shrinking a parameter can
give different rates. The gradient entry is then `None`, and `sides` has both. A flag
is raised whenever the two faces move differently. The solid then keeps the solids it
was made from, whose own rates all exist, and `flush.rs` works both rates out from them:

1. Surfaces that lie on each other form a sheet. The sheet is divided along every curve
   where one of the solids changes.
2. Within a part of it, the solids are half spaces stacked along the normal. Their order
   while they move says which face bounds the result. Its rate is integrated over the
   part.
3. Along each curve, area also changes by the length that the faces around it gain or
   lose in the plane across it.

If both rates agree, they are the derivative. Several parameters that move together can
change volume by more or less than the sum of what each does alone, so `slope` gives the
rate in any one direction. Nothing is probed by building again. The parts of a sheet must
close, must cover what the result's faces cover, and must keep volume and area when the
whole part drifts. Otherwise the rate stays `None`. So it does where area jumps because
a gap opens.

**Changes of shape.** `gaps` lists the distances between faces that do not touch and what
is left of each edge, with their rates. The first of them to close when a parameter moves
names the faces that meet. `shape_changes` in Python follows it to the exact place by
building the part on the way.

**Tolerance.** Points within 1e-9 of the model size coincide, and points further
apart than 1e-7 do not. Anything between is refused.

**Looser fit.** Drawings with rounded numbers are full of such near misses. `with_fit(limit, make)`
in Rust, or `model.compile(part, fit=1e-6)` in Python, lets gaps up to `limit` count as closed, but
only where the part cannot be built otherwise. The limit is a share of the part's size and at most
5e-6. Values and rates can be off by about that share, and `handle.fit` says what was used.

## Fillets and chamfers

A fillet is the surface that a rolling ball leaves behind.

1. The ball's centre runs where the two walls, each moved by the radius, meet. That
   is an ordinary intersection of two surfaces, so the walls may be of any kind. A
   chamfer uses the edge itself.
2. At each point of that path the ball touches each wall at one point. These points
   and their rates follow from the implicit rule used for edges.
3. If the walls are straight or turn about one axis, the blend is an exact cylinder,
   plane, torus or cone. Otherwise a spline is fitted to the arcs until it is within
   1e-11 of the part's size, and its control points carry the rates.
4. A blend meets a wall smoothly, so the two do not define their common edge. A
   surface that stands across the contact line defines it with the wall.
5. Three round blends at a corner end on a ball, and three chamfers on a flat facet.
   Two blends meet along their own intersection, and a blend that ends at a face is
   cut by it. Edges that continue smoothly are taken together.
6. A blend that runs past a corner pointing into the wall is carried on to where the
   ball leaves the wall. On an arc of its own radius the ball turns on the spot and
   leaves a piece of a ball.
7. `blended_each` takes several sizes at once. At a shared corner either two edges are
   blended and the third stays sharp, or the largest goes first and two equal smaller
   ones follow.

There is one procedure for all walls. No code depends on which operation made them.

## Offsets and shells

An offset moves every face along its normal and keeps the topology. Freeform faces
are fitted again. An offset that would remove an edge is refused. A shell subtracts
the inward offset, which reaches out through the open faces.

Moved faces and draft angles work the same way: some faces get new surfaces, and edges
and corners follow to where those meet. For a draft angle

- a flat wall turns about its line on the neutral plane,
- a round wall along the pull becomes a cone, and
- any other wall becomes the surface of straight lines that all lean by the angle and
  start on its curve in the neutral plane. It is fitted, and carries all rates.

Then the solid is checked again. No edge may run into another face. A line across a face
must go in and out by turns, which finds faces that were turned inside out and holes that
left their face. Curved faces must not cross in a loop that meets no edge, and separate
parts and cavities must stay on their side. The
[guide](../guide.md#change-faces) shows how to use these tools.

## Construction

Extrusions, revolves, lofts, pipes, helices and uneven scaling only place surfaces and
name the edges between them. Their dimensions carry derivatives, so none of them has
a gradient rule.

**Curved sides.** A sketch side may be a B-spline of any degree. Extruding one gives an exact
freeform wall. Turned, swept or slanted, it goes through the same code as other freeform faces.

**Lofts.** The sides that belong together are first written on common knots. A ruled loft then joins
the control points of neighbouring sections by straight lines. A smooth loft puts one cubic curve
with continuous curvature through each row of them, spaced by how far the sections are apart. Arcs
in curved lofts are followed to about 2e-11 of their radius. A section without corners takes them from
its neighbour, at the points that face them.

**Walls that cross.** Before a loft is accepted, its walls are divided into Bézier pieces. Two pieces
are clear of each other if a plane separates their control points. Neighbouring pieces are clear
if every step around the loft and along it leads onwards. Other pairs are divided again, and what
is still undecided at the end is refused.

A sweep carries an outline along lines, arcs and cubic curves.

- The outline follows every bend without turning about the path. What the smallest turn from
  the start of a stretch would twist is an integral, so the frame has exact rates. A closed path
  spreads what is left of the turn evenly, so that the ends meet.
- A wall is a plane, cylinder, cone, torus or ball where it can be. Elsewhere it is fitted to
  1e-11 of the size of the sweep, and the edges lie where the walls meet.
- A path that bends more sharply than the outline is wide is refused. Pairs of stretches are
  divided until they are clearly apart, or clearly one tube that does not fold. If neither can be
  shown, the sweep is refused, because it may run into itself.
- Points of a wall keep their share of each stretch between two given points of the path. A
  share of the whole length would make them slide when one given point moves.

## Reading STEP files

A STEP file stores faces, each with a surface and an outline of curves. The curves are only as
exact as the program that wrote them, often 1e-3 to 1e-6 mm. The surfaces are taken as they are,
and everything else is found again from them:

- **Edges.** An edge is where the surfaces of its two faces meet. The file's curve only tells which
  part of the crossing is meant. Seams, and edges between two faces on one surface, are dropped.
  Where two faces are tangent, the curve gives a third surface that crosses both along the edge.
- **Corners.** A corner is where three of the surfaces around it meet. Where these cross at
  a small angle, a plane across the edge holds the corner near the file's point.
- **Sides.** The outline of a face and its stated direction must agree on where the material is.
  Files break this rule. If they disagree, the neighbours decide, and on a ball or a ring the stated
  direction does.
- **Tolerance.** Reading is tried with the usual tolerance first and then with looser ones, up to 5e-6 of the
  part's size. A file whose surfaces miss each other by more is refused.
- **Checks.** Every edge needs exactly two faces, and every solid must pass the same checks
  as a built one. Each solid of a file is read or refused alone, with the number of the entity at fault.

Units, assemblies, repeated parts and mirrored places are followed. A read solid carries no
derivatives of its own. What is done to it does.

## Mesh

- Edge points sit at equal fractions of an edge's length. Points inside a face are
  midpoints in the surface's own coordinates. Both rules are smooth, so every mesh
  point has a rate, and the rates are those of building the mesh again.
- The rates are stored as one list of linear steps. Read forwards it gives the
  motion for one parameter, and backwards it gives all gradients at once.
- Two meshes with the same connections can be compared point by point. Where two
  ways to divide a face are equally good, the choice depends only on the order of
  its points, so it does not flicker as a dimension changes.
- An existing mesh can be placed on a solid with other dimensions and the same faces.
- Where a face bends much more in one place, the edge there gets more points, by halving
  equal parts, so the shares stay fixed as a dimension changes. A flat freeform face
  still gets inner points, because an optimizer needs to see how it would bend.
- Every triangle must face the way its normals do. If one does not, as in a very thin
  curved web, the edges around that face get more points.
- With a fixed number of points the mesh cuts across curves. The rates of its points are
  exact, but the volume that it encloses has a rate that is off by about 1% at 48
  segments for a fillet, and by much more where a cut grazes a wall. Losses on volume,
  centroid or inertia should use the solid's own measurements.

## Distances

- Every distance is a shortest line between two features: faces, edges or corners. The
  bounding box is the distance to planes beyond the part, and a wall is a line through the material.
- A tree of mesh pieces gives the candidates, nearest first. Each piece carries an allowance for
  how far the exact surface can be from it. The allowance is estimated, not proven.
- Newton steps then make the line square to both exact surfaces, and it counts only if its ends
  lie on the trimmed faces.
- At a shortest line, sliding an end changes nothing to first order. So its rate is how fast
  the two features move apart along it. If equally short lines have different rates, or the
  length is zero, the rate is withheld.

## Python

A part carries its place
separately from its shape, so a part far from the origin is as accurate as one near it.
Every capture can give gradients. Asking for a gradient that does not exist raises an error
that names the parameter and the two sides that part.

Sketch constraints are solved here too, before any node is built, by
[one method for every equation](../decisions/0004-sketch-constraints.md). The geometry
core only sees the solved coordinates and their derivatives.

A capture can be tried at other dimensions with the same triangles. If the part is then
connected differently, or a triangle would turn over, that is an error and the optimizer
takes a shorter step.

## Not covered yet

One known case gives a wrong shape without an error: hollowing a part with an inside corner next
to a slanted, opened wall can come out about 1% too light. The cases below are refused, or their
rates withheld.

- Some exact contacts. In a random test of small parts on a whole-number grid 7% were
  refused. Most are a ring that touches a flat face along a circle or at an edge.
- A fillet that has to roll from one wall onto the next, and equal pipes whose four
  fillets narrow to a point.
- Freeform surfaces with a side pinched to a point, and two features that share one
  freeform face. Loft sections with different numbers of corners.
- Shells and offsets of walls that are tangent on only a part of their common edge.
- Sweeps with a corner next to an arc or a curve, sweeps around a closed path that twist or
  change their size, and rounding the edge of a freeform wall by more than about half the radius
  at which the wall bends.
- Uneven scaling of balls, rings and cones with a tip.
- Blends where more than three edges meet, blends of different sizes that share a
  corner in other ways than above, a radius larger than the wall it rolls on, and an offset that removes edges.
- Opening a shell at a face that is rounded off already, and shells of parts whose
  corners are all chamfered.
- Moved faces and draft angles that add or remove an edge, and draft angles on balls and rings.
- At corners that are not square, three chamfers end on a flat facet. Open CASCADE
  fits a curved patch there, so those parts are checked by rebuilds only.
- In STEP files: solids made of flat facets only, open sheets, freeform surfaces that are pinched or
  that close both ways, and faces that touch along an edge at almost no angle.
- Part of a turn of an arc that ends on its axis, and a cut exactly along the axis of a surface
  with poles.
- Rates to either side where balls, rings or freeform faces lie on each other, and where
  two round faces of one radius shift sideways. They stay withheld.
- Warnings about solids that are hidden inside a part or do not cut it yet. Only faces of
  the part itself count.
