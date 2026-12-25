# Method

This page describes how SolidGrad represents a solid, how it makes discrete decisions, and how it
computes derivatives. The method is implemented in
[`solidgrad-kernel`](../../crates/solidgrad-kernel/), a Rust library with no dependencies.
[`solidgrad-core`](../../crates/solidgrad-core/src/evaluate.rs) evaluates Python programs on it, and
[`solidgrad-py`](../../crates/solidgrad-py/) connects it to Python. See [Results](../results.md) for
the evaluation and the [user guide](../guide.md) for the Python API.

**Contents.** [Overview](#overview) · [Representation](#representation) ·
[Error-bounded decisions](#error-bounded-decisions) · [Derivatives](#derivatives) ·
[Boolean operations](#boolean-operations) · [Contact and one-sided derivatives](#contact-and-one-sided-derivatives) ·
[Tolerances](#tolerances) · [Construction](#construction) · [Reading STEP files](#reading-step-files) ·
[Fillets and chamfers](#fillets-and-chamfers) ·
[Offsets, shells and draft](#offsets-shells-and-draft) · [Meshing](#meshing) · [Distances](#distances) ·
[Cross-sections](#cross-sections) · [Python interface](#python-interface) · [Limitations](#limitations) · [References](#references)

## Overview

A program with design parameters $p$ defines a solid, bounded by surfaces $S_i(u, v; p)$ with unit normals
$n_i$. The goal is to compute the solid, its integral properties and its mesh, together with their
derivatives with respect to $p$. The method follows four principles.

1. **Implicit definition.** An edge is the set of points where two surfaces meet. Its shape and its
   derivatives both follow from this definition.
2. **Error-bounded decisions.** Discrete questions, such as whether two faces touch, are answered with
   error bounds. Derivatives never pass through them.
3. **One method for all surfaces.** Every pair of surfaces can go through the same intersection method.
   Simple pairs, such as two planes, have a direct formula as a shortcut.
4. **Refusal instead of approximation.** What cannot be decided is refused, with a reason.

## Representation

**Surfaces.** A surface is one generic function, `point<T>(u, v)`, defined for any scalar type `T`. For a point
$x$, `project(x)` returns the closest point on the surface, its normal $n(x)$ and the signed distance $d(x)$.
`normal_change(x, r)` returns a bound $\Delta(x, r)$ on how far that normal can turn within a ball of
radius $r$ around $x$. The general intersection method uses only these functions.

**Freeform surfaces.** A freeform surface is a B-spline net, divided into pieces. Bézier control points give
each piece a box that contains it, a cone that contains its normals, and a bound on its curvature. The closest
point is found by discarding pieces that are too far away, so it is the closest on the whole surface and
not only locally. Along an edge, each search starts from the point before it. Where this cannot be guaranteed, the surface returns a lower bound on the distance and marks its
normal as unknown, and the caller divides further. The surface continues up to 10% past its edges, so that
its neighbors cross it cleanly. It continues less where a curve that starts slowly would turn back over itself.
Control points can have weights $w$. The cone of normals is then bounded from the tangents times $w^2$, which are
again polynomials.

**Edges and vertices.** An edge is defined by its two surfaces. A cubic Hermite curve with a measured tolerance
is stored as an approximation. To evaluate the edge, a point of this curve is solved back onto both
surfaces. A vertex is the point where an edge meets a third surface.

**Faces.** A face is a surface, a side, and loops of directed edges. A cylinder has no seam edge, and a full
circle is an edge without a vertex.

**Identity.** Every surface records the feature and the role that created it, such as `drill/side`. Faces and
edges are named after their surfaces.

## Error-bounded decisions

A signed distance changes by at most the distance travelled. Sphere tracing uses the same property to render
implicit surfaces [1]. Here it decides where two surfaces $A$ and $B$ can meet. Space is divided into
boxes, and each box is enclosed in a ball with center $c$ and radius $r$.

**Rejection.** The box cannot contain an intersection if either surface is out of reach:

```math
|d_A(c)| > r \quad \text{or} \quad |d_B(c)| > r.
```

**Nearly parallel surfaces.** Let $\sigma = \pm 1$ be the sign of $n_A \cdot n_B$ at $c$. The difference
of the two distances changes slowly where the normals agree, so the surfaces do not meet in the ball if

```math
|d_A(c) - \sigma \, d_B(c)| > r \left( \lVert n_A - \sigma \, n_B \rVert + \Delta_A(c, r) + \Delta_B(c, r) \right).
```

**Acceptance.** The surfaces cross cleanly if their normals turn too little to become parallel:

```math
\sqrt{\Delta_A(c, 3r)^2 + \Delta_B(c, 3r)^2} < 0.3 \, \sqrt{1 - |n_A \cdot n_B|}.
```

The right-hand root is the smallest singular value of the matrix with columns $n_A$ and $n_B$. When the
condition holds, the intersection inside the ball is at most a single arc, with no hidden loop.

**Subdivision.** Any other box is split. A box that is still undecided at the smallest size is
reported as tangent or coincident, with its location.

Similar bounds isolate the points where an edge crosses a surface, and drive the test for whether a point is
inside a solid. They are evaluated in ordinary floating point with a safety margin, and not in interval
arithmetic. The decisions are therefore error-bounded, but not formally proven.

## Derivatives

**Construction.** Construction steps run on numbers that carry derivatives (forward-mode automatic
differentiation). New construction operations therefore need no derivative rules of their own.

**Edges and vertices.** At fixed $(u, v)$, surface $i$ moves along its normal at the rate
$v_i = n_i \cdot \partial S_i / \partial p$. A point $x$ on an edge must stay on both surfaces, and a vertex
on all three. By the implicit function theorem,

```math
n_i \cdot \frac{\partial x}{\partial p} = v_i \quad \text{for every surface } i \text{ through } x.
```

This linear system is solved at the final point. The iterations that found the point are not
differentiated.

**Integral properties.** Volume and moments are differentiated as integrals over the moving faces [2]. For a
fixed function $f$ over a solid $\Omega$ whose boundary moves at normal velocity $v_n$,

```math
\frac{d}{dp} \int_{\Omega} f \, dV = \int_{\partial \Omega} f \, v_n \, dA.
```

The area of a face $F$ changes as the face stretches and as its edges slide:

```math
\frac{d}{dp} \, |F| = \int_{F} v_n \, \nabla \cdot n \, dA + \oint_{\partial F} w \, ds,
```

where $w$ is the outward rate of the boundary within the surface.

**Reverse mode.** One pass over the faces collects the derivative of each property with respect to every number that
defines a surface. The derivatives from construction are then applied once. An additional design parameter therefore
does not need another pass over the geometry.

**Quadrature.** Integrals over a face become integrals along its edges. Each stretch of an edge takes three, five or eight
Gauss points, depending on how unevenly the tangent, the normal and the speed change along it. In a sample of
120 parts with freeform walls, volume and area stayed within about $10^{-10}$ of those with 41 points.

## Boolean operations

A Boolean operation combines two solids in five steps.

1. **Coincident surfaces.** Surfaces that coincide are given one shared identity, so that later steps never
   compare two copies of the same plane or cylinder. Two freeform walls are recognized as one also where only their
   continuations overlap, such as the same outline extruded at two heights. Where they differ slightly, within the fit in use, the
   one is kept for which the least has to move: distances are weighted by the area of the faces.
2. **Vertices.** Each edge is intersected with the faces of the other solid. Each hit is one shared vertex.
3. **Curves.** Each pair of surfaces is traced once. Where straight lines of one direction make up a surface, the
   search starts from the points at which a plane cuts them, so its cost does not depend on how low the wall is. These curves, and all existing edges, are cut at
   every vertex that lies on them.
4. **Classification.** On each piece, the wedges of material that both solids have around it are listed and
   combined. If two faces remain, the piece is an edge. If one surface continues through, there is no edge.
   Four or more faces mean that bodies of material touch along a line, and each body gets its own edge there.
5. **Assembly.** Pieces that continue each other smoothly are joined and linked into loops, and the loops are
   grouped into faces.

Classification has no separate rule for flush or touching faces. Where two faces leave an edge at the same
angle, their curvature decides which one is on the outside.

## Contact and one-sided derivatives

**Tangent faces.** Two faces that are tangent along an edge cannot define it. The edge keeps the pair of
surfaces that first defined it, and records the two faces that it separates. A measured distance
around such an edge bounds the region in which the gap can only grow, so no further search is needed there.

**Junctions.** Two surfaces can also be tangent at a single point, as in a tee of two pipes with equal
radii. Around that point, the gap between them is approximately a quadratic form in the tangent plane,

```math
g(t) \approx \tfrac{1}{2} \, t^{\top} H \, t,
```

where $H$ is the difference between the curvatures of the two surfaces. The kernel solves for the point and
makes it a vertex. The curves through it leave in the directions where $t^{\top} H t = 0$. If there are
none, the solids touch only at that point, and the topology does not change. If two such directions are the same,
the curves leave side by side, and are followed back to the point from where they are apart.

**Tips.** A cone, a ring that crosses its axis and a turned curve that reaches it have a point without a single
normal. Curves leave such a point where its opening meets the other surface. Walls that run from the axis to the axis
are divided in two, so that a face has a corner at only one end. Where an edge runs over a round end of a turned
curve, it is divided there.

**Line and point contact.** Surfaces can touch along a line, and an edge can graze a face. Neither contact
defines its own line or point. An auxiliary surface perpendicular to the contact defines it instead, and
moves with the parameters. Crossings that are no further apart than the tolerance count as one contact. Where a corner
of one solid only touches the other solid, it is placed by examining its surroundings. Surfaces that almost touch
along a line are followed in steps that cannot end on the other side of that line.

**One-sided derivatives.** Where faces are flush, increasing and decreasing a parameter can give different
rates. Suppose that a union joins two solids that share a face region $R$, facing the same way, with normal
velocities $v_1$ and $v_2$. The region then contributes

```math
\frac{dV}{dp^{+}} = \int_{R} \max(v_1, v_2) \, dA, \qquad
\frac{dV}{dp^{-}} = \int_{R} \min(v_1, v_2) \, dA.
```

If the two differ, the gradient entry is `None` and `sides` holds both rates. In general, they are
computed from the solids that the part was made from, whose own rates all exist:

1. Surfaces that lie on each other form a sheet. The sheet is divided along every curve where one of
   the solids changes.
2. Within one part of the sheet, the solids are half spaces stacked along the normal. Their order while they
   move determines which face bounds the result. Its rate is integrated over that part.
3. Along each curve, the area also changes by the length that the surrounding faces gain or lose in the
   plane perpendicular to it.

If both rates agree, they are the derivative. When several parameters move together, the volume can change
by more or less than the sum of the separate effects, so `slope` gives the rate in any single direction. The
part is never rebuilt to estimate a rate. As a check, the parts of a sheet must close, must cover what the
faces of the result cover, and must preserve volume and area when the whole part is translated. Otherwise the
rate stays `None`.

**Area at a contact.** Where two surfaces are tangent and both or neither remain in the result, moving them
apart by $h$ changes the area on one side only, or in proportion to $h \log h$ if they also cross there. In the first
case `sides` holds both rates, from the curvatures at the contact. In the second the derivative of the area is
`None` on both sides, while that of the volume exists. The rate is also `None` where the area jumps because a gap
opens.

**Sideways shifts.** Where two round faces of one radius lie on each other and one shifts sideways, the gap between
them follows the angle between the normal and the shift. The rates are then integrated separately where each face is on
top. The same holds for balls, rings and freeform faces.

**Changes of topology.** `gaps` lists the distances between faces that do not touch and the remaining length
of each edge, with their rates. The first of these to reach zero as a parameter moves identifies the
faces that meet. In Python, `shape_changes` follows it to the exact value by rebuilding the part along the way.

## Tolerances

Tolerances are relative to the size of the model. Points within $10^{-9}$ coincide, and points more than
$10^{-7}$ apart do not. What lies in between is taken as drawn: everything more than $10^{-9}$ apart is kept apart,
and the part must pass all checks that way. A part of rounded dimensions can then have slivers and slits that the
drawing did not mean, and `near_misses` is true for it.

**Looser fit.** To close such slits instead, ask for a looser fit.
`model.compile(part, fit=1e-6)` in Python, or `with_fit(limit, make)` in Rust, lets gaps up to a limit
count as closed, but only where the part cannot be built otherwise. The limit is at most $5 \times 10^{-6}$ of the size of the part.
Values and derivatives can be off by about that share, and `handle.fit` reports what was used. In Rust, `align`
closes gaps in a sketch beforehand, up to a given limit. If the part is still refused, closing them only as far as
`fit_now()`, the fit that `with_fit` is trying, stays closer to the drawing and can succeed.

## Construction

Extrusions, revolves, lofts, sweeps, helices and non-uniform scaling only place surfaces and name the
edges between them. Their dimensions carry derivatives, so none of them has a derivative rule.

**Sketch curves.** The side of a sketch can be a B-spline of any degree. Extruding it gives an exact freeform wall.
If it is revolved, swept or slanted, it is handled by the same code as other freeform faces. An ellipse is such a B-spline too, with one piece of degree seven
for every 15 degrees. It follows the ellipse to about $2 \times 10^{-11}$ of its size and has exact end points.
A curve that stands still at an end, because two poles agree there, is described again by a parameter that does not.

Outlines may not cross. Under a looser fit, a hole that crosses the outline by no more than rounded coordinates
explain is accepted and cut from the solid. Two sides may leave a corner at any angle, as long as they part.

**Text.** The outlines of a glyph become sketches. An outline bounds the letter where the winding number is zero
on one side only, so outlines may overlap.

**Profiles side by side.** Drawings often divide one region into several profiles that share sides. `unite` joins them in
the sketch, where a shared side disappears, so no walls have to be joined in space. Profiles that overlap, or whose
shared sides separate when a dimension changes, stay apart.

**Lofts.** Corresponding sides of the sections are first written on common knots. A ruled loft joins the
control points of neighboring sections by straight lines. A smooth loft interpolates each row of control
points with a cubic curve of continuous curvature, spaced by the distance between the sections. Arcs in
curved lofts are followed to about $2 \times 10^{-11}$ of their radius. A section without corners takes them
from its neighbor, at the points that face them. Two sections with different numbers of corners divide each
other in the same way. If two corners happen to face each other, the rate of the area is withheld for every
parameter that separates them.

**Self-intersection of lofts.** Before a loft is accepted, its walls are divided into Bézier pieces. Two
pieces are clear of each other if a plane separates their control points. Neighboring pieces are clear if
every step around the loft and along it leads onwards. This includes pieces with only a narrow strip between them, taken
together with that strip. Other pairs are divided again, and what remains
undecided at the end is refused.

**Sweeps.** A sweep carries an outline along lines, arcs and cubic curves. The frame of the outline follows
the path without rotating about it, as in Bishop's frame [3]. Along a cubic with unit tangent $t(s)$, the
frame is turned from $t_0 = t(0)$ to $t(s)$ by the smallest rotation. The twist that this
would introduce is corrected by the angle

```math
\theta(s) = \int_0^s \frac{t_0 \cdot (t \times t')}{1 + t_0 \cdot t} \, ds.
```

Because the angle is an integral, it carries derivatives like any other quantity. On a closed path, the remaining
rotation is spread evenly, so that the ends meet. A twist around a closed path has to bring the outline back onto
itself, as a quarter turn does for a square.

- **Walls.** A wall is a plane, cylinder, cone, torus or sphere where possible. Otherwise it is fitted to
  $10^{-11}$ of the size of the sweep. The edges lie where the walls meet.
- **Corners.** Where two lines meet, both sides end on the plane halfway between them. Beside an arc or a curve the
  outline goes straight on from both ends, up to that plane on the outer side. On the inner side the walls
  end where they meet. If they do not meet cleanly, because the outline changes along the path or the path
  leaves its plane there, both sides end on the plane halfway.
- **Self-intersection.** A path that bends more sharply than the width of the outline allows is refused.
  Pairs of stretches are divided until they are clearly apart, or clearly form one tube that does not
  fold. If neither can be shown, the sweep is refused.
- **Parameterization.** Points of a wall keep their share of each stretch between two given points of the
  path. With a share of the whole length, they would slide whenever one given point moves.

## Reading STEP files

A STEP file stores faces, each with a surface and an outline of curves. The curves are only as exact as the
program that wrote them, often $10^{-3}$ to $10^{-6}$ mm. The surfaces are taken as they are, and everything else is
computed again from them.

- **Edges.** An edge is where the surfaces of its two faces meet. The curve in the file only selects a part of
  that intersection. Seams, and edges between two faces on one surface, are dropped. Where two faces are
  tangent, the curve gives a third surface that crosses both along the edge. The same holds where they pass
  each other so flatly that the file's curve lies on both but their intersection is elsewhere.
- **Facets.** Faces given by their corners alone are planes, and two of them share an edge between the same
  corners. Edges and faces of no size are left out.
- **Vertices.** A vertex is where three of the surfaces around it meet. If these cross at a small angle, a
  plane across the edge keeps the vertex near the point in the file.
- **Sides.** The outline of a face and its stated direction should agree on where the material is, but files
  break this rule. If they disagree, the neighboring faces decide. On a sphere or a torus the stated direction does.
- **Tolerance.** The usual tolerance is tried first, then looser ones up to $5 \times 10^{-6}$ of the size of the
  part. A solid whose surfaces miss each other by more is refused.
- **Checks.** Every edge needs exactly two faces, and every solid passes the same checks as a constructed one. Each
  solid is read or refused by itself, with the number of the entity at fault.

Units, assemblies, repeated parts and mirrored placements are followed. A solid that was read has no parameters
of its own, but later operations on it carry derivatives.

## Fillets and chamfers

A fillet is the surface left by a rolling ball. The formulation is closely related to offsetting [4].

1. **Path.** The center $c$ of a ball of radius $r$ stays at distance $r$ from both walls,
   $d_1(c) = d_2(c) = r$, measured towards the side of the ball. This is an ordinary intersection of two offset surfaces, so the
   walls can be of any type. A chamfer uses the edge itself.
2. **Contact points.** The ball touches wall $i$ at $x_i = c - r n_i(c)$. These points and their
   derivatives follow from the implicit rule used for edges.
3. **Blend surface.** If the walls are straight or turn about one axis, the blend is an exact cylinder, plane,
   torus or cone. Otherwise a spline is fitted to the arcs until it is within $10^{-11}$ of the size of the part.
   Its control points carry the derivatives.
4. **Contact lines.** A blend meets a wall smoothly, so the two do not define their common edge. A surface
   perpendicular to the contact line defines it together with the wall.
5. **Corners.** Three fillets at a corner end on a sphere, and three chamfers on a flat facet. Two blends
   meet along their own intersection, and a blend that ends at a face is cut by it. Edges that continue
   smoothly are blended together. Where more than three fillets meet, the ball rests on three walls at a time.
   Each such place leaves part of a sphere, and between two places the ball rolls on walls that share no edge.
   Chamfers there need one flat facet that fits all of them.
6. **Reentrant corners.** A blend that runs past a corner pointing into the wall continues to where the ball
   leaves the wall. On an arc with the same radius as the ball, the ball turns in place and leaves part of a sphere.
7. **Several sizes.** `blended_each` applies several sizes at once. At a corner of three edges, one may stay
   sharp. Of three fillets, two need the same radius. The larger ones are applied first, and the ball of the smaller
   ones follows the edges that they leave. Three chamfers of any size share the flat facet through the points where
   their contact lines cross.
8. **Varying radius and two lengths.** A radius can follow a smooth curve over the fraction of the edge's length.
   The path is then no longer where two offset walls meet, so the center is found in the plane perpendicular to the
   edge at each point. Three such fillets need the same radius at their corner. The radius changes from where the ball
   leaves the corner, with no slope there. Around an edge without ends the curve starts beside a given point.
   A chamfer with two lengths uses one length for each wall.
9. **Past the end of a wall.** Where a wall ends, the ball rolls on over a wall that continues it smoothly, or turns
   around the sharp edge at its end. Every stretch with the same two supports is one blend. The space between each
   blend and its walls becomes a small solid, which is united with the part or cut from it.
   Three such blends can end on a common ball at a corner. Two that meet at a corner whose third edge stays
   sharp and bends the other way end at the plane halfway between them, if the walls are flat. Where an edge
   follows an arc no larger than the ball, the blend is the section between its walls turned about the arc's
   axis. The edges of a part are blended in groups that share corners, and only a group that needs these
   small solids uses them.
   Such a blend may run into a hole or another edge, and equals the blend made before that hole was cut. Two of
   these blends that run into each other are refused, and so are three such chamfers at one corner.
   Where the next wall at the end of an edge turns away by less than 0.1 radians, a chamfer runs on until it leaves
   the part there. At a larger angle that wall ends it. Between a flat and a round wall at such a small angle a fillet
   can be refused.
10. **Points.** Where equal pipes cross, their walls are tangent at a point, and both contact lines run into it.
   The blend is fitted there as a wider arc, which stays regular. Close to the point, directions are extrapolated
   along the path. A parameter that changes only one of the pipes has no rate.

The same procedure applies to all walls, whichever operation created them.

## Offsets, shells and draft

**Offsets.** An offset moves every face along its normal. First all edges are kept and follow to where the moved
faces meet. Freeform faces are fitted again.

**Edges that come or go.** If that fails, the faces move one after the other. Each face passes through a room, a
solid between its old and its new place that ends on the faces beside it. The room is joined to the part on the way
out and cut from it on the way in. A feature that moves as a whole, such as a hole, is closed first and made again in
its new place. A face can be cut away before its turn although its own move would bring it back. The corners and
edges of the result show this, since they then lie in the room of a face. The next attempt moves that face first, and
smaller steps are tried after that. An offset is also compared with the part that it came from. No edge may lie where
the faces below it have passed, and each face beside an edge must come from one below it. If no order passes the
checks, the offset is refused.

**Walls that become tangent.** Along the edge between a square and a circle in a loft, the walls cross at the square
and are tangent at the circle. Such an edge moves within a ruled surface from its old place $p$ to its new one $q$, in
the plane across the edge where $d_1(q) = d_2(q) = t$. The second equation is replaced by $(d_2 - d_1)/\theta = 0$, with
the angle $\theta$ between the walls, which keeps a limit where they become tangent.

**Curved walls that end too soon.** A polynomial means little past its last knot, so a freeform wall has only a
narrow margin around its face. If a neighbor moves out further than that, the wall gets a straight piece at its end, in
the direction in which it arrives there.

**Shells.** A shell subtracts the inward offset, extended outwards through the open faces. An open face at the bottom
of a slot or a pocket has walls beside it that the extension would cut, so there the offset ends on the face.

**Edges of chamfers.** Two faces that cross define their common edge themselves. Only where they are tangent does the
perpendicular surface of the blend define it, and that surface does not move with the offset.

**Moved faces and draft.** The selected faces are given new surfaces, and edges and vertices follow to
where those meet. For a draft angle,

- a flat wall turns about its line on the neutral plane,
- a round wall along the pull direction becomes a cone,
- a ball, or a ring around the pull direction, becomes the cone through its circle in the neutral plane, and
- any other wall becomes the ruled surface whose lines all lean by the angle and start on its curve in the neutral
  plane. It is fitted, and carries all derivatives.

Where an edge comes or goes, the faces move one after the other here too.

**Validity.** The resulting solid is checked again. No edge may run into another face. A line across a face must
enter and leave it alternately, which detects inverted faces and holes that have left their face. Curved faces
must not cross in a loop that meets no edge, and separate parts and cavities must stay on their own side. The
[guide](../guide.md#change-faces) shows how to use these operations.

## Meshing

**Vertex placement.** Mesh points on an edge divide its length into equal fractions. Points inside a face
are midpoints in the coordinates of the surface. Both rules are smooth, so every mesh point has a derivative, which is the
derivative of rebuilding the mesh.

**Forward and reverse mode.** The derivatives are stored as one list of linear steps. Read forwards, it gives
the motion for one parameter. Read backwards, it gives all gradients at once.

**Consistent connectivity.** Two meshes with the same connectivity can be compared point by point. Where two
ways to divide a face are equally good, the choice depends only on the order of its points, so it does not
flicker as a dimension changes. An existing mesh can also be placed on a solid that has other dimensions and the
same faces.

**Refinement.** Where a face bends much more in one place, the edge there gets more points by halving equal
parts, so the fractions stay fixed as a dimension changes. A flat freeform face still gets interior points,
because an optimizer needs to see how it would bend. Every triangle must face the way its normals do. If one
does not, as in a very thin curved web, the edges around that face get more points.

**Accuracy.** With a fixed number of points, the mesh cuts across curves. The derivatives of its points are exact,
but the derivative of the enclosed volume is off by about 1% for a fillet with 48 segments, and by much more where
a cut grazes a wall. Losses on volume, centroid or inertia should use the measurements of the solid itself.

## Distances

**Definition.** Every distance is the length of a shortest line between two features, which are faces, edges
or vertices. The bounding box is the distance to planes beyond the part, and a wall thickness is the length
of a line through the material.

**Search.** A tree of mesh pieces gives the candidates, nearest first. Each piece carries an allowance for how
far the exact surface can be from it. This allowance is estimated, not proven. Newton's method then makes the
line perpendicular to both exact features. The line counts only if its ends lie on the trimmed faces.

**Derivative.** Let the line run from $a$ to $b$ in the unit direction $m$. Sliding an end along its
feature does not change the length to first order, so

```math
\frac{\partial}{\partial p} \lVert b - a \rVert = m \cdot \left( \frac{\partial b}{\partial p} - \frac{\partial a}{\partial p} \right),
```

where each point moves with its feature. If equally short lines have different rates, or the length is zero,
the derivative is withheld.

## Cross-sections

A block on one side of the plane is intersected with the solid, and the new faces are the section. Its area,
centroid and second moments are integrals along its edges. If the boundary moves outwards within the plane at the
rate $w$, then

```math
\frac{d}{dp} \int_{A} f \, dA = \int_{A} \frac{\partial f}{\partial p} \, dA + \oint_{\partial A} f \, w \, ds.
```

The rate $w$ follows from the wall and the plane that meet there. A plane along an edge therefore gives an area
without a derivative, and a plane on a face is refused.

## Python interface

**Placement.** The position of a part is stored separately from its shape, so a part far from the origin is as
accurate as one near it.

**Undefined gradients.** Every capture can provide gradients. Requesting a gradient that does not exist raises an
error that names the parameter and the two sides that separate.

**Sketch constraints.** Constraints are solved before any geometry is built, by
[one method for every equation](../decisions/0004-sketch-constraints.md). The geometry core receives
only the solved coordinates and their derivatives.

**Fixed connectivity.** A capture can be evaluated at other dimensions with the same triangles. If the part would
then be connected differently, or a triangle would flip, this is an error, and the optimizer takes a
shorter step.

## Limitations

The following are refused, or their derivatives withheld.

- Rare exact contacts. In a random test of 8,000 small parts on a whole-number grid 2 were refused. Both have a
  ring that exactly fits another round face.
- Freeform walls that lie within about $10^{-5}$ of each other but not on each other, and those that agree along
  a part of their length only.
- Fillets of three different radii at one corner, which have no single shape. Fillets of different sizes where
  more than three edges meet, and chamfers there that no flat facet fits.
- A varying radius where more than three edges meet, or where a fillet has to roll onto the next wall. Chamfers
  and partly round blends where equal pipes cross.
- Rounding the edge of a freeform wall by more than about 85% of the radius at which the wall bends
  towards the ball.
- Shells and offsets of freeform faces with a sharp tip.
- Uneven scaling of a cone with faces on both sides of its tip, and of a ring that only touches its axis.
- Offsets, shells and moved faces that change edges in ways that the check above cannot confirm, such as walls
  that part again after they met, or two moved features whose order makes a difference.
- Draft angles on a ball that is round at its top, and on a ring that crosses the neutral plane twice.
- At corners that are not square, three chamfers end on a flat facet, by choice. Open CASCADE
  fits a curved patch there, so those parts are checked by rebuilds only.
- In STEP files: open sheets, solids that touch themselves along an edge, files whose edges are further
  from their faces than the loosest fit, and faces of a ring with a corner at both of its poles.
- Some rates of the area that exist, at contacts where several of the cases above come together. Of 3,600 in a
  random test 8 were withheld.
- Warnings about solids that are hidden inside a part or do not cut it yet. Only faces of
  the part itself count.

## References

1. J. C. Hart. [Sphere tracing: A geometric method for the antialiased ray tracing of implicit surfaces](https://link.springer.com/doi/10.1007/s003710050084). *The Visual Computer*, 12(10):527–545, 1996.
2. M. C. Delfour and J.-P. Zolésio. *Shapes and Geometries: Metrics, Analysis, Differential Calculus, and Optimization*. 2nd edition, SIAM, 2011.
3. R. L. Bishop. There is more than one way to frame a curve. *The American Mathematical Monthly*, 82(3):246–251, 1975.
4. J. R. Rossignac and A. A. G. Requicha. [Offsetting operations in solid modelling](https://faculty.cc.gatech.edu/~jarek/papers/Offsets.pdf). *Computer Aided Geometric Design*, 3(2):129–148, 1986.
