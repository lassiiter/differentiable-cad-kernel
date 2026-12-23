# Geometry core

Status: `crates/solidgrad-kernel` is the only geometry core. It
does Booleans, sketches, extrusions, revolves, lofts, sweeps, uneven scaling, fillets,
chamfers, shells, meshes, exact properties and STEP export, and every Python program
runs on it. It has no dependencies. The core that came from vcad was
deleted when this one was merged into `main` on 2026-12-22. Below, "current kernel" means that old core.

## Success criteria, set before implementation

Two parts must pass: a slanted hole through a plate, which the current kernel
refuses, and a pipe tee, which it builds with a 728-edge polyline.

1. **Clean edges.** One edge per real curve. Compare with Open CASCADE after
   discounting its seam edges, which this core does not need.
2. **Volume.** Relative error at most 1e-8 against a closed form or an
   independent integral, and agreement with Open CASCADE to its own accuracy.
3. **Gradients.** Every design parameter, not only the radius. Relative error at
   most 1e-6 against central differences of Open CASCADE rebuilds. Surface area
   is included because, unlike volume, its rate depends on how edges move.
4. **No special cases.** No type or field named after a feature or a surface
   pair, and no branch in the intersection or Boolean code on a surface type.
5. **Honest refusal.** Input the core cannot decide returns an error.

Parts that were not used to develop the code are run once it passes, and their
results are reported whether or not they succeed.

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
  continues 10% past its edges, so that its neighbours cross it cleanly.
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

## Construction

Extrusions, revolves, lofts, pipes, helices and uneven scaling only place surfaces and
name the edges between them. Their dimensions carry derivatives, so none of them has
a gradient rule.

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

## Python

Programs did not change. `crates/solidgrad-core` evaluates them. A part carries its place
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

- Some exact contacts. In a random test of small parts on a whole-number grid 7% were
  refused. Most are a ring that touches a flat face along a circle or at an edge.
- A fillet that has to roll from one wall onto the next, and equal pipes whose four
  fillets narrow to a point.
- Freeform surfaces with weights or pinched sides, and two features that share one
  freeform face. Curved loft sections.
- Uneven scaling of balls, rings and cones with a tip.
- Blends where more than three edges meet, blends of different sizes that share a
  corner in other ways than above, a radius larger than the wall it rolls on, and an offset that removes edges.
- Opening a shell at a face that is rounded off already, and shells of parts whose
  corners are all chamfered.
- At corners that are not square, three chamfers end on a flat facet. Open CASCADE
  fits a curved patch there, so those parts are checked by rebuilds only.
- Reading STEP files. The old core had a reader that only Rust programs could use.
- Rates to either side where balls, rings or freeform faces lie on each other, and where
  two round faces of one radius shift sideways. They stay withheld.
- Warnings about solids that are hidden inside a part or do not cut it yet. Only faces of
  the part itself count.

## Results: rates where faces line up

Every rate was compared with rebuilt parts, which the method never sees.

| | Rates to one side | Wrong | Withheld though they seem to exist |
| --- | --- | --- | --- |
| 80 designs from a public CAD data set, shared dimensions | 3,192 | 0 | 12 |
| The same designs, separate dimensions | 3,912 | 0 | 12 |
| 339 random parts on a whole-number grid | 44,139 | 0 | 508 |

The 1,808 parts from Open CASCADE's tests and the gate that build give the same values and
gradients as before. Of the 2,586 derivatives that were withheld there, 662 are now given.
Rebuilding to each side of them gave 1,082 references, which all agree. The other 242
could not be rebuilt.

The references are the old build of this core and, for the designs, Open CASCADE. The
random parts also move several parameters at once. Three of them first gave wrong area
rates. One was wrong before this step too: a rod that touches another from inside, cut
exactly along that line. It is now flagged. Those rates stay withheld.

Measuring such a part takes 13 ms in the median design and up to 1 s in the largest. Parts
without flush faces cost about what they did.

## Results: parts that were refused

The core refused 436 of 1,664 parts taken from Open CASCADE's own tests. Now it
refuses 3. None of the 1,664 is wrong.

| | Before | Now |
| --- | --- | --- |
| Correct | 1,028 | 1,421 |
| Close | 3 | 15 |
| A rate is missing | 195 | 224 |
| Refused | 436 | 3 |
| Wrong | 1 | 0 |
| No reference | 1 | 1 |

Of the 433 that were refused before, 392 are correct, 12 close, and 29 have a rate that the
core withholds although it may exist. Close means that Open CASCADE's own precision
does not settle the last digits. The one wrong part was `J3`, described below.

**Still refused.**

- `blend/simple/Q4`: the ball would have to roll from one wall onto the next.
- `blend/simple/X1`: the radius is 15 and the wall beside it has radius 10, so no ball
  touches both walls.
- `blend/bfuseblend/B6`: four fillets of equal pipes narrow to a point.

**A change of rule.** Material that touches only at a point or along a line used to be
refused by design. Many of the tests are such parts, so they are now built, with
separate edges and corners in the same place. Volume, area, mesh and STEP file are right.

**Where Open CASCADE is off.** `C8`, `D1`, `H8` and `H9` of `blend/simple` differ by up to
1.5%. Sampling points inside the parts agrees with this core: `C8` has volume 64,863 here,
64,860 ± 75 by sampling and 64,022 there. These four are scored against the core's own
rebuilds and not Open CASCADE. `C6` is off in the same way by 2e-6.

**Random checks.**

- All 449 parts of this kind that were refused or had no answer, changed five ways: 2,245 parts.
  2,196 match, 24 are refused, and 25 differ. These are always the five parts above.
- 7,975 random parts of two or three simple solids on a whole-number grid, so that sides
  touch exactly. 7,371 match, 558 are refused and 46 differ. For the 39 that differ by more
  than 2e-5, sampling agrees with this core each time. Open CASCADE often returns an
  empty or inside-out solid there.
- 2,085 volume and area rates of such parts match one-sided differences.

- 111 of 371 designs from a public CAD data set that the core refused before now build within
  6 seconds. All 111 match Open CASCADE to 1e-6. The rest are mostly near misses and tangent
  walls, and some are slow.

**Other checks.** The 151 gate parts keep their counts: 137 correct, 5 close, 8 alone, 1 refused,
none wrong. 1,051 Python tests and all Rust tests pass, and so do the rolling-ball and revolved
STEP checks. 55 Python tests changed. Nearly all expected a refusal for parts that touch, and
now check the value.

**Faults found and fixed on the way:**

- A ball resting on a slab at its own pole was dropped from a union without an error.
- After an edge touched a wall once, its later contacts were skipped.
- At a tangent crossing on the edge of a face, an area rate was given where none exists.
- STEP files of some balls with a corner pointing inwards were read back as the other side.
- Cutting could hang on freeform fillets that are extended past their ends.

The tests are `solids_that_touch_themselves_are_right`, `a_hole_can_touch_the_side`,
`a_blind_hole_can_end_at_the_wall`, `sectors_and_their_rounded_edges_are_right` and
`corners_of_mixed_fillets_are_right`, and the mesh tests cover the same parts.

## Results: faces that kept old coordinates

Rounding the flat end of a partial torus gave a wrong shape without an error. Open CASCADE's
test `blend/simple/J3` showed it: the volume was off by 0.3%.

Rings and balls turn their coordinates away from the part's edges (`clear_poles`). A blend or an
offset did this after its faces had worked out which part of the surface they cover, and that
answer was kept. Now `clear_poles` works it out again for each face whose surface it turned.

- **What was affected.** Blends and shells whose part has a face on a torus or a ball. Against
  closed forms and an independent integral, on random parts:

| Parts | Wrong before | Wrong now | Refused now |
| --- | --- | --- | --- |
| Rounded torus ends, 60 | 58 | 0 | 1 |
| Shelled torus parts, 60 | 3 | 0 | 1 |
| Balls cut flat, then rounded, 80 | 1 | 0 | 0 |
| Balls cut flat, then shelled, 80 | 1 | 0 | 0 |
| Balls cut flat, then bevelled, 80 | 0 | 0 | 0 |

- **A check for this kind of fault.** The outward area vectors of a closed solid add up to
  zero. `measure` now refuses a solid whose faces leave a gap. This check alone catches all 58
  torus ends. It cannot see a face that is wrong by a whole ball or ring, which leaves no gap.
- **What did not change.** The other 1,663 of Open CASCADE's tests, the 151 gate parts and 400
  changed tests give the same numbers to the last bit, or the same refusal. The gate's counts
  are unchanged, and none is wrong.

The tests are `rounded_torus_ends_match_an_independent_integral`,
`hollow_torus_parts_match_their_closed_forms`, `finished_cut_balls_do_not_depend_on_their_tilt`
and `rounded_cut_balls_are_meshed_whole`.

## Results: large parts

Each cut used to look at the whole part again, so a part with many cuts took time that grew
with the square of their number. Three changes ended that:

- **What a cut does not come near is kept.** An edge or a face whose box no face of the other
  solid touches stays or goes as a whole, along with how it was followed across its surface.
- **Lines and ellipses are found directly.** Two planes, a plane with a cylinder or a ball, and
  parallel cylinders need no search unless they are close to tangent. Cylinders and balls that
  are almost one are told apart by how far their axes or centres differ, not box by box.
- **Exact points are worked out last.** Stored curves and boxes rule most candidates out first.

Checked on 1,500 real designs from a public data set, 1,000 random ones and 500 complex ones:

| | Before | Now |
| --- | --- | --- |
| Time for all, four at once | 5,757 s | 64 s |
| Not done after 100 s | 41 | 0 |
| Slowest that builds | over 100 s | 2.6 s |
| Built | 1,210 | 1,221 |

- The 1,210 designs that built before have the same faces, edges and undefined rates, and
  values within 3e-13. The 11 new ones agree with Open CASCADE's volume.
- Of 210 timed designs, 198 now build and measure faster than in Open CASCADE, up from 173.
  In total they take 4.0 s against 13.3 s.
- The slowest that are left are refusals, up to 14 s, where a plane grazes a thin cylinder.

A cut that comes close must not change how the faces and edges are numbered either. That would
look like a change of shape. New edges come first, then those of each solid in their old order,
and a face that is kept is written down as if it had been found again. All 1,221 designs come out
with the same numbers when nothing is kept.

The rates where faces line up (above) add to these times: 24 s instead of 19 s for all 1,500
designs with gradients on four cores, and 3 s for the slowest part that builds.

A union of touching rods could lose one of them, because two edges that meet in one point were
taken for the same edge. They are now compared in three points.

The tests are `holes_can_be_cut_one_by_one`, `blocks_that_just_miss_stay_apart`,
`numbers_do_not_depend_on_how_close_a_cut_is` and `touching_rods_are_all_kept`.

## Results: rounded real designs

Designs in public data sets are drawn numbers rounded to six or seven digits. A line that
should end on an arc misses it by a little, and two walls that should be one lie side by side.
The core refuses such near misses, because it cannot know what was meant.

- **`with_fit(limit, make)`** lets the caller say that they were meant to meet. Gaps up to
  `limit`, a share of the part's size and at most 5e-6, then count as closed, but only where the
  part cannot be built otherwise. Values and rates can be off by about that share.
  `Solid::fit` says what was used. In Python it is `model.compile(part, fit=1e-6)` and
  `handle.fit`. **Nothing changes without it**: a near miss is still refused.
- **`align(profiles, within)`** puts the profiles of one sketch back together before they are
  extruded: corners that are almost one, arcs that almost share a circle, and corners that almost
  lie on a side. It gives the profiles back as drawn if an area would change by more than that.

Checked on the 1,500 designs from the section above and on 2,000 fresh ones, drawn before any
of this was run on them. "Complex" means at least four profiles and an arc or a circle. The
limit was 20 seconds a design.

| Designs that build | Before | Now, strict | Now, looser fit allowed |
| --- | --- | --- | --- |
| Known, random | 923 of 1,000 | 930 of 1,000 | 992 of 1,000 |
| Known, complex | 295 of 500 | 311 of 500 | 493 of 500 |
| Fresh, random | not run | 928 of 1,000 | 992 of 1,000 |
| Fresh, complex | not run | 666 of 1,000 | 976 of 1,000 |

The last column includes the strict ones. The strict numbers use the same rule as
"before", which is the core with fast large parts, under the same limit.

- **Volumes.** Of the 1,485 known designs that build, 1,470 match the reference to 1e-6 and 15 to
  1e-3, some of them no closer because the reference is not. Of the 1,968 fresh ones, 1,933 match
  Open CASCADE to 1e-6 and 11 to 1e-3. For the other 24 it has no usable answer. Ray sampling or
  polygons agree with all 24, to about 1e-3 or as closely as the sampling can tell.
- **Fresh is no longer unseen.** Once run, the fresh designs showed faults that were then fixed.
  At first 987 random and 951 complex ones were built.
- **Areas are not settled.** In about 170 fresh designs Open CASCADE's area is larger than this
  core's at equal volume, which would fit faces it leaves inside the part. An independent
  check of those areas is not finished.
- **Half circles stored the wrong way.** In 23 of the 3,500 designs a half circle bulges into the
  profile where it should bulge out. The start and end of a half circle do not tell. In 19 of
  them the part fails as stored, and in 4 its box is wrong. Turned back, all 23 build and agree with
  rays or polygons.
  Four are among the known 15 that fail, so with the data corrected 1,489 of 1,500 build. The table
  counts designs as stored.
- **Still failing.** 15 known and 32 fresh designs: near misses in several steps, a few that take
  longer than the limit, and the invalid profiles above.
- **Two parts lose rates.** Two of the 1,210 known designs that built before now join walls that are 2e-7
  apart in angle, with the looser fit. Their values move by at most 5e-8, and some rates are withheld.

**Faults found and fixed on the way:**

- A union of several equal rods that touch each other could lose one rod without an error.
- A hole that touches the outline at a corner was refused as being outside.
- Two walls that are almost in line and share an edge were refused.
- A hole whose rim passes the wall by a hair was cut inconsistently.

The tests are `touching_rods_are_all_kept`, `nearly_equal_rods_unite`, `rounded_drawings_are_built`,
`a_loose_fit_stays_with_its_part`, `rounded_profiles_of_one_sketch_unite`,
`walls_almost_in_line_can_share_an_edge`, `a_hole_can_touch_a_corner`,
`a_hairline_overlap_is_a_contact` and `tests/modeling/test_fit.py`.

## Results: real designs, second round

The same 3,500 designs, same limit of 20 seconds a design, looser fit allowed:

| Designs that build | Before | Now |
| --- | --- | --- |
| Known, random | 992 of 1,000 | 994 of 1,000 |
| Known, complex | 493 of 500 | 497 of 500 |
| Fresh, random | 992 of 1,000 | 996 of 1,000 |
| Fresh, complex | 976 of 1,000 | 981 of 1,000 |
| All of them together, in seconds | 545 | 196 |

No design is lost. Of the 1,491 known ones, 1,474 match the reference to 1e-6 and 17 to 1e-3.
Of the 1,977 fresh ones, 1,962 match Open CASCADE to 1e-6 and 11 to 1e-3. The other 4 were
compared with rays in the first round. The fresh designs are no longer unseen. Without a
looser fit 932 fresh random designs build, 4 more than before, and the other counts are the same.

With the four half circles turned back that the data has the wrong way, 1,495 of the 1,500
known designs build. The other five are near misses in several steps, two equal rods whose
axes are 1e-4 apart in angle, and one that takes 28 seconds.

- **Faster.** Faces and edges that cannot come near each other are no longer compared. How
  fast the gap between two walls can change is bounded from the walls themselves.
- **Near misses as drawn.** If no fit joins all the near misses of a part, `with_fit` takes
  the ones that are further apart than the fit as they are drawn.
- **Two wrong volumes, found by a test on another data set.** Neither
  gave an error.
  - An arc whose circle crosses the axis it is turned around was given the whole tube. The
    volume could even be negative. The surface now ends at its poles, in volumes, areas,
    rates, meshes and STEP files.
  - A block joined to a part with a ring that bulges by more than half a turn counted the
    ring twice.
  - `measure` now refuses a solid that is inside out.
- **STEP.** Such a surface is written as a turned arc, because Open CASCADE reads the
  degenerate torus of STEP as a whole one. It read 42 of these parts back, whole, cut and
  drilled, with the same volume.

**A test on other data.** 4,500 designs from Fusion 360, WHUCAD and other parts of DeepCAD, fits
up to 5e-6 allowed. "Before" is `main` without the changes above.

| Set | Before | Now |
| --- | --- | --- |
| Fusion 360 | 979 of 1,000 | 998 of 1,000 |
| Fusion 360, complex | 452 of 500 | 488 of 500 |
| WHUCAD | 825 of 1,000 | 902 of 1,000 |
| DeepCAD, random | 995 of 1,000 | 995 of 1,000 |
| DeepCAD, complex | 975 of 1,000 | 984 of 1,000 |

Of the 4,367 that build, 4,350 have the earlier volume or match Open CASCADE or NVIDIA's kernel
to 1e-6. One that built before, WHUCAD 100001816, is now refused. It is a cup whose outer round
cuts through the wall into the hollow, and its volume was wrong here and in both other kernels.
The other 17:

- 13 WHUCAD designs have blends that run past the face beside them, and the other kernels give no
  valid solid, or one that leaves material at a hole. Each was built a second time in Open
  CASCADE, every blend as a cut with a bar made for it, and agrees to 3e-10.
- Fusion 01009814 is 3.4e-6 from Open CASCADE, within the doubt of a check with rays.
- Fusion 01009290 is 1.3e-5 from Open CASCADE. It is a near miss, built with a fit of 5e-6.
- WHUCAD 100000499 is 7e-5 from Open CASCADE, whose solid is marked invalid. With only half of
  its symmetric edges rounded, both kernels agree to 1e-9 of the volume.
- DeepCAD 0075/00758925 has only a mesh to compare with, which is 2.6e-5 away.

**Blends of different width at a corner.** Two blended edges that meet at a corner can reach the
edge they leave at different heights. The longer one now goes on across the face beside it
until it meets the shorter one. Four WHUCAD designs need this, and all match Open CASCADE and
NVIDIA's kernel. `blends_of_different_width_meet_at_a_corner` checks it against the overlap of
two solids with one blend each. On a side 14 high that leans
by 1e-3 or less, so that the heights are nearly the same, the result is right or refused.

**Blends that run past the face beside them.** If the local rebuild of an edge is refused, a
straight edge between flat faces is blended by a Boolean with the bar between edge and blend. The
result is taken only if the blend is its one new face, the blend touches both walls, and what
is removed or filled is one piece. Otherwise the first refusal stands. A blend that runs over a
hole gives the same part as one drilled afterwards. Two rounds of half the thickness meet in one.
Four Python cases asked for a refusal here. They now ask for the right volume, or for that or a
refusal.

**Two more wrong volumes in `main`, without an error.** A hole or a pocket that lies wholly
inside what a blend removes was left behind, and a round could cut through a thin wall into the
hollow behind it. `blends_do_not_cover_other_parts` covers both. They are now refused or right.
Not checked: a closed ball-shaped void, which has no edges.

**Not covered:** part of a turn of an arc that ends on its axis, and a cut exactly along the
axis of a surface with poles. Both are refused.

The tests are `arcs_that_pass_their_axis_turn_right`, `arcs_that_end_on_their_axis_turn_right`,
`a_block_joins_a_part_with_a_bulging_ring`, `small_gaps_can_be_taken_as_drawn`,
`regions_without_area_are_dropped`, `a_wedge_between_plates_stays_open`,
`pointed_balls_are_written_with_their_poles`, `a_ball_can_be_drawn_on_either_side_of_its_axis`,
`a_rod_can_touch_a_slightly_larger_one_inside`, `thin_crescents_are_faces`,
`a_very_slight_slope_can_be_cut`, `a_tip_can_stand_on_a_face`,
`a_disc_can_touch_the_start_of_a_rounded_rim`,
`an_edge_rounds_beside_a_pocket_that_touches_the_floor`,
`blends_of_different_width_meet_at_a_corner`, `a_blend_can_run_over_a_hole`,
`a_chamfer_can_end_on_two_faces`, `two_rounds_can_use_up_a_face`,
`blends_that_miss_their_walls_are_refused`, `blends_do_not_cover_other_parts`, `a_face_can_touch_along_a_small_circle` and the
pointed balls in `tests/mesh.rs`.

## Results: real designs, third round

The same sets as in the second round, with a looser fit of up to 5e-6 allowed. "Before" is `main`
with the second round.

| Designs that build | Before | Now |
| --- | --- | --- |
| Fusion 360 | 998 of 1,000 | 999 of 1,000 |
| Fusion 360, complex | 488 of 500 | 499 of 500 |
| DeepCAD, complex | 984 of 1,000 | 986 of 1,000 |
| DeepCAD, random | 995 of 1,000 | 995 of 1,000 |
| WHUCAD | 902 of 1,000 | 902 of 1,000 |
| Fresh DeepCAD, complex | 980 of 1,000 | 986 of 1,000 |

No design is lost, and the known DeepCAD designs and the 1,664 parts from Open CASCADE's tests score
as before. Of 87 designs that the second round refused, 16 have a drawing with a half circle the wrong
way and 15 are from WHUCAD. Of the other 56, 32 build now. All with two agreeing references match
them to 4e-8, except one that is 3e-7 away. Several of the rest have outlines that cross themselves.
All these sets were used while fixing, so they are no test on unseen designs.

What was missing, none of it tied to a kind of surface:

- **Crossings that almost touch.** Two faces that cross at 5e-7 radians or more are followed. Below
  that they are one face within the fit, or refused. Edges that stay within the fit of each other are
  one edge, and a strip between them that is narrower than the fit is no face.
- **Faces around an edge** are put in order pair by pair, by angle first and bend second. An order
  that contradicts itself is refused.
- **Sketch corners.** Where a line almost runs along an arc, rounding can make them cross twice. The
  second crossing becomes the corner. Outlines may touch at corners.
- **Edges beside a face** count as clear of it once they are further away than the fit.

Two of these steps first had a side effect that the comparisons caught: exact contacts taken for
crossings, which hid that a derivative does not exist, and a thin cap that became a whole disc. Both
have tests.

The tests are `a_sketch_corner_can_cross_twice`, `a_slab_can_hug_a_rod`,
`equal_arcs_cross_again_on_the_far_side`, `one_flat_crossing_serves_two_cuts`,
`a_strip_too_narrow_for_a_face_is_left_out`, `a_disc_fits_into_a_rounded_corner`,
`outlines_can_touch_at_two_corners`, `an_edge_can_pass_just_beside_a_rod`,
`walls_can_cross_at_a_tiny_angle`, `the_search_for_a_hidden_crossing_ends` and
`a_thin_cap_stays_thin`.

## Results: retiring the old core

The 17 old Rust packages are gone. Python runs on `solidgrad-kernel` alone, through
`solidgrad-core` and `solidgrad-py`. Rust went from 205,000 lines to 18,000.

Checked on the finished code:

- The 151 gate parts: 137 correct, 5 close, 8 alone, 1 refused, none wrong. The table in
  the next section still holds.
- 1,374 random variants of the gate's blends, shells, lofts, helices, turned, stretched and
  freeform parts: 1,258 agree with Open CASCADE, 19 are close, 78 have no reference,
  19 are refused and none is wrong.
- 1,047 Python tests pass. Five need a GPU and were skipped. All Rust tests, the IDR
  programs, the rolling-ball check and the revolved STEP check pass.

The old tests were brought over by these rules. Tests of error wording, sampling counts and
seams, and probe statistics changed or went. Shapes the old core refused, and the new one
builds, are now checked for value. Rates of the mesh volume became rates of the solid's own
volume, which has no chord error.

They found faults in the new core that the gate had not: a failure on thin slices of a ring
and on lofts that twist back, slow cuts through steep freeform tops, slow fillets that
nearly touch, and bad triangles on paper-thin walls and pinched lofts. All are fixed.

Two behaviours differ:

- Spinning a round tool about its own axis moves the mesh points along the rim. The part's
  shape, volume and volume rates do not change. The old core kept those points still.
- Beside a very thin web, a tiny edit can change the number of mesh points as well as the
  triangles. `require_same_mesh_layout` still catches it.

Lost with the old core: reading STEP files and the other functions that only Rust programs
could call. Python never had them.

## Results: construction, fillets and shells

`validation/occt/gate.py` now has 151 parts. `alone` means that Open CASCADE could not
build the part, or uses another rule for its corners, and the core's own rebuilds
confirm the gradient. `close` means that Open CASCADE's fitted fillet differs by up to
1e-5 where the core agrees with its own rebuilds.

| Parts | Correct | Close | Alone | Refused | Wrong |
| --- | --- | --- | --- | --- | --- |
| Evaluation, 26 | 26 | 0 | 0 | 0 | 0 |
| Held-out, 14 | 14 | 0 | 0 | 0 | 0 |
| Freeform, 8, and extra, 6 | 14 | 0 | 0 | 0 | 0 |
| Turned, 11, lofts, 9, helices, 6, and stretched, 7 | 33 | 0 | 0 | 0 | 0 |
| Fillets, 23 | 18 | 4 | 1 | 0 | 0 |
| Chamfers, 23 | 15 | 1 | 6 | 1 | 0 |
| Shells, 18 | 17 | 0 | 1 | 0 | 0 |

- **Who is right about curved fillets.** `validation/occt/rolling_ball.py` integrates three
  of them without a CAD kernel. For the rim of a slanted hole and for 50 sizes of a
  cross-drilled shaft it agrees with the core to 1e-11. Open CASCADE is off by 5e-6 on
  the first and by 1e-4 on the second. On a split shaft it agrees with the core's curved
  faces to 4e-8, the accuracy of that check, and Open CASCADE is off by up to 1 in 500.
- **Random variants.** 50 of each part. None is wrong. All 1,650 of turned parts, lofts, helices
  and stretched parts match. Fillets: 901 match, 166 are close, 56 have no reference and
  27 are refused. Chamfers: 794 match, 292 have no reference and 64 are refused. Shells:
  850 match and 50 have no reference. The refused ones are blends too large for the part
  and blends of different width at a corner.
- **Faults found on the way.** Tests of vertex and mesh rates found two wrong rates at
  rounded corners that no volume or area showed: a cross-section that did not follow
  its corner, and points that slid along a fitted fillet. A tray took minutes because an
  offset surface was extended too far. All have permanent tests.
- **Close passes.** A hole 1e-5 from a rounded corner is now resolved and meshed. Before,
  it was refused.
- **Cost.** Exact blends take 2 to 100 ms, fitted ones 0.2 to 0.7 s per edge, and a split
  shaft with all edges rounded 2 s.

## Results: mesh and Python

- **IDR programs.** `validation/idr/compatibility.py` passed without edits on both
  cores. It checks a stable mesh layout, normals, mesh and solid gradients against
  fresh builds, the exported STEP files, and the refusal of a changed shape.
- **Mesh rates.** On 18 parts, positions and normals move as rebuilt meshes do to
  1e-7, and the backward pass is the transpose of the forward one. Doubling the
  segments divides the error by about four. A mesh of 96 segments takes 40 to 145 ms.
- **Reference parts.** Sketches add three parts of the evaluation: a pocket with
  round corners, an open box with round corners and a bracket with a gusset. The
  gate now has 20 of 26 evaluation parts correct, with 6 waiting for fillets, tori
  and lofts, and all 14 held-out, 8 freeform and 6 extra parts correct.
- **STEP.** Straight and circular edges are now written as exact lines and circles.
  The gate caught one fault in this change: a reader rebuilds a circle on a sphere
  with an error of 5e-6 unless it goes around the sphere's axis. The export now
  turns the sphere to fit, or writes a spline.

## Results: freeform trial

The trial asked whether the same algorithm handles freeform surfaces. It does. The
intersection and Boolean code did not change for them. Three assumptions elsewhere
did: that surface coordinates are perpendicular, that every surface has 14
parameters, and that an edge is smooth along a flat face even where its other face
has a knot.

The test shape is a 40 by 30 block with a wavy bicubic top. Its two evaluation
parts, a side hole and a boss, guided the work. Eight more were written before
they were first run: a hole from above, a hole breaking the top, a tilted hole, a
ball pocket, a slot, two freeform tops cutting each other, a steep top with a
tapered boss, and a block under the top. One of the eight, the two freeform tops,
was too slow at first and guided a fix.

- **Parts.** All ten match Open CASCADE in faces, volume and area, and their STEP
  files read back as valid.
- **Random variants.** 40 of each, 400 in all. 393 match and none are refused. For
  the other 7, Open CASCADE returned an empty or invalid solid. The core's volumes
  agree with direct numerical integration to 5e-10, the accuracy of that check.
- **Gradients.** Exact integration of the polynomial top gives the same volume and
  centroid to 15 digits, and the same rates to 1e-9. Open CASCADE's height centroid
  is off by up to 1e-5 and moves with its precision setting, so the gate counts that
  movement as doubt in the reference.
- **Cost.** 70 to 330 ms to build, and 1.1 s for two freeform tops cutting each
  other. Measuring with all gradients takes 100 to 340 ms.

## Results: flush and touching faces

`validation/occt/gate.py` builds everyday parts in the core and in Open CASCADE
and compares faces, edges, volume, area, centroid, every gradient and the
exported STEP file.

| | Correct | Refused | Needs a later step | Wrong |
| --- | --- | --- | --- | --- |
| Evaluation, 26 parts, before this step | 12 | 3 | 11 | 0 |
| Evaluation, 26 parts, after it | 15 | 0 | 11 | 0 |
| Held-out, 14 parts, before this step | 0 | 14 | 0 | 0 |
| Held-out, 14 parts, after it | 14 | 0 | 0 | 0 |

The held-out parts were chosen before the work began. Twelve passed when flush
faces were finished. The rounded slot and the domed post then guided the work on
touching faces, so they no longer count as unseen.

**Random variants.** 50 variants of each of 35 parts, 1,750 in all, drawn after
the code was finished, all match and none are refused. One evaluation part, the
off-axis ball end, differs from Open CASCADE by 1e-8 in value and 5e-6 in gradient.
The core's own rebuilds settle that difference in its favour.

**Exact check.** Two equal crossing cylinders have the known volume `16 r³ / 3` and
area `16 r²`. The core gives both to 1e-15, their rates to 1e-13, and the motion of
the vertices.

**Near misses.** With one of those radii larger by a relative 1e-4 or 1e-6 the core
gives the correct, different shape. Between about 1e-7 and 1e-9 it refuses, and
below that it treats the radii as equal.

**Cost.** Parts build in 2 to 100 ms. Near misses are slower, up to 5 s for the 1e-6
case above.

## Results: first sprint

Both target parts meet every criterion. Rows are relative differences from Open
CASCADE 7.9.3. Gradient rows give the worst design parameter, measured against
fourth-order differences of Open CASCADE rebuilds and scaled by the largest rate.

| | Slanted hole | Pipe tee |
| --- | --- | --- |
| Current kernel | Refused by the Python API. The Rust call falls back to a 23,154-edge mesh | 728 edges |
| Edges, new core | 14 | 4 |
| Edges, Open CASCADE | 14, plus 1 seam | 5, plus 3 seams |
| Volume | 2e-15 | 2e-12 |
| Surface area | 3e-14 | 3e-11 |
| Volume gradient, 7 and 6 parameters | 3e-12 | 9e-11 |
| Area gradient | 2e-11 | 9e-10 |
| Centroid gradient | 7e-12 | 1e-8 |
| STEP file read by Open CASCADE | Valid | Valid |

Open CASCADE cuts the tee's one meeting curve in two where it crosses a seam. The
closed form for the hole and an independent integral for the tee agree with the
core's volumes to about 1e-13.

**Parts chosen before they were first run.** Nine of twelve built on the first
attempt, matched Open CASCADE and exported valid STEP: a hollow tee, a tilted hole
breaking the plate's side, two crossing holes, a cross-drilled shaft, a sphere
with an off-centre hole, an off-axis ball end, a cone with a cross hole, two
spheres and two tilted boxes. Three were refused: an L-bracket and a boss on a
plate, which have coincident faces, and a tee with equal radii, which is tangent.
A 45-degree tee, run once earlier, also passes. Three centroid or area gradients are
above 1e-6 against Open CASCADE (6e-6, 5e-6 and 1e-6). The core's own rebuilds confirm those rates
to about 1e-8, which points to noise in the reference differences.

**Random variants.** 60 variants of each of the twelve buildable parts, 720 in
all, first gave 712 matches, 1 refusal and 7 wrong answers with no error. The
worst was 5% off. All 7 had an edge passing near a sphere's coordinate pole. The
coordinates are now turned away from edges and spans are divided near a pole. The
same 720 then gave 719 matches and 1 refusal, for coplanar end faces. A fresh 960
variants, drawn after the fix, gave 958 matches, 2 refusals and no wrong answers.
Both refusals are hollow tees whose branch is wider than the main pipe, which
again leaves the end faces of the branch and its bore coplanar and exposed.

Development also found two other faults, both stopped by the consistency checks:
a trace that stepped past its starting point, and a probe line that ran along an
edge. All three have permanent tests.

**Cost.** Building takes 2 to 40 ms and measuring with all gradients 13 to 120 ms
with four running at once. Neither has been optimized.

**Limits seen.** Near tangency the core refuses once the gap falls to about 1e-4
in a part 50 to 70 units across. It solves a 1e-3 gap correctly.

## What this does and does not show

It shows that one intersection method, with no code for surface pairs, handles
planes, cylinders, cones and spheres that cross cleanly, and that gradients of
volume, area, centroid and vertices follow without per-operation rules.

The second step adds that flush and touching faces follow from the same
combination rule, and the freeform trial that a B-spline patch does too. An
existing kernel is therefore not needed on the evidence so far. The trial does not
cover the freeform cases listed above, and one family of tops is not every shape.

## Reproduce

```bash
cargo test --release -p solidgrad-kernel
cargo build --release -p solidgrad-kernel --example calc
python validation/occt/gate.py target/review/gate
python validation/occt/gate.py target/review/gate --sweep 50 9000
python validation/occt/rolling_ball.py
python -m pytest -q tests
python -I validation/idr/compatibility.py
```
