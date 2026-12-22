# New geometry core

Status: prototype on `claude/new-core`, in `crates/solidgrad-kernel`. Both target
parts pass. It has no dependency on the current B-rep, Boolean or gradient crates,
and nothing in production calls it.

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
5. **Honest refusal.** Tangent or coincident input returns an error.

Parts that were not used to develop the code are run once it passes, and their
results are reported whether or not they succeed.

## Representation

- **Surface.** One generic function, `point<T>(u, v)`, defines a surface for any
  scalar `T`. `project(x)` returns the closest point, its normal and a signed
  distance. `normal_change(x, r)` bounds how far that normal can turn in a ball.
  Intersection and Boolean code see only these.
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

1. Intersect each edge with the other solid's faces. Each hit is one shared vertex.
2. Trace each pair of surfaces once and cut the curve at those vertices.
3. Keep or drop each piece with the inside/outside test.
4. Link the kept pieces into loops, and group loops into faces.

## Not covered by the prototype

- Coincident and tangent faces. They are refused and need their own design.
- Freeform surfaces. They fit the interface, but `project` must return a reliable
  global closest point, which is the hard part and is unproven here.
- Fillets, shells, sketches, meshing and the Python API.
- Warnings before a topology change. The trace already measures how close two
  surfaces are to tangency, which is one of the needed signals.

## Results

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

It does not show that the core handles everyday parts. Two of the three refusals
are ordinary shapes, and faces that lie flush are common in real CAD. **Coincident
faces are the next problem to solve**, before freeform surfaces or fillets.

## Reproduce

```bash
cargo test --release -p solidgrad-kernel
cargo build --release -p solidgrad-kernel --example part
python validation/occt/new_core.py target/review/new-core
python validation/occt/new_core.py target/review/new-core --sweep 60 0
python validation/occt/new_core.py target/review/new-core --sweep 80 1000
```
