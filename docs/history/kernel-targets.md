# Kernel development targets v1.165

> History. This describes the core that `solidgrad-kernel` replaced in December 2026.

Run historical commands referencing the former flat scripts or results tree in the
[isolated replay checkout](../../validation/README.md). The [architecture review](../benchmarks/architecture-acceptance.md)
cleared the two example families for A6. Apply the
[operation contract](https://github.com/lassiiter/solidgrad/blob/42ed27047/KERNEL_GOAL.md#target-architecture) when extending coverage.

Use this working matrix with [KERNEL_GOAL.md](../../KERNEL_GOAL.md) and the
[continuation record](kernel-continuation.md). These are proposed
engineering gates for the first development rounds. They do not establish
overall parity. Expand the matrix before judging general-purpose coverage.
The [v1 matrix](https://github.com/lassiiter/solidgrad/blob/73112fc6/docs/kernel-targets.md) remains available. [Version 1.1](https://github.com/lassiiter/solidgrad/blob/20604be8/docs/kernel-targets.md)
added complementary trims and near-tangency checks. Version 1.2 adds the
coaxial cylinder intersection and a calibrated inverse problem. Version 1.3
adds coaxial bores and checks their volume partition. Version 1.4 adds a
parameter invariance gate for regular freeform surfaces. Version 1.5 adds
bicubic STEP exchange. Version 1.6 adds ruled loft safety. Version 1.7
tracks sensitivity to the local probe step. Version 1.8 adds moving loft
profiles and a proposed freeform solid authoring gate. Version 1.9 records
the bicubic block study and adds motion through trimmed roof openings.
Version 1.10 records the through-cut results and adds a cost target for
the split normal pullback on sliding samples. Version 1.11 adds the
steep outer boundary regression and confirmation protocol.
Version 1.12 records the outer edge results and adds the lateral
clearance protocol. Version 1.13 records the clearance results, adds
frozen replay transitions and identifies separated second cuts as a
modeling gap. Version 1.14 records replay safety on the tested stock
and adds signed area checks for rotated f32 graph meshes. Version
1.15 records the ordinary f32 results and defines the first repeated
through-cut evaluation. Version 1.16 records two square through cuts
and sets the next gates for a square and a disk. Version 1.17 records
mixed cuts, identifies a single-bore subdivision change through zero
lift and defines the next two-bore evaluation. Version 1.18 records
two circular cuts and defines a diagonal separation study.
Version 1.19 records diagonal and unequal bores and adds a check
for correspondence when neighboring features are close.
Version 1.20 records the partial narrow-gap result, adds a confirmation
protocol and defines the single-bore wall subdivision checks.
Version 1.21 records the clearance-aware diagonal study and a new
discretization boundary exposed by the independent confirmation.
Version 1.22 records the single-bore results and specifies further
checks at the two-bore cost boundary. Version 1.23 records the
radius results, an independent index regression and the first
open-shell comparison. Version 1.24 adds a wider layout comparison
and a separate solver requirement for losses that use mesh indices.
Version 1.25 records planar face selection, open rim stability and the
remaining local probe cost. It adds a moving-pose shell protocol.
Version 1.26 records planar shell derivatives, separates retained
propagation from the full-probe control, and defines a third-bore gate. Version 1.27 records the three-bore
results and adds a material correspondence check for close cuts.
Version 1.28 records analytical divider motion, a diagonal switch
on an additional confirmation and a test across a range of gaps.
Version 1.29 records stable roof triangulation, ten flat-base index
changes, a mesh accuracy tradeoff and a polygon extrusion protocol.
Version 1.30 records the cap closure and correspondence results,
adds an independent corner-motion check and reserves another
polygon sample for analytical propagation.
Version 1.31 records the analytical extrusion results and adds
a protocol for the lost motion of nearly collinear corners.
Version 1.32 records the material point and display precision
checks for sliding vertices. It retains the flat base follow-up.
Version 1.33 records the base strip results, the rejected angular
anchor and a test for three staggered openings on one roof.
Version 1.34 records the staggered roof study and adds a longer
Boolean history with regular and perturbed arrays of through bores.
Version 1.35 records those histories and separates ordinary mesh
quality from grid availability on closely spaced arrays.
Version 1.36 records the ordinary mesh repair and adds simultaneous
gaps between pairs of bores on a shared roof. Version 1.37 records
the multiple-divider results and three base layout failures.
It also adds a first box edge treatment screen. Version 1.38
adds orientation after rounding edited meshes, records the
base diagonal study and sets the selective chamfer protocol.
Version 1.39 records the planar bevel results and adds a
triangular corner protocol for chamfering every box edge.
Version 1.40 records the all-edge results and separates mesh
motion from the continuous volume slope for rounded boxes.
Version 1.41 records the whole-box fillet results and sets
geometry, refusal and motion gates for selected parallel edges.
Version 1.42 records selective rounds and adds a second operation
to test whether material coordinates survive a through-cut.
Version 1.43 records the one-bore repair and adds two independent
holes after rounding, including their interaction on shared caps.
Version 1.44 records the paired cuts and adds a near-contact
protocol for bores reaching a cylindrical blend.
Version 1.45 records near-contact safety and rim velocities,
and adds a study of the web between parallel through-holes.
Version 1.46 records thin web motion and exact refusal of
unresolved bore crossings. It defines the first joined opening
protocol and an independent derivative conditioning check.
Version 1.47 separates the shared shell and STEP checks from
production admission of a joined opening.
Version 1.48 adds independent confirmation of cap correspondence
and keeps mesh connectivity separate from derivative accuracy.
Version 1.49 adds guarded replay and distinguishes motion of
double material coordinates from f32 output differences.
Version 1.50 tracks native forward and reverse derivatives
through the indexed wall positions and split normals.
Version 1.51 adds whole-mesh placement, distinguishes vertex
agreement from connectivity and specifies stock edits.
Version 1.52 records stock correspondence boundaries and
separates mesh motion accuracy from solid volume slope error.
Version 1.53 records native stock motion and defines the
lifetime and reuse tests for an owned solver capture.
Version 1.54 adds the owned kernel interface and identifies
the remaining SolidGrad program and expression binding checks.
Version 1.55 records the SolidGrad graph and scalar tests and
specifies the opt-in PyTorch capture and backward checks.
Version 1.56 records the first-order CPU PyTorch results and
defines optimizer integration and rollback criteria.
Version 1.57 records controlled recovery and specifies the
combined evaluation before the reserved joined-opening run.
Version 1.58 records the [integrated development run](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-integrated.md)
and separates ordinary replay errors from independent derivative checks.
Version 1.59 records the [reserved overlaps](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-reserved.md)
and defines an explicit optional graph capture interface.
Version 1.60 records [placement subsets](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-api.md)
and sets the first solid volume gradient gate.
Version 1.61 records [continuous volume](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-volume.md)
and a STEP trim failure on perpendicular cross-drills.
Version 1.62 records [reconstructed cylinder trims](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cross-drill.md)
and defines the material-angle derivative gate.
Version 1.63 records [transverse drill gradients](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cross-motion.md),
including mixed and reserved motions, and defines the alignment gate.
Version 1.64 records [cap crossing stability](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cross-layout.md)
and defines thin-wall construction and motion checks.
Version 1.65 records [thin transverse drilling](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cross-wall.md)
and tracks correspondence and finite-difference error separately.
Version 1.66 records [material correspondence](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cross-correspondence.md)
and defines tests of mesh slope and diagonal selection across placements.
Version 1.67 records [stable diagonal selection](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cross-diagonals.md)
and defines the inclined through-drill protocol.
Version 1.68 records [inclined through-drills](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/inclined-drill.md)
and adds tests near both finite ends.
Version 1.69 records [finite end clearance](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/finite-drill.md)
and adds blind cuts on round stock.
Version 1.70 records [blind drilling](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/blind-drill.md)
and adds tests of floor clearance and contact.
Version 1.71 records [floor clearance](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/blind-clearance.md)
and adds shallow-cut size and sampling checks.
Version 1.72 records [shallow wall motion](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/shallow-motion.md)
and adds separated two-drill histories.
Version 1.73 records [paired drilling](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/parallel-drills.md)
and adds order and trim checks after three and four operations.
Version 1.74 tests the last cutter seam near a regular sample
and records limits of motion on longer histories.
Version 1.75 adds an independent four-drill motion protocol
and requires safe replay across changing dividers.
Version 1.76 fixes the additional crossing sample and
material checks for intersecting through holes.
Version 1.77 adds independent angles and angular motion
for crossing cutters. Version 1.78 adds a reserved sample
for stock strip connectivity and continuous slopes. Version 1.79
records finite helix clearance and the cap layout and slope gates.
Version 1.80 adds a wider operation survey and helical grid checks.
Version 1.81 verifies bounded edge selection and reserves a bore finishing sample.
Version 1.82 verifies the single-bore finish and adds separated drilling histories.
Version 1.83 verifies all three orders and adds three-parameter mass-property recovery.
Version 1.84 records continuous plate recovery and adds two independently finished openings.
Version 1.85 records paired treatments and adds exterior edge fidelity after drilling.
Version 1.86 records exterior edges on sharp plates and adds tangent-chain propagation.

Version 1.87 records closed cap finishes and adds a local sampling stability gate.
Version 1.88 records the fixed entrance grid and adds inclined tip correspondence.
Version 1.89 records local cap anchoring and opens a stock rotation invariance study.
Version 1.90 records the rotating blank and defines a mixed plate finishing protocol.
Version 1.91 records mixed plate finishes and adds selection on patterned stock.
Version 1.92 verifies three-hole plate edits and adds rounded corner trim checks.
Version 1.93 records bounded corner separation and adds holes near the physical arc.
Version 1.94 records actual corner clearance and opens multiple independent rim treatments.
Version 1.95 records complete mounting patterns and adds stepped cavity moments.
Version 1.96 verifies stepped cavity moments and adds line and arc extrusion motion.
Version 1.97 records the tangent junction repair and the remaining angular motion failures.
Version 1.98 adds native wall derivatives for verified mixed profiles and measures rotation bias after dimension edits.
Version 1.99 records shared cylinder motion and adds half-disk wall accuracy.
Version 1.100 verifies half-disk weld accuracy and records motion failures on cap subdivisions and narrow gaps.

Version 1.137 records the slot inertia confirmation and adds the
[side-wall slot protocol](#slots-through-one-side-wall).
Version 1.138 records the transverse repair and adds the
[split junction controls](#transverse-exits-at-an-arc-junction).
Version 1.139 records the junction repair and adds
[mesh correspondence for wider edits](#side-exit-mesh-correspondence).
Version 1.140 records the replay results and targets
[peak memory during slot replay](#slot-replay-cost).
Version 1.141 records the memory reduction and adds
[mixed line and arc exits](#mixed-line-and-arc-side-exits).
Version 1.142 records regular exits and targets
[exact line and arc junctions](#exact-line-and-arc-junctions).
Version 1.143 records the support changes and targets
[short strips near a junction](#short-strips-near-a-junction).
Version 1.144 records the short-strip limits and targets
[translated slot closure](#translated-slot-closure).
Version 1.145 records the closure guard and targets
[narrow cylindrical STEP faces](#narrow-cylindrical-step-faces).
Version 1.146 records the narrow face results and targets
[translated slot inertia](#translated-slot-inertia).
Version 1.147 records the partial precision fix and prioritizes
[tilted cylinder orientation](#tilted-cylinder-orientation).
Version 1.148 records the signed volume fix and resumes
[translated slot inertia](#translated-slot-inertia).
Version 1.149 records cap and wall agreement and targets
[local geometry and placement](#local-geometry-and-placement).
Version 1.150 records placement and physical copy errors and targets
[face contributions to translated inertia](#face-contributions-to-translated-inertia).
Version 1.151 records the common cap direction and prioritizes
[trim closure on adjacent faces](#trim-closure-on-adjacent-faces).
Version 1.152 records the explicit trim comparison and targets
[short transverse arcs and plane origins](#short-transverse-arcs-and-plane-origins).
Version 1.153 verifies the short arc repair and prioritizes
[signed volume under translation](#signed-volume-under-translation).

Version 1.154 records the translated volume diagnosis and targets
[split arc motion at large offsets](#split-arc-motion-at-large-offsets)
before extending the inertia graph to translated stock.

Version 1.155 verifies the split arc rotation fix and targets
[weighted inertia for translated stock](#weighted-inertia-for-translated-stock).

Version 1.156 records translated stock coverage and follows the open
[inertia gradients after distant placement](#inertia-gradients-after-distant-placement).

Version 1.157 verifies centroidal gradients after final translations
and targets [tilted slot mesh closure](#tilted-slot-mesh-closure).

Version 1.158 verifies tilted slot mesh closure and targets
[tilted slot angular motion](#tilted-slot-angular-motion).

Version 1.159 verifies tilted slot angular motion and targets
[stable layouts after small edits](#tilted-slot-layout-stability).

Version 1.160 verifies tilted slot fresh layout stability and targets
[distant operand-first slot construction](#distant-operand-first-slot-construction).

Version 1.161 verifies distant operand-first slot construction and targets
[operand-first distant centroidal inertia accuracy](#operand-first-distant-centroidal-inertia-accuracy).

Version 1.162 verifies operand-first and pre-rotation distant centroidal
inertia accuracy and extends [continuous centroidal inertia to certified
drilled and vertically rounded plates](#continuous-centroidal-inertia-for-drilled-plates).

Version 1.163 verifies continuous centroidal inertia and native Jacobians for
all six certified drilled-plate families and adds an [O(1) shared reverse pass
(`plate_inertia_pullback`) for certified drilled plates](#shared-reverse-pass-for-drilled-plate-inertia).

Version 1.164 verifies the O(1) shared reverse pass for certified drilled-plate
inertia and targets [distant tilted drilled-plate mesh closure and
motion](#distant-tilted-drilled-plate-mesh-closure).

Version 1.165 verifies distant tilted drilled-plate mesh closure and motion
across all 12 families and targets [continuous mass properties and O(1) shared
reverse for revolved solids](#continuous-inertia-for-revolved-solids).

## What counts as success

Record attempted, valid, wrong, unsupported, failed and unavailable cases
per operation. A conservative rejection protects a caller but earns zero
modeling coverage. A mesh volume check can detect gross failures. It cannot
establish solid validity, shape fidelity or gradient correctness.

| Area | Scope and first gate | Baseline or open work |
| --- | --- | --- |
| Boolean safety | Plane and ring torus, 36 crossings and 18 controls at 0.25×, 1× and 10×. No silently wrong result. Preserve every separated and contained control. | [First development round](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/torus-planes.md) |
| Solid construction | Start with an axial half-space intersection of a ring torus. Require one valid solid after STEP import, a closed oriented mesh and two correct circular cap boundaries. Check volume within 1e-6 relative and center within 1e-5 mm times scale. | [Axial sections](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/axial-torus.md) compared with the circular segment formula and independent Open CASCADE construction. Expand to union, reverse subtraction, oblique sections and partial trims. |
| Complementary cuts | Torus minus one axial box face in both tool orientations. Apply the solid limits above and require correct normals and bounds, partition volume error below 1e-6 and derivative −4πR√(r² − h²) along the outward tool normal. | [Subtraction results](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/torus-difference.md). Verify that local finite differences are unnecessary for the tool frame. Keep reverse subtraction separate. |
| Near tangency | Test both operations on both retained arcs at ten gaps from 1 mm to zero. At 64 columns require mesh volume and height derivative errors below 1% for every accepted case. Count explicit refusals separately. | [Stress results](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/torus-difference.md#near-tangency) include the 2,048-row limit and a derivative step sweep. Expand beyond axial pose and test float32 consumers. |
| Curved tools | Intersect an intact ring torus with a coaxial cylinder spanning the tube. Apply the solid gates, verify both rims and the cylindrical wall area to 1e-6 relative, and check dV/dC = 4πC√(r²−(C−R)²) at 64 columns to 1%. | [Coaxial study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/coaxial-torus.md). Keep offset, oblique and short tools outside this domain. |
| Coaxial bores | Subtract the spanning cylinder in either axis direction. Apply the curved tool gates with a negative radius derivative, inward normal error below 1e-6, and partition volume within 1e-6 relative after STEP reimport. | [Bore study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/coaxial-difference.md). Check both contact limits and repeat the calibrated fit on decreasing volume. |
| Derivatives | For smooth axial cuts with offset h, require dV/dh = 4πR√(r² − h²) for the retained lower portion. Compare material velocities and reverse products to fresh and frozen differences at two step sizes. Use the existing 1e-6 moving-frame discrepancy gate for unit-scale rigid probes. | Preserve all ten [moving revolutions](../benchmarks/shallow-cones.md). Track [mesh convergence](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/axial-torus.md) separately from continuous derivative error. Reject stale captures at topology transitions. |
| Export and simulation | Keep all 30 geometry cases and 42 derivative rows in the [revolution suite](../benchmarks/kernel-status.md) within their existing limits. Validate edited and fitted STEP solids, plus consumer loading, mass and joint frames for affected simulation formats. | Extend to composed feature histories and assemblies. |
| Spline conditioning | On regular degree (1,1) patches with independently scaled knot domains, require finite position, unit normal and normalized first and second partial errors below 1e-10 in all 42 development and 192 reserved probes. | [Parameter scale results](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/spline-scales.md) include separate repeated-knot and bicubic tests. Extend to general trimmed patches. |
| Bicubic STEP exchange | Require a single valid solid, volume within 1e-6 relative and center within 1e-5 mm against independent integration. Test direct export, edits and re-export after SolidGrad import. | [Bicubic solids](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/spline-scales.md#step-exchange). Expand to faces with trims and multiple interior knots. |
| Ruled loft safety | Reject interior section collapses on build and export. Preserve regular twists, positive signed volume and height sensitivity. Require 1e-6 relative STEP volume and 1% mesh and derivative accuracy on regular controls. | [Loft results](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/loft-sections.md). Extend beyond parallel pairs and check nonadjacent slabs. |
| Loft derivatives | On 36 regular bilinear loft calls with moving top-section vertices, require absolute volume gradient discrepancy below 1e-6 at all three probe settings, with zero local probes. Compare analytical corner motion and normal projections to fresh and same-plan differences. | [Loft motion results](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/loft-motion.md) cover 36/36 smooth calls and 24/24 reserved shapes. Planar transitions and numerical refusals are separate. |
| Freeform authoring | Construct a block under a bicubic Bézier graph from Python, with fixed planar boundary heights and four editable interior heights. Require the bicubic STEP gates after edits, mesh volume within 1% and analytical motion of each height. | [Public authoring](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bicubic-block.md) passed all 16 independent confirmation shapes. Extend to rational control nets and joined surfaces. |
| Trimmed spline motion | For through cuts in bicubic graph blocks, require zero local probes and gradient errors below 1% on all 12 clearance calls at 24 and 48 segments. Check both tool types, fresh and frozen motion, split normals and edited STEP. Preserve the existing geometric certification. | [Through-cut motion](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/roof-cuts.md) passed all 12 clearance calls and 16 reserved cuts. Track steep faces and small lateral gaps separately. |
| Sliding normals | Preserve all through-cut checks. Compare the analytical reverse pass to forward mode on rational surfaces with moving knots, weights and control points. | [Sliding normal results](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/sliding-normals.md) exceeded the 3× target on both grids and both tools with all 16 confirmation cases passing. |
| Outer edges on trimmed splines | Zero split normal disagreements and paired oriented edges at 24, 48 and 96 segments on 32 published cuts and 32 unseen cuts. Preserve motion, exact STEP and connectivity through small pose edits. | [Shared edge study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/steep-cuts.md) improved from 22/32 to 32/32 and passed 32/32 independent cases. |
| Lateral clearance | Retain stable indices, accurate shape and pose derivatives and valid edited STEP for accepted through cuts near a stock side. Preserve conservative refusals inside the certification margin. | [Clearance study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/roof-clearance.md) passed 22 development, 32 regression and 32 independent cuts and retained both required refusals. |
| Replay near contact | Catch invalid reuse when the moving rim crosses a material band. Preserve derivatives inside each smooth regime. | [Replay study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/opening-replay.md) eliminated four inversions and passed 256 independent replay directions. Some wider stocks require recapture or differ from a fresh grid. |
| Rotated f32 grids | Require positive projected roof triangles as well as closure and correct winding after storing coordinates in single precision. | [Rotated mesh study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/rotated-mesh.md) passed 56/56 published and 64/64 independent meshes. High aspect ratios remain a limitation. |
| Repeated Boolean features | Add a second separated through cut while preserving the first trim, adjoints and STEP output. | [Two squares](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/paired-squares.md) passed all 38 ordered evaluations. [Mixed openings](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/mixed-openings.md) passed both orders and both spatial assignments on the development stocks. [Two circular openings](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/two-bores.md) passed both orders on all development stocks. [Diagonal bores](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/diagonal-bores.md) passed all 42 angle cases and 32 independent orders. [Rim correspondence](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-correspondence.md) passed 312/312 local edits at 0.001 mm. [Clearance-aware diagonals](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-diagonals.md) resolved four recaptures. The [quality cost](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-costs.md) passed 180/180 radius tests but changed 40/1,664 independent edit layouts. |
| Three through bores | Keep all three walls, separate rims, 16 derivatives and edited STEP in each of six orders. | [Three bores](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/three-bores.md) completed 18 development and 48 reserved orders. A separate 192-edit screen found eight position discrepancies at the smallest gap despite stable indices. |
| Material coordinates between bores | Preserve a shared moving grid line, fresh and frozen velocities and reverse products on both walls. | [Moving divider](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/moving-divider.md) passed all 192 earlier and 384 planned randomized edits and 112 derivative checks. A separate confirmation passed 373/384. Vertex coordinates agree even on the 11 index changes. |
| Thin web triangulation | Retain all 960 earlier edits, pass a 1,872-edit sweep and 384 fresh confirmations. Check layout, normals, independent volume and timing. | [Narrow webs](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/narrow-web.md) passed 960/960 and 1,872/1,872. [Fixed base strips](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/three-bore-base.md) resolve all ten base switches and retain 3,984/3,984 edits. The roof volume slope discretization cost remains. |
| Staggered three-bore roofs | Handle a middle bore sharing grid cells with two others. Preserve the moving roof, base connectivity and material derivatives. | [Staggered roof study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/staggered-roofs.md) restores all 20 refused captures. All 128 captures, 1,152 edits and 1,344 motion checks passed across three samples. |
| Bore arrays | Support well-spaced four- to twelve-tool histories with measured geometry, edits and cost. | [Bore arrays](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-arrays.md) pass 32 well-spaced histories up to 43 parameters. The [spacing repair](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/array-spacing.md) passes all 80 ordinary meshes. [Independent dividers](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/array-dividers.md) increase frozen coverage from 46/112 to 112/112. The [base study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/array-base.md) restores three further six-bore histories and passes all 13,696 signed edits over four groups. |
| Joined cylindrical openings | Two shared generators, a single opening per cap, full analytic motion and stable replays in both tool orders. | [Stock motion](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-stock.md) passes the 1,740 fine volume slopes. [Owned captures](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-capture.md) match 13,688 directional fields and pass 232 edited STEP imports after parent release. [Program binding](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-program.md) matches all 10,904 parameter fields on the serialized programs. [PyTorch](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-torch.md) matches the Rust mixed gradients at 928 states. [Controlled fitting](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-solver.md) recovers 96/96 development targets. [Reserved pairs](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-reserved.md) pass 128 height fits and 3,776 directions. The [optional API](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-api.md) supports all eight placement subsets. Coarse fillet bias, near-contact differences and general admission remain open. |
| Blind drill sampling | Preserve indexed local depth and lateral edits, validate fresh and frozen derivatives and compare cost. | [Fixed entrance](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/blind-sampling.md) passes 304/304 planned pairs. A supplementary screen passes 71/72 inclined lateral pairs. [Local cap anchoring](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/inclined-tips.md) addresses the remaining cap partition switch. Rotating a circular stock seam remains sensitive. |
| Transverse drilling histories | Require both orders, explicit separation, complete curved trims and independent motion for every cutter. | [Two bands](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/parallel-drills.md) pass 112 captures and 280 STEP imports. [Multi-band drilling](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drill-frames.md) passes 128/128 static histories and 672/672 motion checks. [Intersecting drills](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drill-crossings.md) pass 38 regular perpendicular orders and 1,064 motion checks. [Angled crossings](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drill-angles.md) restore all 16 oblique orders. One sampled part still changes mesh layout under small edits. |
| Edge treatments | Require compact planar bevels and tangent fillets, valid STEP, native size derivatives and agreement with reference mass properties. | [Selective box chamfers](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/box-blends.md#selective-chamfers-with-native-derivatives) pass 150 STEP imports, 150 native gradient checks and 5,400 signed edits. [All-edge chamfers](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/box-blends.md#all-edge-box-chamfers-with-native-motion) pass 200 imports, 200 native gradients, 7,200 edits and 152 refusal tests. [Whole-box fillets](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/box-blends.md#whole-box-fillets-with-native-motion) pass 152 imports, 152 native gradient calls, 5,472 edits and 104 refusal cases. [Selected fillets](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/box-blends.md#selective-box-fillets-with-native-motion) pass 150 imports, 150 native gradients, 5,400 edits and 85 refusal cases. [Drilled stock](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drilled-rounds.md) passes 96 imports, 96 native gradients and 3,456 edits with one hole. [Two independent bores](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/two-drilled-rounds.md) pass 132 imports, 132 native gradients and 6,336 edits. [Side blends](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/blend-contact.md) pass 20 clear bores and 1,440 signed edits. Two contacts and 34 crossings are refused. [Parallel through-bores](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-web.md) preserve 56 clear webs through 5,264 signed edits and refuse four tangencies and 56 unresolved crossings on verified stock. |
| Polygon extrusion | Preserve every cap and hole through edits, keep mesh layout stable and propagate plane motion analytically. | [Planar extrusion derivatives](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/prism-motion.md) pass 72/72 programs at all three probe sizes, 144 STEP imports and 3,096 signed edits. [Sliding vertices](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/prism-stations.md) pass all 147 cases after preserving material motion and avoiding cap slivers. |
| Indexed loss | Reject incompatible trial meshes before evaluating an indexed loss and preserve full steps for stable controls. | [Layout guard](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-switches.md) protected 115 known and 384 independent proposals. Continuous fresh indexing and multi-step recovery remain open. |
| Open shells | Select a unique planar face, retain the cavity and outward normals during edits, verify volume, centroid and derivatives. | [Open box shells](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/open-shell.md) completed 36/36 checks on each cohort with four local probe steps per capture. [Verified planar offsets](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/shell-planes.md) eliminate those probes and pass 24 moving poses. The independent finite-difference control misses nine corner velocities at 1e-8 mm. |
| Modeling breadth | Record supported domains for extrusions, revolutions, curved Booleans, fillets, chamfers, offset shells, sweeps, lofts and freeform NURBS. Separate exact, sampled and unsupported paths. | Audit the Rust operation, Python entry point, derivative path and export for each family. The historical [fidelity matrix](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/docs/boolean-fidelity-matrix.md) describes representation and cannot certify correctness. |
| Robustness | Require zero silent invalid successes across deterministic stress cases and held-out edits. Include tangencies, coincident geometry, near-degeneracy, small features, thin walls, scale and pose changes. | Record first divergence, topology events and reproducible minimized examples. |
| Cost | On fixed hardware and thread counts, measure build, tessellation, capture, replay and reverse time and peak memory. Use warm-ups and at least five repeated trials. Investigate median regressions above 10% on unchanged workloads before accepting them. | No performance parity claim. Establish budgets for parameter counts 1, 8, 32 and 128 and increasing feature depth. Compare only matched outputs. |
| Calibrated radius fit | Recover C given exact volume, known R, r and pose. Require absolute error below 1e-4 r, a valid fitted STEP and a valid edit increasing C by 0.05 r. | [One and two resolution comparison](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/coaxial-torus.md#radius-recovery). Extend to noisy measurements and multiple unknown dimensions. |
| Drilled exterior | Preserve the two drill trims and add a single planar or cylindrical strip on sharp stock. | [Exterior edges](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drilled-edges.md) pass all 48 histories, 240 builds and 480 derivative checks. [Tangent chains](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drilled-chain.md) pass 336 builds and 576 derivative pairs. |
| Mixed finishes | Treat an outside edge and an opening on the same cap in both orders. | [48 histories](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/plate-finishes.md) pass 336 builds, 672 STEP checks and 576 derivative pairs. See the independent pattern checks below. |
| Patterned plate finishing | Select any one of three openings and preserve the other two. | [60 histories](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/pattern-rims.md) pass 540 builds, 840 derivative pairs and 528 clearance and tie checks. At that revision a clear bore near a rounded corner could lose its feature history. |
| Rounded plate openings | Keep the bounded corner intact when only its supporting cylinder intersects the drill. | [72 histories](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/corner-trims.md) pass 648 builds and 1,008 derivative pairs. At that revision three holes across the chord gave incorrect STEP volumes. |
| Physical arc clearance | Preserve a full drill disk near a rounded corner, including both caps and their gradients. | [70 programs](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/arc-clearance.md) pass 140 STEP imports and 980 derivative pairs. Three wrong-volume cases are fixed. After lip expansion, 44 of 252 pairs still need recapture. |
| Multiple finishes | Retain all independent rims through edits, replay, differentiation and STEP. | [Mounting plates](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/mounting-rims.md) pass 48 regular patterns, 468 detailed builds and 648 derivative pairs. The initial [counterbore screen](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/mounting-rims.md#counterbores) found 16 refusals. |
| Blind holes and counterbores | Integrate each cylindrical section between moving planes. Verify derivative and STEP fidelity on both cap sides and drill orders. | [Stepped cavities](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/stepped-cavities.md) pass 376 builds, 752 STEP imports, 768 derivative pairs and 16 recovery runs. The two seeded cohorts are regression data. |
| Line and arc extrusions | Preserve trimmed walls, stable mesh motion and analytical seeds on extrusions and through cuts. | [Slot junctions](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-incidence.md) pass the 41-angle radius sweep. The [cap repair](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cap-indexing.md) brings the two-variable screen to 96/96 pairs and the four-variable screen to 160/160. [All 16](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/arc-seeding.md) now use native surface derivatives. All 80 [rotation slopes](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-replay.md) now pass. All 16 [near-wall slots](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-clearance.md) now pass with native gradients. Contact remains excluded. |
| Half-disk through cuts | Preserve exact wall endpoints, circular trims, motion and volume under diameter edits. | [Endpoint repair](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/half-disk.md) passes 82/82 imports and 128/246 motion pairs. Stock edge subdivisions, close approaches and grid transitions remain open. |
| Paired finishes | Keep the first treatment intact through drilling and finishing a second hole. | [64 histories](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/paired-finishes.md) pass 576 builds and 896 directional checks. One treated end per independent hole. |
| Continuous plate moments | Fit two radii and a finish, then export and edit at 48 and 128 segments. | [Plate study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/plate-moments.md) passes all 32 fits and 64 STEP checks on 16 programs with known stock and pose. Noisy measurements and general trimmed solids remain open. |
| Recovery | Evaluate known dimensions and pose on new mechanical parts, including faithful edits and exports after fitting. | Extend the [controlled recovery experiments](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/occt_inner/README.md). Separate ambiguity and optimization failure from a wrong geometry derivative. |

## Independent evaluation

The development fixtures are public regression cases. Before tuning the next
construction milestone, freeze a separate generator, criteria and seed. Reserve
unseen radii, aspect ratios, poses and offsets in the smooth domain. Exclude
those results from tuning. Report counts, quantiles, worst cases and all
failures. Once a held-out example informs a fix, move it to regression coverage
and reserve new cases. Keep performance and derivative measurements separate
from validity and modeling coverage.

Open CASCADE via CadQuery is available for direct B-rep comparisons. Use
analytical invariants as a second reference and check integration precision.
Parasolid, ACIS, C3D, CGAL and Manifold remain unmeasured in this matrix.
Match representations and workloads before adding results. Record versions,
sources and licensing limits. Mark published claims and inference separately
from measurements. No ranking follows from an unavailable comparison.

### Loft motion evaluation protocol

Freeze 8 development and 24 reserved shapes (seed 519034 in
`scripts/validate_loft_motion.py`). Exercise both windings, signed height,
top translation, scale, twist and two pose angles. For the reserved shapes
use |r| in [0.4, 2.5], |k| in [0.15, 1.5], |height| in [4, 20] mm, offsets
within ±4 mm and angles within ±65°. Require absolute volume and gradient
errors below 1e-6 for probe sizes 1e-4, 1e-6 and 1e-8. Require velocities,
frozen motion and separate position and normal projections to agree with
fresh central differences within 1e-6 at steps 1e-5 and 5e-6. After edits
require one valid STEP solid, bounds within 1e-6 mm and relative volume
error below 1e-6. Compare first and warm timings across three processes for
1, 8, 32 and 128 active coefficients. Investigate median regressions ≥10%.

### Bicubic block evaluation protocol

Use six development blocks and 16 reserved cases from seed 317293.
Test dimensions of 3–30 mm, four offsets from −70% to +100% of boundary
height and Y rotations within ±65° on reserved inputs. Require five planes
and one spline, closed oriented meshes at 24 and 48 segments, roof
positions and split normals within 1e-8 of the Bernstein formula, mesh
volume and dimension derivatives within 1% and absolute pose derivative
below 1e-6. All four offset gradients must approach XY/16 under refinement
and reach 1% at 48. Require zero numerical probes for smooth construction.
At 24 compare all eight parameter directions to fresh and frozen central
differences within 1e-6 at 1e-5 and 5e-6. Reimport original and edited
STEP through OCCT with the bicubic volume and centroid gates. Reject
nonpositive control heights. Measure first and five warm calls in three
processes at both resolutions for construction with STEP, capture, replay,
one velocity and the combined pullback.

The first reserved draw exposed corner normal discrepancies near the
boundary. Move those 16 cases into the regression set. Keep all gates
and the same distribution for 16 new cases with seed 940271, selected
by `--confirmation`. On the original draw, also require zero triangle
and split normal disagreements at 96 segments. Retain the original run.

### Through-cut motion protocol

Keep the [clearance checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/bicubic-block/clearance.json) and
test 4 development and 16 independent cuts (seed 829347). Pair the
same 8 reserved stock shapes with a square and a disk. Use a 12 × 10 mm
block, height 6–10 mm, independent interior offsets ±2 mm, center
within 1 mm per axis of the middle, radius or half-width 1.3–2.2 mm,
and X and Z pose angles within ±55°. Require one valid original and
edited STEP solid, relative volume within 1e-6 and centroid within
1e-5 mm. At 24 and 48 segments require closed meshes and zero corner
normal disagreements. At 48 require volume and shape gradient errors
below 1%, with absolute pose derivatives below 1e-6. Normalize height
and radius gradients by their exact magnitudes, lift errors by 120/16
mm² and center errors by 2rH. At 24 compare ten directions with fresh
and frozen differences at 1e-5 and 5e-6, including normal projections.
Require errors below 1e-6. Require zero local probes on supported cuts
and reject parameters that would invalidate tool alignment. Measure
three processes with one initial and five warm calls per operation on
the offset development cases.

### Sliding normal performance protocol

Use the through-cut protocol above on all 20 published regression cuts
and 16 new confirmation cuts from seed 548217. Keep the distributions,
accuracy thresholds and two resolutions unchanged. Require agreement
within 1e-8 between forward and reverse projections on regular rational
patches with and without interior knots. Require a threefold speedup of
the combined position and split normal reverse pass against `6275a6d6`
on both tools at both resolutions. Measure three independent processes
using the offset case and five warm repetitions. Compare medians of the
three process medians. Measure capture, both replays, one velocity and
construction with STEP separately. Recheck the earlier 35 reports.

### Outer edges on trimmed spline faces

Keep the [published 32 cuts](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/roof-cuts/boundary.json) and add
a separate draw using the existing bicubic block generator with seed
653117. Pair each of 16 new stock shapes with both tools centered in
its footprint. Use radius or half-width 0.18 times the shorter side,
tool height 3H and bottom −H/2. Rotate the final solid about Y by the
generated angle. Freeze the executable protocol before tuning. Require
positive dot products at every split corner, one mate per oriented edge
and no degeneracies at all three resolutions. Require positive volume,
mesh volume error below 1% at 48 segments and the original and edited
STEP volume and centroid gates. At 24 segments check stable connectivity
and normal and position rates against fresh and frozen differences for
pose and lift. Keep the through-cut motion gates on all 36 published
moderate shapes, the 35 earlier regression reports and cost comparisons.
Separate refusals from wrong meshes. Keep the original stress evidence.

### Lateral clearance on a graph block

Use the [edge probe](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/steep-cuts/edge-probe.json) and
[mesh checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/steep-cuts/edge-mesh.json) as regression cases.
Require all ten cuts with gaps at least 3e-5 mm to pass the through-cut
motion protocol, including the 1% scaled shape gradient limit at 48,
signatures and identical face indices under both difference steps at
24, accurate projections, closed oriented meshes and both STEP imports.
Also check connectivity at 48 under height steps of ±1e-5 mm.
Preserve both refusals at 5e-6 mm. Record the 0.00003 mm registration
failure separately from general triangulation changes.

Before tuning, freeze an independent set with seed 871623. Generate
16 stock and placement cases on 12 × 10 mm blocks and evaluate both
tools on each. Cycle through all four sides, choose log-uniform gaps
from 3e-5 to 0.5 mm, height 6–10 mm, four offsets within ±2 mm, radius
or half-width 1.3–2.2 mm, remaining center coordinate within 1 mm of
midspan and pose angles as in the through-cut study. When enlarging
the opening translate the center away from the selected side to
preserve its gap. Keep all derivative gates, the 64 steep and 36
moderate cuts, earlier 35 reports and cost measurements. Treat
unresolved contact and out-of-domain inputs separately.

The first draw revealed five circular failures. Treat seed 871623 as
regression data. The same distribution and gates apply to 16 new pairs
from seed 364519, frozen in `6eebe6eb` before revising the interpolation.

### Frozen replay near a moving opening

Keep the [16 transition trials](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/roof-clearance/transitions.json).
Fresh builds must stay closed and agree with all split normals. Preserve
the solid signature. At 0.003 mm require replay and fresh positions and
normals to agree within 1e-7 at both resolutions. Near the certification
margin, require valid, oriented replay within 1e-7 of the corresponding
fresh samples or an explicit diagnostic requiring a new plan. Neither the
position nor normal entry point may silently return an inverted mesh.
Distinguish a valid frozen discretization from a new index layout and
from a change in solid topology. Track fresh and frozen volume, minimum
triangle orientation, parameter movement, indices and any refusal reason.
Exercise the same edits in both directions. Preserve refusals below
the construction margin and all smooth clearance motion checks.

Before tuning, freeze an independent generator with seed 971362. Use 16
stocks, cycling sides and sampling heights, offsets, sizes, remaining
center coordinate and pose as in the lateral clearance protocol. On each
stock test both tools at 24 and 48. Draw a starting gap uniformly from
[3e-5, 9e-5] mm and a finish gap from [1.01e-5, 1.15e-5] mm. Add a
matched local control at 0.003 mm with the same travel. Require all
controls to replay. For all cases check both endpoints and reverse edits.
Report coverage and safe refusals separately. Preserve the 86 accepted
lateral cuts, two construction refusals, earlier 100 cuts, historical
checks and costs. Keep the [second opening](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/roof-clearance.md#a-second-opening)
audit separate from replay safety.


### Rotated single-precision opening meshes

Keep all [56 existing fixtures](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/opening-replay/ordinary.json).
The goal is zero nonpositive projected areas on either native f32 path
for all roof triangles. Preserve outward winding and paired directed
edges, zero nonmanifold edges, all shared boundary stations and face
ownership. Compare signed volume with the exact height integral within
1% at 48 segments. Check that corrections preserve feature dimensions
within the f32 resolution of the inputs. Record maximum vertex
displacement, triangle count, minimum projected area and aspect ratio.
Track ordinary f32 assembly separately from converting differentiable
output to f32. Preserve f64 derivative and replay checks, support for
both explicit segment counts, the 86 accepted lateral cases and
historical rechecks. Compare construction cost on unchanged inputs.

Freeze an executable independent protocol before tuning. Use seed
482193 for 16 stocks at 24 and 48 segments, each with a disk and a
square. Sample width uniformly from 8 to 60 mm, depth from 8 to 20 mm,
height from 6 to 10 mm, four lifts within ±2 mm and X and Z angles
within ±55°. Cycle the nearest side. Sample radius or half-width
from 1.3 to 2.2 mm, the other center coordinate within 0.8 mm of
midspan, and the gap log-uniformly from 1.1e-5 to 0.003 mm. Test
both assemblers on each of the 64 inputs. Keep every failure including
any case where the input or requested geometry cannot be represented.
Document rounding limits and any explicit refusals separately.


### Two separated square through cuts

Use the [paired probe](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/rotated-mesh/paired.json) as a regression
set. First support two square cuts in the flat and raised bicubic stocks.
Keep the six single cuts and the four plain-block pairs. Record the
remaining six graph cases involving circles separately, including
explicit refusals. Never erase an existing opening or silently substitute
a sampled solid. Require the first cut to survive edits to the second.

Before implementation freeze a validation script for 16 independent
stocks with seed 205831. Use 12 × 10 mm stock, height in [6, 10] mm,
four lifts in [−2, 2] mm and X and Z angles within ±55° applied after
both cuts. Use centers within 0.5 mm per axis of (3, 5) and (9, 5)
and independent half-widths in [1, 1.7] mm. Test both orders and
increase the second half-width by 0.2 mm for the edit. Keep the tool
bottom at −5 mm and height at 30 mm. Run the independent set after
the candidate commit. Add touching, overlapping and shallow tools as
separate adversarial cases. Distinguish a certified result from an
explicit unsupported case.

Require two inner loops on roof and base, consistent edge orientation,
one valid OCCT STEP solid before and after the edit, relative volume
error below 1e-6 and centroid error below 1e-5 mm. Compute reference
moments by subtracting the two disjoint integrals. Require positive
orientation, complete shared boundaries and paired directed edges at
24 and 48 segments. Use the [through-cut motion protocol](#through-cut-motion-protocol)
for both centers and sizes, height, lifts and pose. Check for stable
indices during small edits, native derivatives with no numerical probes,
and explicit invalidation on loss of correspondence. Measure construction,
capture, replay, reverse and memory. Preserve the 120 ordinary f32
checks, the 49 historical reports and the full Rust and Python suites.

### A square and a circular opening

Use the [18 published cases](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/paired-squares/paired.json) and
the [two-square protocol](#two-separated-square-through-cuts).
First support both orders of a square and a disk. Require the four
mixed graph cases to pass, preserve both graph square pairs and all
plain-block and single-cut results. Continue to record both disk
pairs, even while unsupported. Exercise each tool in both spatial
positions, independently of construction order. Preserve exact
circular support and spline traces, periodic seam ownership, tool
motion, and all previous trim and wall identities.

Freeze the executable generator before changing the kernel. Use seed
709251 for 16 unseen stocks with the same dimensions, positions,
shape and pose ranges as the two-square protocol. On each stock
exercise both assignments of tool to position and both operation
orders, for 64 evaluations. Keep the seed unseen until the candidate
commit. Retain the same geometry, derivative, connectivity, STEP and
performance checks and the 0.2 mm edit to the second tool. Use the
disk's radius wherever the square protocol uses half-width. Require
the expected inner wires, one connected solid and no numerical
derivative probes. Test narrow, touching, overlapping and blind tools
separately. Report exact export, ordinary meshes, differentiable meshes
and refusals separately. Recheck the two-square study, all 120 rotated
cases and 49 historical reports. Reuse published cases only for
regression.

### Two circular openings

Follow the [mixed opening protocol](#a-square-and-a-circular-opening)
with circular tools in both positions. Reproduce the two remaining
failures in the [18-case probe](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/mixed-openings/paired.json)
on flat and raised roofs. Require both to pass. Preserve the other 16
cases. Freeze the generator before implementation. Test both orders
on the same three development stocks. Keep seed 391627 unseen until
the candidate commit. Use it for 16 independent stocks in the same
ranges, testing both orders for 32 evaluations. Enlarge the second
radius by 0.2 mm in the edited STEP test.

Retain all of the mixed protocol's error thresholds, independent
moments, checks at 24 and 48 segments, two probe sizes, 13 motion
directions and cost measurements. Certify clearance against the actual
supports and disclose conservative refusals. Check both periodic
seams, both trims on each cap, all shared samples and zero local
probes or fallback parameters. Include thin, touching, overlapping,
diagonally separated, vertical and blind cases. Require matching
indices, valid orientation and agreement with a fresh build within
1e-7 for both directions of the [zero-lift probe](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/mixed-openings/flat.json)
on the new pairs. Retain the single-bore failures as open cases until
their subdivision is consistent across zero lift. Check all published
square and mixed orders, the rotated meshes, 49 historical reports
and full Rust and Python tests.

### Three separate circular openings

Start from the [third-bore refusal](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/shell-planes/features.json)
in `scripts/probe_kernel_features.py`. Reproduce on the 12 × 10 × 8 mm
stock at centers (3, 3), (6, 7), (9, 3) mm and radius 1.5 mm. Test
all six tool orders with flat, raised [2, 2, 2, 2] and asymmetric
[1, −0.5, 1.8, −1.2] mm interior control offsets. Require 18/18
complete cases. Include a zero-lift transition, unequal radii and
post-cut X and Z rotations. Freeze the generator before implementation.
Reserve seed 871423 for eight new stocks after a candidate commit.
Jitter each center coordinate by at most 0.35 mm, choose independent
radii in [0.8, 1.5] mm, height in [6, 10] mm, each interior offset in
[−2, 2] mm and both rotations in [−55°, 55°]. Require all 48 orders.

Extend the [two-bore requirements](#two-circular-openings) to all
three loops on both caps and 16 parameters (height, four offsets,
three sets of center and radius, two angles). For independent moments
subtract the sum of the three removed contributions. Enlarge the
last radius by 0.2 mm for edited STEP. Check all seams, triangle
orientation, mesh closure, provenance, signed motion, replay and
probe counts. Preserve explicit refusal for uncertified intersections,
touching cuts and breakthrough at the outside edge. Report time and
memory relative to the same work on two holes. Retest both one- and
two-hole cases, including the existing narrow-clearance failures.

### Moving grid lines between bores

Start with [the spacing replay screen](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/three-bores/replay.json).
On each of eight layouts, move the third bore’s X, Y and radius separately
by ±5e-6 and ±1e-6 mm at 24 and 48 segments. Require 192/192 valid
fresh meshes and replays with matching signatures and layouts. Keep
position and split normal discrepancies below 1e-7. Check grid coordinates as
well as indices. At 0.00002 mm clearance, four edits at each
resolution change a fresh grid coordinate despite identical indices.

Require forward position velocities and separate reverse products
for positions and normals within 1e-6 of fresh and frozen differences
for smooth edits of either adjacent wall. Check mixed directions and
adjoint consistency. Verify correctness across X and Y separators,
translations of the pair and rotations of the result. Keep computations
analytical. Do not accept local probes, silent mesh substitutions or
recaptures on the eight controls. Reject reuse if an edit changes
the supporting wall or leaves the certified region. Preserve all
published three-bore cases, single and paired openings, the two
known index switches on stock 7 and both CPU suites. Compare
performance on matching inputs and report all changes above 10%.

Freeze the generator before implementation. After the first candidate
commit use seed 418753 for 16 additional placements of equal-radius
pairs on the raised stock. Draw the web uniformly in log space from
1.8e-5 to 0.01 mm, translate the pair along the separation axis by
up to 0.1 mm, and alternate X and Y separators. Use the same 12 edits
and two resolutions. Require all 384 comparisons to pass. Record
layout changes and explicit refusals separately. Keep diagonal
topology switches and multi-window interference outside this claim.

### Stable narrow web triangulation

The [extra confirmation](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/moving-divider.md#independent-confirmation)
found 11 index switches on three Y-separated pairs at webs from
3.19e-5 to 8.47e-5 mm. Retain all 960 edits from the moving-divider
study, including the failures. Require 960/960 with the same
orientation, layout, position and split normal criteria. Retain
the 112 motion checks, all 66 three-bore cases, single- and two-hole
regressions, stable solver steps and rejection of invalid captures.
If the former guard crossings disappear, verify full steps and no
spurious backtracking. Keep the two-hole stock 7 tests exercising
real layout changes and rollback.

Compare alternatives on a fixed sweep before using an independent
seed. Take the two axis choices in the divider generator and 13
logarithmically spaced gaps from 2e-5 to 2e-4 mm inclusive. Use
translations of −0.06, 0 and 0.06 mm along the axis. For each of
78 stocks keep both resolutions and all 12 signed edits. Report
all 1,872 outcomes including refusals. Check one valid STEP solid,
both sets of wires and positive ordinary f32 roof orientation per
stock. Require all outcomes and preserve the motion gates above.
Measure running time and memory on matching inputs. Investigate
changes above 10% and avoid exchange of earlier passes for new ones.

Prefer a rule anchored in moving wall stations over tuning another
angle threshold. Freeze the evaluation code before changing the
kernel. Keep seed 295817 unseen until a candidate commit. Use it
for 16 placements with the same distribution, both resolutions
and all 384 signed edits. Report all discrepancies even if they
leave volume deltas below the solid acceptance threshold.

[Round 29](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/narrow-web.md) completed the previous edits
and the sweep. Seed 295817 is now regression data. Keep all 3,216
edits. Eliminate the ten index changes on the planar base of stock
15 without losing any passes or changing the roof checks. After
a new base candidate commit add 16 placements with seed 839167
from the same distribution. Keep all 384 additional edits. Verify
full guarded steps for the ten previously shortened proposals
after repair. Preserve the existing two-hole rollback controls.
For subsequent changes to the roof, report both median and worst
mesh volume and slope errors against independent integration.
Aim to recover the earlier worst slope errors of 0.07212 and
0.03135 mm² at 24 and 48 segments without sacrificing stability.

[Round 33](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/three-bore-base.md) completes the 3,216 previous
edits and 768 more from seeds 839167 and 638021. Keep both samples,
the [angular bisectors](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/three-bore-base/anchors.json),
the [384 footprints](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/three-bore-base/strips.json) and
all 72 full optimizer proposals as regression data. Reject changes
that move an index switch to a previously stable bisector. Keep
the low resolution refusals in the denominator.

### Staggered three-bore roofs

Use the [32 staggered stocks](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/three-bore-base/stagger.json).
Require 64/64 valid fresh captures at 24 and 48 segments, up
from 44. Preserve the paired ordinary meshes, positive orientation,
384 shared stations per bore, the full outer edge and both sets
of three inner wires on one valid STEP solid. Require relative
volume error below 1e-6 and centroid error below 1e-5 mm against
integrated geometry. Require no local probes or full fallbacks.
Resolve the remaining two refused bisector pairs and keep all
74 prior passes, including the f32 rounding checks.

For both axes at every station 15 through 22 in the [generator](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_staggered_roofs.py)
test edits about the central placement in X, Y and radius of
the moving tool. Use both signs of 1e-6 and 5e-6 mm at both
resolutions, giving 384 signed edits. Require stable layout,
mesh validity and discrepancies below 1e-7 in positions and
split normals versus replay. Compare the three velocity fields
and projected reverse and split normal gradients with fresh and
frozen central differences to 1e-6 absolute. Include also the first
bore and the fixed mixed direction from the [motion baseline](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/three-bore-base/stagger-motion.json),
for 448 total checks, up from 308. Keep guard rejection
for invalid uses. Recheck the full narrow web matrix, all orders,
the independent volume slopes and the cost checks above.

Keep seed 517249 unused until a candidate commit. Generate 16
new placements using Python random.Random, alternating axes
starting at X. Use the [prior pair](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_divider.py)
with gap uniform in [0.002, 0.03] mm and zero shift. Increase
the third center's transverse coordinate by a second independent
draw uniform in [0.70, 1.15] mm. Run all 384 edits, both resolutions
and the same geometry and motion gates. Report every failure.

The first candidate reached all 96 captures. On stock 7 of
seed 517249 at 24 segments, a shorter diagonal changes on two
positive edits. Keep the original development and reserved
cohorts, including these failures, for the next candidate.
After committing the new kernel repeat the same static,
edit and derivative protocol on 16 more placements with seed
870413. Report failures from both candidates separately.

### Arrays of through bores

[The screen](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/staggered-roofs/arrays.json) retains two
three-bore controls. All eight longer histories stop at the
fourth tool. Start with the [same generator](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_bore_arrays.py).
Require both three-bore controls and the 2×2, 3×2, 3×3 and 4×3
arrays on the two stock shapes, with disjoint vertical cutters
and room for separate grid windows. For the eight complete arrays
run row-major, reversed row-major and column-major tool orders.
These 24 programs have 19 through 43 independent parameters.
Increase the last applied radius by 0.1 mm. Require both STEP
exports to reimport as one valid solid with exactly two sets of N
inner wires. Compare with the integrated stock minus N independent
disks to 1e-6 relative volume and 1e-5 mm centroid distance. Keep
explicit refusals for touch, overlap, blind tools and contact with
the stock boundary, including contact with an early bore.

At 24 and 48 segments require paired edges, positive orientation
and agreement with split normals in both capture and ordinary f32
meshes, consistent material stations, and no local probes or
full fallbacks. Preserve layout and replay positions and normals
to 1e-7 for both signs of a 5e-6 mm radius edit of the first and
last applied bores. At 48 segments aim below 1% relative mesh
volume error and below 1% maximum scaled volume gradient error
using the [opening scales](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_paired_squares.py).
Compare forward and reverse motion and normal projections with
fresh and frozen differences at 5e-6 and 1e-6 on first, middle
and last tools, lift and pose. Keep the 1e-6 absolute derivative
gate. Report memory and time by tool count and separate capture
from replay. Recheck the earlier one-, two- and three-hole cases.

Freeze the evaluation before implementation. Keep seed 628341
unseen until a candidate kernel commit. Use Python random.Random
to generate two additional stocks per grid in the order above.
Draw height in [7, 9] mm, four lifts in [−1.5, 1.5] mm, then
per tool in row-major order draw X and Y offsets independently in
[−0.1, 0.1] mm and radius in [0.6, 0.8] mm. Draw both angles in
[−40, 40] degrees, then shuffle the tool order. Use uniform draws
and retain every case including any refusals. The gates apply to
all eight additional histories. Overlapping grid windows on larger
arrays and intersecting cylinders need separate experiments.

### Four-bore spacing and rim identity

Check the [20 placements](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/bore-arrays/spacing.json)
at both resolutions. Keep all 20 valid STEP imports, including the
four at 0.00002 mm clearance. Require complete provenance, positive
owner-normal agreement, 4 × (384 + n) shared roof vertices and
unique opposite incidence on every ordinary mesh edge. Both solid
tessellators must agree. Retain all 18 accepted captures and test
positions rounded to f32 as well. Check signed motions of the first,
middle and last tools, one lift and both angles against the same
thresholds as the well-spaced arrays. Track layout changes and
unsupported captures separately. Preserve all prior array passes.

Use a second set of the same placements after committing the first
repair. With Python random.Random(716493) in generator order,
draw uniform height in [7, 9], four lifts in [−1, 1] and two angles
in [−45, 45] degrees. Shuffle tool order after each set of draws.
Report any already failing cases separately. To extend capture
coverage later, require support for all 40 original and 40 rotated
settings without losing pairing, orientation or analytic motion.

### Multiple close pairs on one roof

The [two-pair study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/array-spacing.md) and
[three-pair screen](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/array-spacing/three-pairs.json) give
56 ordered solids. Require all 112 settings at 24 and 48 segments
to capture, including the 66 previous refusals. Preserve positive
orientation, closed directed edges, support identity and complete
ordinary meshes. Keep all prior layout passes, no numerical
seeding, relative volume error below 1% and scaled volume gradient
error below 1% at 48 segments. For each solid repeat the native
STEP checks before and after reducing the last radius by 0.01 mm.
Enlargement may cross the other wall. Verify explicit rejection
of a contact or overlap on every pair.

Use the first, middle and last applied tool, a lift and both angles
as for the well-spaced arrays. Add every remaining radius and
the center component across each gap for both tools. Check both
signs and step sizes from the array gate. Require the derivative
of each moving strip to follow the correct pair. Include equal
gaps on the same grid line, then shift their midpoints independently.
Track unsupported capture, capture reuse failure, layout switches
and fresh versus replayed coordinate differences separately.

Reserve seed 285107 until committing the first candidate. Repeat
the [six-tool screen](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_array_rows.py) in generator
order. Use Python random.Random, draw height in [7, 9] and four
lifts in [−1, 1]. For each pair independently add a midpoint
shift in [−0.03, 0.03] mm along the separation axis, draw radii
in [0.65, 0.8] mm in tool index order and place centers on either
side at radius plus half the original gap. Draw Rx and Rz in
[−45, 45] degrees. Shuffle indices 0 through 5 starting in
ascending order. Use uniform draws. The same gates apply.

### Stability near tangent base diagonals

The first divider candidate switched base diagonals on edits of
six-bore stocks 3 and 6 from seed 285107. Preserve every prior
geometry and derivative gate, including both resolutions of all
56 development programs and the entire 16-program reserved set.
Check the two reduced four-bore programs on both sides of the
switch. Require unchanged layout for all signed edits. Report any
other failures separately. Do not weaken the scale-relative
rounding guard. Repeat the same independent generator with seed
681229 after committing a base repair. Keep the shared array gates
above on all 16 confirmation programs and the existing well-spaced
histories. Track any changes in cost, orientation or mesh quality.

### Grazing diagonals under edits

The chord-based candidate revealed two additional cases on
seed 681229. Stock 9 still changes the diagonal. A rounded
edited triangle reverses orientation on the base. Stock 11
cycles the indices of a single triangle. Test both reduced
programs. Keep the same incidence, order, geometry and derivative
checks. Also require positive corner cosines after rounding
positions on both fresh and replayed endpoints in the divider
studies. Use the unchanged six-bore generator with new seed
827403 only after committing the next repair. Preserve failures
separately and report any unsupported probes.

### Selective planar chamfers

The [box screen](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/box-blends.md) shows 1,536 STEP faces
per bevel and three failing derivative sample builds despite
valid nominal solids. Start with a single straight edge or all
four parallel edges of a rectangular prism. Use a constant
equal-distance section. Include rigid placement before selection.
Keep all-edge corner construction, tapered lofts and circular
fillets separate.

For a 12 × 10 × 8 mm box run X, Y and Z selections. For each
direction test all four individual edges by midpoint and the
full parallel set by direction. Use 0.25, 1.25 and 3.9 mm
setbacks, giving 45 programs. Pick fixed selectors at the nominal
configuration. Check a −0.01 mm size edit. Preserve explicit
refusals for nonpositive sizes, complete removal of an adjacent
edge, overlapping bevels and empty queries. Include controls
outside the new domain to detect accidental routing changes.

Require one valid STEP solid after reimport, exactly 6 + k
planar faces for k bevels, only straight edges, no split coplanar
patches, and bounds, mass and centroid consistent with the
construction. The removed prism has volume Ld²/2 for edge length
L and setback d. Its centroid lies halfway along the edge and
d/3 inward from each adjacent plane. Check all predicted vertices
to 1e-6 mm, relative volume to 1e-8 and centroid to 1e-6 mm.
Compare with independent OpenCASCADE builds and track refusals
or reference ambiguities separately.

At 24 and 48 segments verify closed directed incidence, positive
corner orientation including positions rounded to f32, and
stable material layout for both signs of 1e-6 and 5e-6 edits.
Check all side lengths, setback and pose. Require no numerical
probes, position and normal replay discrepancy below 1e-7, forward
and reverse discrepancies below 1e-6 against fresh and frozen
differences, and analytic volume derivative agreement to 1e-6
scaled by max(1, |reference|). Account for selection changes.
Record STEP size, capture, reverse and replay cost against the
same six selective chamfer controls. Preserve the existing
[box edge treatment](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/box-blends.md) results.

After committing a candidate repeat the 15 selections twice.
Use Python random.Random(593821) in repetition order, then X,
Y, Z and lexicographic low/high side combinations in the other
two coordinates followed by the parallel set. For each draw
three side lengths uniformly in [6, 20] mm, a setback fraction
in [0.05, 0.4] of the smaller transverse length, Rx and Rz in
[−45, 45] degrees and three translations in [−10, 10] mm.
Use the same gates and keep all results.

### All-edge box chamfers

Use [this screen](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/box-blends.md#all-edge-chamfer-baseline)
for the triangular corner convention. Chamfer all 12 edges at
one distance d. A box of side lengths x, y, z must have
0 < 2d < min(x,y,z), independent of rigid placement. Preserve
the original six support planes, twelve bisectors and eight
triangular corners. At each corner, each of the three new
vertices stays on one wall and retreats d from the other two.
Require 24 vertices, 48 straight edges and 26 planar faces.
The volume is xyz − 2d²(x+y+z) + 16d³/3. The center stays fixed.
Check oriented closure, support planes and position in addition
to volume. Preserve validation of general solids.

Use the [18 valid and 12 invalid inputs](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_all_chamfers.py).
Require all 36 nominal and edited STEP imports to pass against
independent OCCT builds and the analytic construction. Refuse
all collapses and overcuts on capture and export. Repeat through
both whole-body chamfer and all-edge blend entry points. Keep
the selective chamfer and fillet controls. Reuse the selective
study's distance, mass, mesh orientation and native derivative
thresholds, all nine parameters, both resolutions and both
signed edit scales. Include edits through zero pose. Record
capture, replay and reverse time on successful controls.

After committing a candidate, use Python random.Random(429743)
for 32 additional programs. Draw three sides in [6, 20] mm,
a setback fraction of the shortest side in [0.04, 0.495], Rx
and Rz in [−55, 55] degrees, then three translations in
[−10, 10] mm, all uniform and in order. Include a collapse
and an overcut by 0.001 mm on each stock. Keep failures.


### Whole-box fillets

Use a rigidly placed rectangular solid with equal radius r on
every edge, where 0 < 2r < min(x,y,z). The expected shape is the
box with sides a, b, c = x−2r, y−2r, z−2r offset outward by r.
Require one solid with six planar faces, twelve quarter cylinders
and eight spherical octants. Volume is
abc + 2r(ab+bc+ca) + πr²(a+b+c) + 4πr³/3. Check the side,
radius and pose derivatives against that formula and STEP mass,
center and dimensions against independent OCCT builds. Preserve
the selective and all-edge chamfer cases.

Start with the [radius screen](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/box-blends.md#whole-box-fillet-refinement).
Repeat the 18 valid and 12 invalid stocks in the all-edge
chamfer test with r replacing d. Include both whole-body fillet
and unqualified edge blend. Use both signs of 1e-6 and 5e-6 mm
or degrees at 24 and 48 segments for all nine parameters.
Require stable layout, directed closure, positive orientation
including rounded positions, no local probes and the selective
study's discrete motion and STEP tolerances. Require explicit
refusal of collapse and overcut. Keep the existing 1% continuous
volume and slope target at 48 segments. Record convergence at
24, 48, 64 and 96 on the original three radii. Track mesh size,
capture, replay and reverse cost. Do not substitute a refined
grid for the requested 48-segment test.

After committing a candidate use 20 additional programs and the
same sampling order as the all-edge box chamfer protocol with
seed 256901. Preserve failures and distinguish continuous
approximation error from a discrepancy on the discrete mesh.


### Selective box fillets

For one straight edge or all four parallel edges of a rigidly
placed box, require a circular arc tangent to both incident
walls. Use the same 45 development programs, selectors,
resolutions, edited radii, pose and signed probes as the
[selective chamfer study](#selective-planar-chamfers). Preserve
the 25 refusal cases with radius replacing setback. For one
edge, r must stay below the smaller transverse side, and for
all four, 2r must stay below it. Check both capture and STEP.
Repeat the [selective fillet baseline](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/box-blends.md#selective-fillet-baseline)
including its exact collapses. Keep the original blend screen,
both chamfer families and whole-box fillets as controls.

Require six planar walls and k cylindrical patches for k
selected edges with 8+2k vertices and 12+3k lines or arcs.
Check tangency, axes, radii, bounds, volume and centroid
against an analytic construction and independent OCCT builds.
Each cut removes Lr²(1−π/4) with first moment Lr³(5/6−π/4)
about either adjacent wall, where L is the edge length.
Use the chamfer STEP and discrete motion tolerances, including
f32 orientation, zero probes and zero fallback. Apply the 1%
continuous volume and scaled slope target at 48 segments and
report the coarser errors separately. Track topology size,
capture, reverse and replay on the six regular pilot inputs.
Keep failures in the record, including unavailable timings.

After committing a candidate, repeat 30 new programs using
Python random.Random(731965) in the order and ranges specified
for selective chamfers. Keep the same gates. Include the
transformed limit and a 0.001 mm overcut on each stock.


### Drilling rounded boxes

Cut one through-bore along local Z, clear of all edge treatments,
before placing the result rigidly. Use a 48-segment tool spanning
z = −1 to height + 1 mm. Round one vertical edge at the local
origin, the four vertical edges or all edges by r. Repeat the
[nine drilled stocks](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/box-blends.md#drilling-after-rounding).
Add a second pose with Rx = 23° and Rz = −31° followed by
translation (2, −7, 4) mm to every case. Check pitch, yaw, the
three sides, both radii and both bore coordinates. Hold placement
translation fixed. Keep the original alignment and all failures.

Compare native STEP and a separate OCCT build against the box
rounding formulas minus πb²z for bore radius b. Subtract the
corresponding first moment about the same origin. Both the nominal
solid and one with b increased by 0.01 mm must import as one
valid solid. Check analytic surfaces, circular edges, volume,
centroid, placement, radii and contact geometry at selective box
fillet tolerances. Require oriented closure, native seeds, stable
layout and the same two-sided position, normal, slope and forward
and reverse gates at 24 and 48 segments. Use the continuous 1%
volume and scaled derivative target at 48. Track construction,
capture, replay, reverse time and mesh size. Preserve the rounded
stock, chamfer and bore controls. Avoid changing tessellation on
unrelated solids with inner loops.

After committing a candidate use Python random.Random(814327)
and ten repetitions of the three selections in the order above.
Draw each program independently and uniformly in this order.
Use sides in [9, 20] mm, r in [0.03, 0.20] of the shortest side,
b in [0.05, 0.15] of the smaller transverse side, and bore
coordinates in [0.45, 0.55] of their respective side. Draw
Rx then Rz in [−50, 50] degrees and translation components in
[−10, 10] mm. Preserve the same cut extent and tolerances.
Probes that change topology or selection remain in the record.


### Two bores after rounding

Repeat [the second cut](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drilled-rounds.md#second-through-hole)
with two independent bore radii and centers. For each of the three
fillet selections use sides (12, 10, 8) mm, r in {0.25, 1.25, 2.5}
mm, radii of 1 mm at (4, 5) and (8, 5) mm in this order and both
poses of the one-hole study. Add the same cases with the second
bore radius reduced to 0.8 mm and its center at (7.75, 5.5).
Use sequential differences before placement. Keep all 36 programs,
including exact symmetries. Use the same tool extents and settings.

Use the one-bore STEP, mesh, motion and continuous accuracy gates.
Subtract each bore's volume and first moment independently. Require
one solid with two inner cylinders, four circular rims and the
original tangent contacts. Edit the second radius by +0.01 mm for
the second export. Probe all twelve parameters including pitch and
yaw. Track time and mesh size on the development set, retain the
single-hole, undrilled, chamfer and array controls and report any
unverified or unsupported operations. Preserve rejection of cuts
that invalidate the material frame.

After committing a candidate use Python random.Random(372911).
Repeat the three selections in the same order ten times. Draw
uniformly and independently in this order, using mm and degrees.
Draw sides in [10, 20], fillet fraction in [0.04, 0.18] of the
shortest side. For each tool, draw radius in [0.04, 0.09] of the
smaller transverse side, X fraction in [0.30, 0.36] for the first
or [0.64, 0.70] for the second and Y fraction in [0.38, 0.62].
Draw pitch and yaw in [−50, 50] and translations in [−10, 10].
Keep all outcomes and identify loss of topology or correspondence.


### Bores meeting cylindrical blends

Retain both [clearance sweeps](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/two-drilled-rounds.md#contact-with-a-side-blend)
on stock of size (12, W, 8) mm with W in {10, 16}, all edges
rounded at r = 2.5 mm. Cut a bore of radius b = 1 along local
Z at (r+b+g, W/2), spanning [−1, 9] mm. Use the 16 offsets g
from [the probe](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_rounded_clearance.py).
A positive gap means the cut clears the blend. At zero gap,
report the contact separately. At negative gaps, the circular
rim crosses a boundary between a flat cap and a cylinder.

Preserve all eight clear cuts. Require zero silent trim errors
across capture and STEP. Reject uncertifiable trims explicitly in
exact mode and before exporting or returning a misleading gradient.
Count all refusals separately as missing modeling coverage. To
claim support require one valid STEP solid, independent OCCT and
quadrature volume agreement within 1e−8 relative, the correct
incidence and trim support residuals below 1e−6 mm. For each edge
sample both endpoints and 15 evenly spaced interior fractions.
The two [straight chord failures](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/two-drilled-rounds/wide-edges.json)
must never reappear. Apply the original two-resolution motion and
1% fine slope tests to regular supported programs. Use steps no
larger than one tenth of the gap magnitude, in addition to
reporting the original step sizes that change incidence. Keep
the one- and two-bore studies and undrilled edge controls.

After committing a candidate, draw 24 additional programs with
Python random.Random(596213). Draw W uniformly in [10, 18] mm,
r in [1.8, 2.8] mm and b in [0.65, 1.15] mm. Keep the same
height, X extent and tool span. Let |g| = 10**u mm with u uniform
in [−5, −1]. Alternate positive then negative signs. Place by
Rx and Rz drawn uniformly from [−45, 45] degrees then translate
by three draws in [−5, 5] mm. Keep all cases. Compare timings
for accepted and refused calls separately and distinguish verified
nonintersection, tangency, true crossings and numerical uncertainty.


### Web between parallel through-bores

Reproduce the [web sweep](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/blend-contact.md#web-between-two-bores)
on (12, 10, 8) mm boxes. Use no fillet, one vertical fillet, four
vertical fillets and all twelve edges, with radius 1.25 mm where
applicable. Cut two local Z bores spanning [−1, 9] mm in sequence.
Use radii 1 mm, centers (5, 5) and (7+g, 5), and all 13 values
of g from [the probe](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_bore_web.py) on each stock.
Distinguish positive clearance, exterior tangency and overlap.
At zero gap the tangent holes meet along a nonmanifold line.
Require an explicit failure before exact capture or export. For
crossings, preserve certified coverage, count explicit refusals
as unsupported, and allow no silent errors. Do not transfer the
independent rim parameterization to a joint opening.

Require one valid STEP solid and relative volume error below 1e−8
against the analytic disk union times the stock thickness, with an
independent OCCT comparison. Use the trim test above, including
the cylinder generators where the walls meet. Require closed,
positively oriented meshes at 24 and 48 segments, including the
f32 rounding check. With V vertices, expect 2V+4 triangles for
two separate holes and 2V for a merged opening. Check all active
dimensions, centers, radii and pose with the two-sided velocity,
adjoint, normal and replay tests above, steps capped at |g|/10.
Apply the 1% fine slope test and report coarse errors. No smooth
motion claim at contact. Keep all positive controls, previous
drilling studies and side-blend cases. Report timings separately
for each outcome. Investigate median regressions above 10%.

After committing a candidate, reserve 32 additional programs using
Python random.Random(821493). Cycle through the four stocks in
the order above, alternating positive then negative sets of four.
Draw both radii independently in [0.7, 1.1] mm. Draw u in
[−5, −1] and use |g| = 10**u mm. Draw an angle in [0, 360]
degrees. Center the pair about (6, 5) along that direction,
separated by the sum of the radii plus g. Then apply Rx and Rz
drawn in [−45, 45] degrees, followed by three translations drawn
in [−5, 5] mm. All draws are uniform. Retain every case.

The first reserved run exposed a permutation of otherwise identical
oriented triangles. After committing the indexing change, repeat the
full protocol on another 32 programs with seed 967213 and the same
distributions, order, geometry and motion gates. Keep all results
including any further correspondence failures.


### A joined opening from two overlapping bores

Model a single connected opening with two analytic cylindrical
walls and two shared generators on box stock. Start with the
24 overlapping development cuts and the 32 overlaps from seeds
821493 and 967213 in the [parallel bore study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-web.md).
Keep all 56 clear cases, four contact refusals and the previous
drilling and side-blend controls. Start with the subset where
both tools span the same two parallel cap planes, the disk
intersections are transverse, the whole opening is interior to
both caps and it meets no other trim. Check both drill orders.
Tangency, containment and a blind cut are different cases.
Do not silently pass a partial opening through the independent
rim logic.

Share the two analytic intersection points at each end of the
stock across both lateral faces and the cap loop. Require one
valid STEP solid, two circular arcs on each cap (a seam may
subdivide an arc), two shared straight generators on both
cylinders, and a paired shell with one inner wire per cap. Test
both incident supports at 17 fractions per edge to 1e−6 mm.
Compare the angle sums, centers, radii, endpoints and total
edge lengths with the disk union to 1e−6 in mm or radians.
Check volume to 1e−8 relative and mass properties against an
independent OCCT rebuild. Check six independent bore parameters
plus stock and pose. Keep both mesh resolutions and the motion,
slope, replay, orientation, genus and timing gates in the
[web protocol](#web-between-parallel-through-bores).
An explicit unsupported result is safe but counts against
coverage. Keep ordinary geometry, STEP, solver and mesh passes
separate.

Include a conditioning study for the square-root singularity
at the contact limit. Retain both original two-sided differences
and report all misses against 1e−6. Independently test the
shared-root and station velocities with complex step and an
extended precision reference. Record maximum absolute and
relative errors for positions and split normals. Preserve the
1e−6 absolute derivative target and report reference disagreement
separately. A reference on an isolated 2D arc does not establish
a native derivative on a 3D mesh. Check the actual reverse
contraction and frozen replay against the same material stations.
No derivative is required at the nonmanifold zero gap.

After committing a candidate, reserve 32 new overlaps using
Python random.Random(364877). Use the same stock cycle, dimensions,
placement and draw order as the web protocol. Draw both radii in
[0.7, 1.1] mm and u uniformly in [−5, −0.5]. Use g = −10**u
mm on every row. Run each in both tool orders with no resampling.
Report geometry, motion, time and unsupported counts separately
for each order. Use the same test set to investigate any failures
and reserve new data before claiming independent generalization.


#### Shared boundary experiment

Test a constructor behind the opt-in Rust feature
`joined-bore-study`. Keep the exact Boolean refusal active.
Before using the reserved seed, evaluate the 116 existing
programs in both drill orders, including 112 overlapping cuts,
eight tangent contacts and 112 separated controls. Require
a single reciprocal shell with one hole in each cap, Euler
characteristic zero after subtracting the two inner loops,
two reversed cylinder patches and no independent rim marker.
Only construct a new boundary for transverse interior overlaps.
Keep ordinary mesh diagnostics at both resolutions, with no
open or overused edges, positive volume and less than 1%
relative mass error. Check geometry and STEP against the
joined opening protocol above. Keep mesh misses distinct
from exchange failures. Measure the second cut and export
separately. This stage cannot establish production or gradient
coverage. Retain seed 364877 until the integrated candidate.

Before integration, check both directed rails including all
four endpoint occurrences on the lower cap. At fixed stock
and pose, compare position and wall normal rates on the six
bore inputs with complex step, the two ordinary steps, and
extrapolated long-double differences. Require maximum absolute
error below 1e−6 against the two independent high-precision
checks. Record every ordinary miss at that threshold. Check
a mixed position and normal pullback against the analytic
forward contraction and the complex-step reference. Check the
fine polygon mass slope at 1%. Compare opposite normals at a
crease separately. Keep diagnostics for both split and welded
mesh normals. These measurements isolate the material map
ahead of production mesh replay and solver integration.


#### Joined cap correspondence

Use the [paired edits](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/joined-bores/fresh.json) and the
[localization](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/joined-bores/layout.json). Replay all
2,688 signed edits at both 24 and 48 segments on the experimental
path. Require identical triangle indices, vertex count and face
tags on all 112 base programs and their edits. Preserve the
original boundary station order, the two generator endpoints
on each cap, orientation, closure, genus and volume gates.
Compare per-face split normals after f32 conversion. Preserve
the raw one-normal-per-position export diagnostics separately.
No special case for any center line or stock ID. Check that
public exact mode is unchanged, all 112 STEP checks still
pass and motion on all six independent tool inputs retains
the accuracy and conditioning measurements above. Report
costs and all unsupported cases. Keep the integrated holdout
unused until actual capture and replay are available.

For confirmation of the cap algorithm after committing it,
use a separate seed 619783, 32 new programs in both orders,
using the draw sequence and ranges specified for seed 364877.
Keep the integrated seed untouched. Run the same STEP, wall
motion and two-resolution fresh edit checks. On every edited
mesh also record exact f32 edge incidence, genus, face-wise
corner cosines, welded normal cosines and mesh cost. Preserve
all ordinary difference misses in the combined result. Use
a separate layout count to decide cap correspondence.


#### Guarded joined cap reuse

Keep independent fresh results visible. For a fixed stock,
pose, resolution, tool order and operation history, retain
the cap indices on new material stations in native code.
Check the [phase edits](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/joined-caps/phase.json)
at both resolutions. Require all 104 layout switches to
accept the original indices with matching boundary, orientation
and tags. Preserve the other 1,240 edits and all 4,224
development and confirmation endpoints. Require exact f32
edge incidence, genus, positive face-wise cosines, volume
and rail accuracy as in the cap correspondence protocol.

Exercise all 352 [center line rotations](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/joined-caps/reuse.json).
Reject all 122 inversions before loss evaluation. Report
coverage on the remaining 230. Enforce geometric checks on
actual output coordinates. Rotation magnitude alone cannot
decide validity. Test stale identity, changed resolution,
incompatible stock, contact, separation and containment.
A failed step must leave the original plan reusable. Compare
runtime with fresh construction. Retain the experimental
feature boundary, STEP and motion controls and the unused
integrated seed 364877.


#### Joined material motion on a retained mesh

Extend the [guarded plan](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-replay.md) with
double-precision positions and split normals at the moving
slots of the actual indexed sample. For the six tool inputs
at fixed stock and pose, pair every shared generator with one
position and both wall normals plus the cap normal. Require
no motion on static slots or cap normals. Check the full
native directional and reverse maps including the accumulation
of repeated corner forces. Use analytic motion in both directions
with no perturbed Boolean calls during differentiation.

Use all 176 prior overlap programs and the 56 angle programs
at both resolutions. Require maximum absolute errors below
1e−7 on fields and 1e−6 on their rates against an independent
placed material reference, complex step and extrapolated long
double probes. Keep both ordinary step sizes, f32 rounding
errors and layout changes separate. Report absolute and relative
errors, dot products, mixed position and normal losses, signed
volume slopes within 1% of the analytic slope with a unit floor,
and the cost of capture, replay, forward and reverse. Test at
base and after a successful edit. Reuse all signed and rotation
guards, reject stale samples before returning gradients and
retain STEP, pose and public controls. Stock derivatives, pose
derivatives and production solver admission remain separate
gates. Keep seed 364877 unused for this local stage.


#### Rigid motion of the retained joined mesh

Extend the [six-input map](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-gradients.md)
with X then Z rotation in degrees and three translations
in mm. Retain the originating program and settings. Treat
an explicit placement edit as a parameter on that plan.
Recheck orientation and exact f32 incidence after placement.
Reject stale evaluations and incompatible stock. Preserve
unrounded moving positions and split normals across the
entire mesh, including its outside fillets. Measure any loss
from using quantized fixed slots as the local reference.

Use all 232 programs at 24 and 48 segments and the same
positive first radius edit. At both states check all eleven
independent inputs and one mixed loss. Require 1e−7 field
and 1e−6 rate accuracy on unrounded buffers against independent
rigid transforms and derivatives. Compare native replay with
both signs at 1e−4 and 1e−5 degrees or mm. Require zero
normal motion under translation and zero signed volume rate
under rigid placement to 1e−6. Keep previous gradient, STEP,
guard and cost checks. Include a large tilt beyond 90° and
a translation that collapses vertices at f32 precision.
Reject the collapsed trial without invalidating the plan.
Report fresh layout changes and precision disagreements
separately. Keep seed 364877 reserved for stock, pose and
production integration.


#### Joined stock motion

Extend the [placed mesh](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-placement.md) to XYZ
box lengths and a shared fillet radius where present. Keep
the lower corner fixed in the local frame and the two tool
centers independent of the box dimensions. Bind the original
stock construction and edge selection explicitly. Cover plain,
one vertical, four vertical and fully rounded stock. A plain
box has no fillet parameter. Refuse unsupported selections and
incompatible programs. Avoid inferring stock identity from the
output triangles.

Use the same 232 programs and two resolutions. Check new
directions at base and after a stock edit. Compare the entire
unrounded mesh against independent local geometry and motion
including height at both bore walls and split normals at the
outside blends. Require 1e−7 field and 1e−6 derivative accuracy
for forward rates, mixed reverse contractions and same-plan
central differences at 1e−4 and 1e−5 mm in smooth regions.
Check the volume slope within 1% of max(1, absolute analytic
slope) at fine resolution. Exercise both signs, freshly rebuilt
solids and STEP imports for the edited stocks. Count switches
in vertex count, material correspondence and connectivity
separately. Probe radii on either side of the sag subdivision
threshold and edits into a bore or a collapsed round. Reject
unsafe trials and verify restoration. Preserve the eleven-input
checks, signed guards, public refusal and paired cost comparison.
Keep 364877 untouched until integrated evaluation.


The [stock study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-stock-screen.md) fixes a
combined edit to 12.375 × 9.75 × 8.125 mm with 1.275 mm
rounds where present. Use it for native forward and reverse
tests at the second setting. Include the 116 cases per
resolution at ±1e−5 mm around the 80-segment sag boundary
on each side. Refuse a stale sample map if subdivisions
change. Confirm successful fresh capture and rollback.
Report the 58 coarse fillet slope misses per state separately
from derivative errors. Keep the 1% fine solid slope gate.


#### Owned capture for joined openings

Before public admission, connect the [native study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-stock.md)
to a capture that owns the data needed for backward and trial
evaluation. Start with a typed Rust program adapter behind the
study feature. Preserve the explicit stock, tool order, pose,
resolution and analytic shell. Require a forward pass without
retaining borrowed temporaries. Test a reverse pass after the
builder and temporary evaluations have gone out of scope.
A backward pass must not rebuild the Boolean or estimate
derivatives numerically. A trial must leave the original
buffers and reverse results intact, whether it passes or fails.

Match the [SolidGrad capture rules](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/diff.rs)
for program identity, exact parameter vector, circle and height
settings, expected topology, ordered mesh layout and gradient
retention. Report unsupported settings explicitly. Test an
independent program with equal values, a stale parameter,
mismatched settings, a stale signature, a value-only handle
and malformed force arrays. Distinguish a valid trial from
permission to reuse an existing forward handle. Include
the subdivision, contact and inversion controls and at least
one accepted edit followed by a rejected trial and rollback.

Use the existing 232 programs at both resolutions and both
stock states. Preserve 1e−7 fields and 1e−6 rates for the
retained positions and split normals, all eleven tool and
pose inputs and the active stock inputs. Verify one mixed loss,
the fine volume slope gate and STEP from the accepted geometry.
Report capture, replay, backward, memory and the cost of any
additional construction. Keep the exact public refusal and
the integrated seed 364877 untouched until the solver and
exchange paths have been tested together.


#### Binding joined openings to the SolidGrad program

Connect the [owned Rust interface](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-capture.md)
to the [SolidGrad program](../../crates/solidgrad-core/src/program.rs)
behind an opt-in feature. Use the real serialized operation
graph generated by [the drilling fixtures](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_double_drilled_rounds.py).
Match reachable node references, stock and edge query, both
tool constructions, full through depth and placement. Require
one axial span in the initial adapter. Explicitly reject a
wrong tool axis, altered edge selection, ambiguous midpoint,
blind cut, tangency, containment, separated tools or unsupported
downstream features. Keep the ordinary public path unchanged.
Do not dispatch from the numeric values alone.

Use [expression duals](../../crates/solidgrad-core/src/expr.rs) to
map parameter rates into the kernel and transpose back to
the original parameter order. Verify constants, shared inputs,
a smooth nonlinear expression, a changed parameter order,
a dead branch and a nondifferentiable tie. A missing derivative
must give an explicit failure. Preserve exact reuse validation
including the original program allocation and parameter bits
even if different parameters evaluate to the same dimensions.

Use all 232 programs with both stock states and resolutions.
Check 1e−7 fields and 1e−6 derivative errors against the typed
reference, retained central differences in smooth regions and
an independent mixed loss. Check the STEP of accepted edits,
signature and layout guards, value-only use and rollback.
Measure expression binding, new capture, accepted trial and
backward separately. Keep the ordinary near-contact comparison,
the fine slope gate, and the existing control cases. Reserve
364877 until the integrated solver and exchange candidate.

#### Joined openings through PyTorch

Expose the [SolidGrad graph capture](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-program.md)
through an explicitly opt-in [Python extension](../../crates/solidgrad-py/src/lib.rs).
Use existing [PyTorch autograd](../../python/solidgrad/autograd.py)
where its buffer and metadata contracts can be met. Keep the
default build, ordinary public capture and exact refusal unchanged.
Measure the cost of binding, buffer copies, forward, backward,
accepted and rejected trials. Verify the loaded extension for
both builds and restore the default build after testing.

Use the same 232 programs, two stock states, one height span
and both resolutions. Require native f64 positions and split
normals within 1e−7, exact ordered mesh indices, face owners
and corner indexing. Test float32 output against the cast of
the f64 reference. For CPU float64 match the recorded mixed
loss gradients within 1e−6. Test position-only and normal-only
cotangents, shared parameters, inactive inputs, no-grad, value-only
retention, repeated backward with a retained graph and reuse
after releasing other handles. Report first-order limits.
Check actual volume and surface metadata semantics before
exposing them. Do not invent unavailable diagnostics.

Exercise signature, layout and stale program guards, unsupported
graphs, lost correspondence, malformed buffers, a nonsmooth
tie and rollback after an invalid trial. Reimport edited
STEP from the accepted Python handle. Keep the known coarse
slope and near-contact misses and public web controls visible.
Leave integrated solver recovery, GPU checks and seed 364877
for the corresponding later evaluations.

#### Joined openings in the optimizer

Connect the [opt-in capture](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-torch.md) to
[TrustRegionAdam](../../python/solidgrad/optim.py) without changing
the default geometry backend. First reproduce the ordinary
refusal and the incompatibility of independently captured
plans for indexed losses. Evaluate every candidate through
the accepted parent. Require matching program, signature and
ordered layout before an indexed loss. Reuse accepted trials
in the next forward. A rejected candidate must not become the
next parent or overwrite the best fit. After exhausting the
backtracking budget, preserve the original material plan and
restore parameters, optimizer moments and auxiliary tensors.
Exercise a shortened step and a complete rollback, including a
loss rejection and a topology or inversion rejection. Check
nonfinite loss handling. Verify the last and best parameter
vectors against their own retained outputs.

Use the eight ordered 1.875° fixtures at both circle settings
for a controlled recovery test on all four stocks. Include
independent targets for stock, tool and pose edits. Report
which dimensions are fitted and which are fixed, initial
offsets, bounds, step sizes, convergence, valid-solid rate
and failures. For identifiable single-input recovery target
absolute errors below 1e−3 mm or 1e−3 degrees in 200 steps.
Measure more difficult coupled fits separately. Reimport the
best edited STEP in OCCT against the fitted dimensions to
1e−8 relative volume and 1e−6 mm support accuracy. Record
capture reuse, trials, loss calls, rejection reasons, runtime
and memory. Retain the PyTorch gradient, public refusal and
default optimizer tests. Hold 364877 for a committed integrated
candidate after the development checks.

#### Integrated joined-opening evaluation

Rehearse the [joined opening protocol](#a-joined-opening-from-two-overlapping-bores)
on the existing development cases before releasing the
reserved draw. Use the verified [solver](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-solver.md)
and opt-in Python extension. Combine existing checks in a
resumable driver keyed by full inputs and code and binary
revisions. Keep stock, drill order, settings, case counts,
units and reference implementations explicit. Test both
resolutions on the original geometry and after an edit.
Separate geometry, STEP, derivative, mesh, optimization and
performance outcomes. Retain every refusal and record a
failure reason for each unmeasured quantity. Compare OCCT
solids and independently constructed mass properties alongside
the signed volume of the fitted mesh.

For controlled recovery across the wider gap range, fit
height first, keeping the current geometry and pose as
fixed priors. Use an independent 0.137 mm increase, absolute
height error below 1e−3 mm and the same 200-step budget
and 384 known station correspondences as the development
fit. Use the local cosine-law reference at the actual
placement. This case exercises movement of the full upper
rim without moving the tool intersection across contact.
Retain the harder coupled recovery cases separately. For
tool motions keep the signed, gap-limited probes, ordinary
difference misses and independent gradient references.
Do not infer accuracy near contact from a height fit.

For each accepted state require the analytic centroid within
1e−6 mm of each OCCT solid. Compare centroidal inertia tensors
in world axes at unit density to 1e−8 relative Frobenius error
between reimport and rebuild. Compute volume slopes by reverse
mode on the actual indexed triangles, using a unit floor for
relative errors and 1e−6 absolute for rigid motion. Use a mixed
quadratic loss for the forward/reverse check. Require 1e−7 on
fields and 1e−6 on native rates, contraction and extended probes.
Keep both ordinary two-sided errors at 1e−6 as separate outcomes
for the cosine-law and retained native evaluations. Use the
existing gap-limited tool steps and 1e−4 and 1e−5 for the stock
and pose. Compare fresh builds on both signs of the smaller
first-radius step against trial vertices as sets to 1e−7 mm.
Track changes of layout separately. Time every phase and record
per-process high-water memory. Treat concurrent validation
timings as workload measurements only.

Commit the driver, its gates and the exact candidate before
drawing seed 364877. Execute the specified 32 overlaps in
both orders without replacement or retuning, including any
rejections. Report the earlier coarse and near-contact
limitations separately from new failures. This evaluates a
restricted experimental domain. Preserve ordinary exact
refusal until a specific admission decision.

#### Explicit joined capture

Provide a documented opt-in capture entry point on a compiled
SolidGrad program. Keep ordinary capture, direct export and exact
Boolean behavior unchanged, with a clear diagnostic when
the study extension is missing. Use the accepted handle for
forward, reverse, optimization, guarded trials and STEP.
Document supported graph structure, settings and derivative
domain. Avoid exposing unsupported distance or simulation
queries. Do not imply compatibility with arbitrary solids.

The [reserved evaluation](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-reserved.md) used
a mandatory X rotation, Z rotation and translation. Permit
omitting any subset of those three in the same order.
Omitted transforms are constant identities. Keep exact
selection and through-depth checks. Reject reordered axes,
unsupported rotations and extra operations rather than
discarding them. Measure the unplaced baseline first.

Use all eight subsets on the eight ordered 1.875° development
programs at both resolutions. Compare each with the previous
explicit identity completion on the same active inputs.
Require identical incidence and face owners, 1e−7 on position
and normal fields, 1e−6 on native rates and reverse losses,
and matched physical parameter columns. Test initial and
height-edited handles, with valid fitted or edited STEP and
the existing independent analytic volume and trim gates.
Test a shared parameter and a refused trial without losing
the accepted plan. Exercise a controlled fit through the new
interface. Recheck both extensions, the 116 public controls,
solver tests and archived integrated results. Keep the 32
reserved draws as regression data and use a new independent
cohort for future generalization claims.

#### Continuous solid volume gradients

The [whole-box fillet study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/box-blends.md#whole-box-fillet-refinement)
and both [joined cohorts](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-reserved.md) show
that accurate mesh motion can yield a biased volume slope.
Separate a native continuous volume and its parameter gradient
from the existing signed triangle volume. Keep the meaning of
the existing mesh measurements and the original slope failures.
Prefer reusable stock and opening measures with explicit
geometric validity over corrections fitted to a mesh setting.

Start with the [accepted joined captures](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-api.md)
on plain and rounded boxes. Include both orders, both settings,
all active inputs, shared parameters and both initial and fitted
heights. Compare all 232 development programs and the 64 prior
reserved orders as regression data. Require relative solid
volume error below 1e−8 against the independent disk union
and OCCT STEP data. Require absolute gradient error below 1e−6
against independent area and stock derivatives, including
zero under placement. Compare analytic forward and reverse,
PyTorch and two-sided numerical probes at both existing steps.
Retain ordinary difference disagreements near contact. Reject
invalid reuse and nonfinite seeds. Record resolution differences,
runtime with warmup and at least five repeats, and the
unchanged mesh errors. Keep the boundary, STEP, web and
solver controls. Do not infer support for arbitrary solids,
centroid or inertia derivatives from this gate.

As a controlled downstream check use the fully rounded stock
on the two ordered 1.875° development programs. Fix every
other parameter. Compute a target volume from independent
OCCT cuts with outer radius 1.40 mm. Starting at 1.25 mm,
use at most eight scalar Newton updates bounded to [1.05,
1.55] mm, stopping below 1e−9 mm³ residual. Compare the
continuous and mesh losses at both resolutions on identical
material plans. Require radius error below 1e−4 mm and
reimport all fitted STEP files. Report any disagreement
between volume loss and actual fitted dimensions.

### Perpendicular hole through round stock

Screen a common nonparallel curved intersection using ordinary
exact SolidGrad. Use a vertical cylinder of radius 5 mm and height
16 mm with an X-directed through-drill of radius 1.5 mm,
centered at height 8 mm and Y offsets 0, 0.35, 1.5 and 3.4 mm.
Extend the drill from −7 to 7 mm. Include a separated control
at offset 7 mm. Try direct STEP and capture separately at 24
and 48 circle segments. Test both an independent OCCT cut and
a one-dimensional integral of the removed volume. Require one
valid solid, planar and cylindrical supports with trims within
1e−6 mm at 17 fractions, relative volume error below 1e−8,
and mesh volume error below 1%. Count refusals as missing
coverage. Flag any apparent success on wrong geometry.
Record OCCT reference residuals separately. The old test of
a decrease in mesh volume cannot establish the target.

The [initial screen](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/joined-volume.md#perpendicular-drilling-screen)
shows off-support LINE edges on all four intersecting STEP
exports. Trace shared edges from intersection and splitting
through STEP reconstruction. Distinguish coarse topology
samples from the emitted trim model. Require a supported
curve to follow both cylinders through its interior. Test
both support equations, continuity, seam use, vertex sharing
and the two branches of the analytic intersection. Keep the
original gates, separated control and prior trim controls.
Do not fit a curve through arbitrary triples of mesh vertices.

[Round 62](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cross-drill.md) passes the original STEP cases
and all 90 accepted imports across 34 programs. Preserve the
signed offsets, reversed tools, spun seams, edited radii, two
resolutions, shared edges and direct and handle exports. At 0.0001
mm clearance four configurations still refuse exact construction.
Track the two opposing patch extremes and the available stock rim
stations there. Require clearances down to 0.0001 mm to yield
correct solids before claiming thin-wall coverage. Keep the four
separated coarse mesh misses visible.

### Material angle on transverse cylinder trims

Start with the [34 programs](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_cross_drill.py)
and [motion evidence](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/cross-drill/slope.json.gz) in v1.62.
At each resolution require the same 30 accepted meshes, positive
oriented area, closed incidence, zero local or full fallback probes
and the 1% solid slope limit (absolute 0.01 mm² for zero).
Use both 5e−6 and 1e−6 mm drill radius probes. First repair all
88 comparable cut stencils and retain the 16 stationary stencils.
Require signature, layout and orientation stability on both sides,
positions and normals within 1e−7 of frozen replay, velocities and
both weighted pullbacks within 1e−6 of fresh and frozen differences,
forward/reverse position contraction within 1e−6 and per-vertex
fixed-angle velocity within 1e−6. Check the two cylinder constraints,
both branches, the rotated seam and the derivative of the normals.
The 16 unstable stencils at |Y| = 1.5 mm remain in the denominator.
Account separately for changed topology, changed layout, failed
fresh builds and rejected replay. Require safe rejection or valid
rebuilds. Do not differentiate through a silent change of samples.

Derive the missing tangential row from the actual sampling rule.
Verify provenance before specializing the minimum-norm convention.
Exercise offset, stock radius, placement, mixed motions and fresh
held-out parameters separately before generalizing. Retain the
STEP, blend and parallel controls. Keep unsupported thin walls,
edits at changes of sample count and all unrelated curves explicit.

#### Combined drill motions

Use [the combined driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_cross_motion.py).
At 24 and 48 segments, differentiate stock radius, tool radius,
Y and Z offsets, tool spin, output X rotation and translation,
plus the fixed mixed direction. Apply the same layout, replay,
velocity, position and normal pullback and contraction limits
to both steps. Compare each trim point with the independent
two-cylinder formula in the placed frame to 1e−6. Only the two
additional seam samples may move under pure spin. Require one
valid solid with the prior STEP support, shared-edge and volume
limits before and after a 1e−4 mixed edit.

Start with four development cases. Freeze code before drawing
12 additional cases with seed 582017, alternating tool directions
and mirrored offsets. Stock radius spans 4.65 to 5.8 mm, drill
radius 1.1 to 1.55 mm, offset magnitude 12% to 75% of their
difference, drill height 5 to 11 mm, seam spin 10° to 60°,
pose −40° to 40° and translation −4 to 4 mm. Count every attempt.
No tuning on this cohort. Retain any misses before further work.

[Round 63](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cross-motion.md) passes all 88 comparable cut
stencils, 16 stationary stencils and 512 combined checks. The
reserved set is now regression data. Sixteen aligned stencils
still miss. Across the 16 distinct signed geometries involved,
two fresh builds refuse the operation.

#### Cap alignment on a transverse drill

Use the [aligned edits](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_cross_layout.py) at
Y = ±1.5 mm, tool directions ±X, starting radius 1.5 mm and
central steps 5e−6 and 1e−6 mm. These small edits preserve the
physical through-drill topology. Require correct fresh construction
and shared STEP boundaries for all 16 edited configurations through
direct export and both capture routes. Retain the original STEP
gates. Each requires one solid, correct support and winding on
both branches and positive mesh orientation. Recheck independent
OCCT cuts and integrated volume. Preserve the 30 previously
accepted configurations and their 90 STEP imports.

Require all 16 aligned radius stencils across both resolutions to
meet the same derivative and correspondence limits. Preserve
shared cap vertices and valid partition trims. Do not match by
signature alone, snap the requested radius to alignment, waive
a cracked shell or suppress a genuine change of sample count.
Record changes to the actual band decomposition. Exercise both
sides of the stock seam and additional rotations and cap stations
independently. Keep the thin-wall cases and coarse separated
failures visible. Recheck the combined development and reserved
motions, STEP and the existing blend and parallel controls.

[Round 64](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cross-layout.md) passes all 16 aligned stencils
and all 48 STEP routes for the edited cases. Keep these and the
rotated and scaled checks as regression data. The two derivative
steps sample a local neighborhood. The mesh can still change at
other parameter values.

#### Thin walls on a transverse drill

Resolve the four refusals at |Y| = 3.4999 mm for radius 1.5 mm
in the 5 mm stock. Start with the existing [programs](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_cross_drill.py).
Keep both offset signs and both axial directions. Trace available cap
stations between opposing patch extrema. For each of 0.01, 0.003,
0.001, 0.0003 and 0.0001 mm radial clearance, check the original
placement and rotations of the tool around the stock axis by half
a stock interval and 17°. Check both signs and directions at every
placement. Count every refusal. Exercise exact internal contact
separately. Do not bridge a physical opening, alter the requested
dimensions or infer disjointness from missing intersection samples.

Require one valid solid, shared directed edges, two complete
intersection rings, the prior STEP support and volume limits and
closed oriented meshes at both resolutions. Retain direct and
captured STEP reimport and independent integrated volume. Inspect
the thinnest ligament in the B-rep and the mesh independently.
Report construction and motion separately. Keep the 1% mesh slope
gate and all existing velocity, pullback and replay gates. Record
central differences at 5e−6 and 1e−6 mm even if truncation error
exceeds the velocity tolerance near tangency. Use the fixed-angle
analytic derivative and a step convergence study to distinguish
finite difference error from incorrect correspondence. Keep local
and full fallback counts and all prior alignment and mixed probes,
blend and parallel controls and the four coarse separated misses.

#### Correspondence on a thin transverse wall

[Round 65](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cross-wall.md) admits all four previously refused
0.0001 mm walls. The original 120 passing central stencils must
remain green. Keep the 16 newly measurable stencils with their
current 5e−6 and 1e−6 mm steps and 1e−6 absolute velocity and
pullback thresholds in the historical comparison. The finite
difference itself can miss this threshold near a square-root
singularity. Separate errors in the kernel, loss of layout and
truncation in the comparison. A stable signature by itself does
not establish correspondence.

Use the [complete clearance sweep](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_cross_wall.py)
as development data. For all 60 positive walls, both resolutions
and signed steps 5e−6, 1e−6, 5e−7 and 2.5e−7 mm, require closed
positively oriented fresh and replayed meshes. Target no changes
in layout or signature on these 960 edits. Require positions and
normals within 1e−7, analytic velocities and adjoint contractions
within 1e−6 and volume derivatives within 1% of the circumference
integral. Require two-level Richardson comparisons for both fresh
and replayed velocities and both pullbacks using the two smallest
steps to pass at 1e−6. Retain both raw central differences.
Preserve safe rejection at exact contact and explicit detection
of genuine sampling changes.

Retain all three STEP routes and their prior limits. Require
centerline thickness after STEP reimport to match the requested
clearance within 1e−6 mm. Keep positive mesh thickness and limit
relative centerline thickness error to 2% across these programs.
Do not trade the existing derivative and STEP checks for this
local measurement. Audit new placements before claiming coverage
beyond the tested angles, offsets, radii and clearances.

The [scale screen](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_cross_scale.py) with `--thin`
checks both directions and offsets after scaling by 0.25, 0.5,
2 and 4. Preserve all 16 STEP passes and correct shared curves
even when the refined arc spacing is below the coarse weld tolerance.
Require correspondence for all 64 scaled edits. Retain all 32 raw
velocity stencils. Add the same convergence and weighted derivative
checks, scaling the probe steps with the part.

#### Volume slope over thin-wall placements

The [edit study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cross-correspondence.md) preserves all
960 signed thin-wall edits and all 64 scaled edits. The corresponding
mesh slope is still sensitive to the choice of partition and
diagonals. Freeze the [128-case screen](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/screen_cross_clearance.py)
with seed 930416 as development data. Keep the two outliers at
indices 61 and 96. Require 128 valid, closed meshes, positive
triangle area projected onto each corner normal, no more than 2%
centerline wall error and less than 1% relative error against the
independent solid volume derivative at every placement. Test the
two outliers through all three STEP routes and the complete weighted
motion protocol at both resolutions, even after their slopes pass.
Compare native slopes to central differences of actual mesh volume
and continuous volume separately.

Investigate the contribution of the stock strips to the mesh volume
derivative across the full refinement interval. Preserve the original
60 clearances and 16 scaled solids, including all signature, layout,
orientation, velocity, replay, gradient and export checks. Retain
the 24 neighbor cases. Reject replay across changes of the material
grid and count every edit. Retain exact contact as unsupported until
the intersection is certified. Track vertices, forward time, reverse
time and retained export cost on the same four CPU programs.

[Round 66](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cross-correspondence.md#final-placement-results)
passed 128/128 with the revised rule and 128/128 on a single
confirmation run with seed 714283. Retain both sets as regressions.
The scope is local to perpendicular through-drills. General offsets,
freeform surfaces, arbitrary Boolean sequences and held-out parity
need separate evidence.

#### Diagonal transitions in a refined strip

The [new boundary cases](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cross-correspondence.md#a-remaining-diagonal-switch)
deliberately straddle the 6p decision in a refined cap. Use
`validate_cross_correspondence.py --transitions` to reproduce
12 nominal models with 96 signed edits. Keep the layout target
separate from correct derivatives under the frozen plan. Require
all 96 signatures, point and triangle layouts, fresh and replayed
orientation, positions and split normals within 1e−7 and all 12
fresh and replayed extrapolations within 1e−6. Keep the same
raw steps and the 1% continuous volume slope limit. Retain every
wall and placement regression above, including the six changes
of sampling level among the 24 neighbors. Require safe replay
rejection at genuine topology changes.

A new discrete threshold can move the same defect to another
clearance. Check both sides of each new decision. Investigate
a triangulation held constant over a whole refinement level
with lower stock-wall flux error, or a separate explicit map of
the material coordinates carried by a capture. A changed set of
indices still counts as a switch even if a transfer is available.
Do not remove stock triangles from the volume derivative. Report
sample count, memory and cost alongside geometry and gradients.

[Round 67](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cross-diagonals.md) removed all 48 layout
changes at 6p. Keep all 96 edits, 12 extrapolated checks,
the two resolutions of the 3.49 mm pure-spin test and the
additional 128 placements with seed 821056 as regressions.
The new spin test checks the entire mesh for motion away
from the two trim seams.

#### Inclined through-drills on round stock

Use the [inclined baseline](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cross-diagonals.md#inclined-drills)
and [probe](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_oblique_drill.py). A 5 mm radius
cylinder spans z = 0 to 16 mm. A 1.5 mm radius, 20 mm long
tool has midpoint (0, y, 8) mm, axis ±(cos β, 0, sin β),
and y in {0, 0.35, −2.5} mm. Test β in {0°, ±5°, ±30°}.
At the round 67 baseline all 24 inclined cuts refused construction.
Retain all six zero-angle controls. Both ends of the tool and
the rim of the stock clear the intersection at these dimensions.

1. Establish the two analytic intersection branches in the
   stock and drill frames. Require both branches to close with
   winding magnitude one about the tool. Check points on
   both cylinders within 1e−8 mm, sampling error between
   stations and the behavior as β tends to zero. Vary stock
   and tool radius, tilt, offsets, direction and placement.
   Exclude partial cuts and contact from any new full-span
   shortcut. Include end clipping, cap clipping, grazing,
   disjoint, parallel, nearly perpendicular and reversed
   operand controls. Never treat a missing branch as a proof
   of separation.
2. For all 30 models require direct STEP and both retained
   exports at 24 and 48 segments, shared oriented edges,
   one valid OCCT solid, two complete trims, support within
   1e−6 mm and relative volume error below 1e−8. Compare
   with independent OCCT cuts and the transverse removed
   volume divided by cos β. Require closed and consistently
   oriented meshes, positive signed volume and relative
   mesh volume error below 1%. Keep the full perpendicular
   regression suite, including the four separated coarse
   mesh misses, explicit.
3. Require native analytical seeds for radius, axis tilt,
   offset, seam spin, axial placement and a rigid transform.
   Test fresh and replayed layouts and split normals to 1e−7,
   position and normal contractions, velocities and independent
   trim motion to 1e−6 at centered steps 5e−6 and 1e−6 in
   parameter units. Require mesh radius and nonzero tilt
   slopes within 1% of the integral derivative, with the
   degree conversion explicit. For the zero tilt control,
   verify the continuous derivative is zero and report the
   absolute mesh residual. Separate discrete sampling changes
   from derivative defects. Keep unsupported derivatives
   explicit and record fallback counts.
4. After the fixed cases, freeze the implementation and test
   an independent range of fully spanning tools with both
   axes in general poses. Publish a seed and ranges before
   the run and keep all attempted results. Measure capture,
   reverse, export cost, vertex counts and peak memory.
   No parity claim follows from the fixed cylindrical cases.


For the first independent motion check use Python
`random.Random(420681)` as in the [inclined driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_oblique_motion.py).
Freeze code before running all 16 draws at both resolutions.
Vary stock radius 4.4–5.4 mm, drill radius 1.1–1.65 mm,
offset magnitude 8–75% of the radius difference, height
7.25–8.75 mm, spin 8–72°, X rotation −55° to 55°,
X translation −5 to 5 mm and tilt magnitude 2–32°.
Alternate direction, offset and inclination signs. Keep the
tool length at 20 mm. Each state has eight unit directions
and a mixed edit at two step sizes. Require the same motion
and volume limits and validate retained STEP before and after
a 1e−4 mixed edit. Count any refusals, replays or slope
misses explicitly. This covers an X rotation and translation
of the assembled part. Rotations about arbitrary axes and
independent stock and drill poses remain broader targets.

For a second confirmation after fixing the uniform cap
ordering, draw 16 new models with `random.Random(965037)`
from the same ranges. Apply another 37° Z rotation after the
variable X rotation and translation. Invert this transform
independently for the trim checks. Keep all the same limits,
including both mesh resolutions. Measure chord sag against
each support within 0.001 mm and separately report spatial
distance from the analytic angular midpoint. The first draw
now serves as regression coverage. Also retain all 96 signed
radius and offset edits across the [interior alignment](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_oblique_diagonal.py)
at 0° and ±30°, checking both orientations and signs of offset.

#### Finite clearance on offset through-drills

The [finite tool screen](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/inclined-drill.md#finite-clearance)
finds 16 valid cuts that OCCT builds and the independent
radius bounds exclude. Start with [the generator](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_drill_span.py)
and [its audit](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/check_drill_span.py). Keep all eight
long-tool controls, recover the eight stock-limited and eight
tool-limited cuts with 0.05 mm clearance. Reject the 16 negative
clearance controls from the complete-ring construction. Check
the span argument at zero offset, perpendicular axes, both signs
of tilt, asymmetric tool start and end distances, near-contact
and a range of offsets and scales. Treat equality as contact.
Separate any other valid clipping path from complete loops.

1. Require a bound over the whole overlap. Prove that the
   numerical search cannot convert an underestimated maximum
   into admission. Include an explicit numerical guard at each
   finite end and a conservative fallback for uncertain cases.
2. Preserve the [inclined gates](#inclined-through-drills-on-round-stock).
   Compare direct and both retained STEP exports with OCCT
   and the full-cut integral. Check both trim supports and
   signed volume, include end motion while the tool clears,
   and ensure the topology checks detect genuine clipping.
3. Record all failures including those caused by tessellation
   near a stock cap. Tighten positive and negative margins
   independently before testing a new frozen cohort. Record
   the seed and limits before running that cohort. Retain all
   perpendicular and inclined data as regressions.

Use all 24 complete cuts of the finite tool screen for motion.
Add two independent axial lengths before and after the closest
axis point to the eight inputs of the inclined study. Require
zero geometric derivative for either tool end while the cutter
spans the stock, and reject replay after a true clipping edit.
Use both resolutions and the same tolerances as the inclined
study. In addition sweep positive and negative distances to
the four end planes down to contact, keeping all results.

After the fixed screen, draw 16 new states with Python
`random.Random(678259)`. Draw R in [4.4, 5.4], r in [1.1, 1.65],
offset magnitude 50–85% of R − r, tilt magnitude 14–33°,
spin 8–72°, X rotation −55° to 55°, X translation −5 to 5 mm
and clearance 0.02–0.12 mm in that order. Use a final 37° Z
rotation. Cycle the closest end over lower stock, upper stock,
tool start and tool finish. Alternate tool direction and vary
offset and tilt signs. Keep the opposite end of the drill
10 mm from the axis crossing. Check the same motion, export
and volume gates including asymmetric end motion. Record any
failure without changing this sample.

At `9473ca04` the narrow stock-end sweep and some seed
678259 cases produced open meshes. After a boundary-preserving
triangulation change, retain all previous cases for regression
and draw a further 16 with `random.Random(684903)`, identical
ranges and sign schedule. Keep all tolerances. For the small
margin sweep use both directions at 30° magnitude and 2.5 mm
offset magnitude. For each of four ends use zero and both signs
of 0.05, 0.01 and 10⁻³ through 10⁻¹⁰ mm by decade. Require
every accepted mesh to close with positive volume, compatible
corner normals and matching STEP. Require the tested contacts,
negative margins and 10⁻⁹ and 10⁻¹⁰ mm gaps to stay out of the
complete-ring path.

The [round 69 results](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/finite-drill.md) cover the
clearance bound, near-cap mesh repair, independent end
motion and clipped controls. Seeds 678259 and 684903 now
belong to the regression set.

#### Blind drills on round stock

Start with the [36 blind cuts](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/finite-drill.md#blind-drill-baseline)
and [measured motion failures](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/finite-drill.md#perpendicular-blind-motion).
The terminal disk sits strictly inside the stock, and
the entrance end clears it. Require one complete opening
and one circular floor for either cutting direction.
Recover the 24 refused cuts at ±30° and preserve all 12
perpendicular cuts. Also test the reversed parameterization
with the start disk interior. Keep both through-drill
protocols and exclude contact, clipping and unsupported
partial arcs from any complete-ring route.

1. Prove separation at the entrance and strict containment
   of the terminal disk before selecting one wall branch.
   Check both stock caps, the tool limits and finite
   face bounds. Include explicit margins and controls
   where either end fails. Verify reciprocal sewn edges,
   the shared trim and floor circle, with no far-side hole.
2. Reimport direct and retained STEP with OCCT. Require
   one valid solid, two cylindrical supports, three
   planar supports, relative volume error below 10⁻⁸
   and sampled support errors below 10⁻⁶ mm. Use the
   half-through integral with signed floor depth, and
   compare to a separate OCCT cut. Check actual geometry
   at both zero and small nonzero inclinations. Require
   closed oriented meshes at 24 and 48 segments with
   positive signed volume and less than 1% relative error.
3. Use the [inclined motion gates](#inclined-through-drills-on-round-stock)
   on stock and tool radii, lateral offset, height, spin,
   pose, tilt, axial floor station and entrance distance.
   Include the three [baseline directions](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_blind_motion.py),
   mixed motion, replay and adjoint checks. Test both
   fixed-angle rim motion and the moving disk independently.
   Require zero end motion for a clear entrance. Compare
   radius, floor and nonzero tilt volume slopes to 1%
   relative error, with a 10⁻⁴ mm³ per degree absolute
   tolerance for zero tilt slope. Count layout switches,
   failed captures and topology refusals separately.
4. After the fixed cases, freeze a fresh seed, pose and
   parameter ranges before a new independent evaluation.
   Keep all earlier failed runs. Report stability, CPU
   latency and peak memory separately from coverage.

Run [the motion protocol](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_blind_motion.py)
on all 36 fixed cuts with 19° spin, 13° X rotation and −2 mm
X translation. Test both axial parameterizations at both
resolutions. Keep the unposed spin-zero baseline and tiny tilt
edits separately. Use steps of 5e−6 and 1e−6 on all ten inputs
plus one mixed direction and reimport a 1e−4 mixed edit.
Check the center, area and orientation of the planar circular
floor within 10⁻⁶ mm, 10⁻⁸ relative and 10⁻⁶ respectively.
Require both loops to have two mesh uses per edge, support
residuals below 10⁻⁸ mm and radial sag at most 0.001 mm.

Then draw 16 states with Python `random.Random(705341)`.
Use R in [4.6, 5.4], r in [1.15, 1.65], offset magnitude
10–50% of R − r, height 6.5–9.5, spin 7–68°, X rotation
−51° to 51°, X translation −4 to 4, tilt magnitude 12–30°,
floor station −1.4 to 1.4 and entrance distance 9–12 in
that order. Lengths are mm. Alternate direction each case,
offset sign every two and tilt sign every four. Apply an
additional 37° Z rotation after translation. Use both
parameterizations with identical checks. Keep failures.

The [round 70 results](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/blind-drill.md) cover the
single-opening construction, material floor, centered edits
and inclined motion. Keep seed 705341 as regression data.

#### Blind floor clearance and contact

Start with [the 120-case depth screen](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/blind-drill.md#depth-limits)
at `4ce9ab0d`. The first safety priority is to prevent the
general perpendicular route from returning off-support STEP
edges at contact. Preserve every verified positive case.
Keep the full disk requirement for a single-opening hole.

1. On simple cylinder differences, establish which ends
   clear the infinite overlap and which disks are strictly
   interior. Require a guarded comparison using the actual
   disk constraint. Derive bounds over all material angles,
   including the zero offset limit. Avoid using guessed
   extrema or a few samples to certify containment.
2. Keep contact, a clipped disk and a strictly interior
   floor distinct. For the 24 nominal contacts and 24
   partial controls, require explicit refusal in exact
   mode unless a separate construction proves the output.
   Exercise direct export, fresh capture and both replay
   paths. A valid imported solid alone does not certify
   shared trim geometry. Keep the two previous contact
   support errors and the two partial captures visible.
3. Recover all 32 previously refused inclined interiors.
   Require the full [blind drill gates](#blind-drills-on-round-stock)
   on all 72 positive depth cases. Include shallow and
   deep cuts in both cutter parameterizations. Verify
   local angular motion, disk orientation and both walls
   even when the rim comes close to the floor. Retain all
   baseline, tiny tilt and through-cut checks.
4. Test each end independently. Sweep margins toward zero
   at several scales and include interactions with a
   nearby stock cap. Predeclare an independent cohort
   after the fixed cases. Record every refused positive,
   every partial build and any gate misses separately.

For the fixed cases use the same motion protocol, pose and
spin as round 70. For a fresh test, draw 16 cases with Python
`random.Random(719023)`. Use uniform draws in the following
order. Stock radius 4.6–5.4, cutter radius 1.2–1.6, offset
magnitude 0.05–0.40 times the difference of radii, height
6.5–9.5, spin 7–68°, pose −51° to 51°, translation −4 to 4,
tilt magnitude 14–30°, gap 0.003–0.09 and entrance 9–12.
Lengths are mm. Subtract the gap from the first contact
depth computed by independent angular minimization.
Start all signs positive and alternate direction every
case, offset every two, tilt every four and depth every
eight. Rotate the result a further 37° around Z. Keep both
parameterizations, both resolutions and all failures.

The [round 71 measurements](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/blind-clearance.md)
include the guarded disk bound and sampling experiments.
Keep seed 719023 for regression.

#### Shallow penetration and sampling changes

Start with the [96-case size screen](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/blind-clearance.md#wider-shallow-cuts-and-changes-of-layout)
at `fc31f33b`. These are development cases. Preserve the
nine misses and the 16 threshold pairs as distinct problems.

1. Recover the nine radius derivatives above 1% relative
   error while retaining all 87 previous passes and 96
   closed meshes. Preserve all earlier finite-end, shallow,
   inclined, blind and through-cut controls. Include the
   two 4 mm stock cases that opened during the rim-only trial.
   Do not change the slope denominator, remove the centered
   cases or substitute a continuous rate for the actual
   mesh derivative. Report both rates separately.
2. Compare the nine misses at both resolutions, in both
   cutter parameterizations and with fresh STEP reimport.
   Distinguish motion of each curved support, the planar
   floor and the tessellation on the two caps. Check the
   derivative against the independent circumference integral
   and the same native, frozen, fresh and adjoint gates as the
   [blind drill study](#blind-drills-on-round-stock).
3. Check each sampling decision by signed changes of
   10⁻⁶ and 5×10⁻⁶ mm, including a cap interval entering
   or leaving the refinement region. Verify both end
   meshes and report volume jumps, changes in connectivity,
   layout and signature. Require explicit refusal of
   incompatible replay. Seek a stable mesh over these
   changes without moving the switch into another tested
   neighborhood. A guarded refusal is a safety pass only.
4. Record the cost and peak memory for both shallow and
   ordinary cases. Compare equivalent operations against
   the previous implementation. Before new independent
   evaluation, freeze the candidate and predeclare a new
   sample with variable radii, offsets, spins and poses.
   Retain the size-screen seed 479105 as development data.


Use the [shallow motion driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_shallow_motion.py)
with seed 721946 after the nine development inputs. For
16 zero-based indices draw uniformly using Python
`random.Random` in this order. Use stock radii 4–7 mm,
drill radii 1–1.8 mm, zero offset on even cases or magnitude
0–0.45 mm on odd cases, height 6–10 mm, spin 3–81°, pose
−60° to 60°, translation −4 to 4 mm and inclination 0°
for the first two in each group of four or magnitude 3–10°
for the next two. Draw clearance 0.001–0.025 mm from first
contact on the entrance side and entrance distance 9–12 mm.
Start signs positive and alternate offset sign every two
cases, drill direction every four and inclination sign every
eight. Rotate all results an additional 37° about Z. Check
both axis parameterizations and both resolutions. Retain
all exceptions, refusals and threshold crossings.

#### Local sampling stability for blind cuts

Return to the [48 threshold pairs](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/shallow-motion.md#sampling-thresholds-remain).
Use `scripts/probe_shallow_alignment.py` and `scripts/probe_floor_sampling.py`.
Record the current counts, position and normal replay, median and
worst capture time, peak RSS, vertex counts, mesh volume jump and
first derivatives. Separate intentional remeshing from changes to
solid topology. An edit across a sampling threshold should preserve
the mesh layout and match both fresh endpoints when using a local
plan. Keep checks for incompatible reuse at real topology changes.

Require both directions of position and normal replay to match
fresh builds within 10⁻⁷, both meshes oriented and closed and
the floor derivative within 1%. Compare the central volume rate
against the independent reference with 1% relative error or
10⁻⁵ mm² absolute error for a zero reference. Report any mismatches
in signature, face identity, triangle connectivity and ordering.
Retain the 96 size and 84 alignment cases. Repeat with steps a
decade larger and smaller. Check neighboring depth and lateral
intervals for relocated switches. Compare the cost with the
existing adaptive policy before changing defaults. Preserve
thin-wall, through and multiple-drill behavior.

For independent local depth checks reserve 16 samples with
Python 3.12 Random(882527). Draw stock radius R in [4.5,6.5],
cutter radius r in [1.2,1.6], lateral offset y in [−0.35,0.35],
spin in [10,75] degrees and pose in [−50,50] degrees uniformly
in order. Use height 8, translation −2, inclination 0 and
entrance 10 as in `probe_floor_sampling.switches`. Set floor
to `r/2−sqrt(R²−y²)`. Cross the original decision using the
two original step sizes and both axis parameterizations. Alternate
entrance sign starting positive. Keep the sample unseen until
a candidate has passed the original depth and lateral pairs.

[Round 88](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/blind-sampling.md) passes 48 original,
96 scaled, 96 neighbouring and 64 reserved pairs with the
explicit `blind_drill` operation. Ordinary subtraction still
changes layout on all 48 original pairs. Seed 882527 is now
regression data. The extended inclined screen passed 71/72.

#### Inclined tip correspondence

Retain all [round 88 checks](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/blind-sampling.md#reproduction)
and both lateral groups in `scripts/probe_blind_sampling.py`.
Reproduce index 10 of `lateral` at the archived revision.
Compare an explicit reference interval for the cap partition
with a moving cap grid. A solution must preserve both closure
and material velocities. Moving the switch to another cap
station is insufficient. Bracket both extrema of each of the
24 tools at the nearest refined stock station. Test both
entrances and both axis parameterizations at 10⁻⁶ and 5 × 10⁻⁵
mm. Use the same replay and volume limits, report stale
rejections separately and compare forward, reverse, export and
memory costs against the fixed grid. Retain rejection of
through cuts, unresolved floors and invalid reuse.

Reserve 32 additional inclined samples from the `lateral`
generator, replacing the seed with 893009 and the count with
32. Use the unshifted offsets and both steps. Keep these
draws unseen until the development screen passes. Treat
882611 as development data.

[Round 89](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/inclined-tips.md) fixes both the original
inclined switch and two stale replays beyond the local interval.
The margin screen preserves all 96 inside edits. All 49 layout
changes outside the interval reject the earlier plan.
All 384 station pairs and all 64 independent inclined offset
pairs passed. Seed 893009 is now regression data.

#### Circular stock rotation invariance

Start from the [two rotation probes](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/inclined-tips.md#moving-the-grid).
Generate the same 48 cuts with `scripts/validate_inclined_tips.py`.
Rotating only circular stock about its own axis should preserve
the physical solid. Rotating the cutter by the opposite angle
and undoing the rotation after the cut should do so too. The
first has 35 pairs with at least one refusal. In the second
all 48 pairs change layout.

Separate pure stock rotation at a fixed offset from a simultaneous
offset edit. Test each of the 48 cuts with both rotation policies
at zero and ±10⁻⁶, ±10⁻⁴, ±10⁻², ±1 and ±19 degrees. Use the
existing lateral probes as combined motion controls. Count all
refusals. Check each accepted cut against the independent volume
and surface references, cap clearance, orientation and closure.
Reimport both direct and captured STEP on the first and last
nonzero angles. Require volume errors below 1% on the mesh
and 10⁻⁸ on STEP and support residuals below 10⁻⁶ mm. Report
mesh size and time by angle, including the zero-angle case.
A pure reparameterization should have zero continuous volume
rate. Measure the mesh bias and compare fresh, frozen and
reverse contractions separately. Keep the round 89 signature,
motion, cap partition and invalid-input checks.

Reserve 24 independent stock rotations for after the development
screen passes. Use the same tip generator with the lateral source
drawn from Python 3.12 Random(903113) and one tip per tool,
alternating lower and upper. Draw the rotation uniformly in
[−30,30] degrees from a separate Random(903117) stream.
Use both policies and the same geometry and STEP gates.

[Round 90](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/stock-rotation.md) passes 1,056 fixed-dimension
builds, 768 STEP imports and 96 simultaneous lateral and rotation
pairs. All 48 reserved rotation pairs and 96 STEP imports pass.
Both seeds are now regression data. The projected cutter controls
the stock seam and cap grid.
The fixed grid trades more samples for predictable motion. This
does not cover arbitrary trimmed stock.

### Two separated transverse drills

Use the [round 72 baseline](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/shallow-motion.md#two-separated-drills)
at `822f5628`. Hold the stock and both tools fixed while
reversing construction order. The eight single cuts must
continue to work individually. Separate validity of the
analytic solid, quality of the mesh, local motion and the
stability of edits.

1. Recover all eight refused parallel histories in
   [the 32-case driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_separated_drills.py).
   Keep the sixteen paired successes at 37° and 90°.
   Cover both drilling orders and all combinations of
   through cuts and blind floors. Require positive
   separation of the affected stock intervals. Keep
   overlap, cap crossing and tangency as distinct controls.
   Never infer that a seam in a partitioned wall is a
   physical boundary or that a second cut is a no-op.
2. For all 24 pairs require one valid solid, reciprocal
   half-edges and shared STEP trims before import. On
   reimport check one stock and two distinct cutter
   supports, two stock caps and each expected flat floor,
   orientation and placement. Include direct, retained
   and edited export. Require volume error below 10⁻⁸
   relative to the sum of independently integrated cuts,
   maximum sampled support error below 10⁻⁶ mm and a
   separate OCCT Boolean reference. Require closed
   oriented meshes with relative volume error below 1%
   at 24 and 48 segments.
3. Compare both drill radii against the separate
   circumference integrals within 1%. Test motion of the
   first opening after the second operation, including
   independent offsets, heights, blind depths, rotations
   and mixed edits. Require analytical seeding and the
   [blind motion gates](#blind-drills-on-round-stock).
   Keep first- and second-feature provenance separate.
4. Sweep relative azimuth and axial clearance to locate
   failure intervals. Preserve all prior shallow, blind,
   finite, through-drill and web controls. Record calls,
   peak memory and latency by history length and outcome.
   Freeze a new independent generator before drawing
   validation cases. Do not count the baseline as held out.

Use a stock midplane strictly between the two complete
drilling intervals as the first supported domain. Bound
each interval about the closest axial station by
(r + R |sin β|) / cos β for inclination β from perpendicular.
Require more than 0.00001 mm clearance at that plane.
Keep same-half cuts, overlap, tangency, crossing and
smaller clearances visible as separate controls. The
[paired motion driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_separated_motion.py)
tests the 24 fixed orders at 24 and 48 segments. Probe
20 individual directions and one mixed direction at both
step sizes. Verify each rim and floor and the derivative
of the divider at half the stock length. Check both clear
entrances and any clear exit for zero motion. Include
stock length and both end and tilt slopes at the prior
blind-drill tolerances. Check direct STEP once per order,
retained and mixed-edited STEP at both resolutions.

After committing the driver, use Python `random.Random(731942)`
to draw twelve independent input pairs in mm and degrees.
Run both orders for each. Draw stock radius 4.5–5.5, height
15–17, X rotation ±60°, X translation ±4, first azimuth
±120°, small difference ±5° and large difference 15–155°.
Use zero, small and large differences in consecutive groups
of four. In each group use through/through, blind/through,
through/blind, blind/blind. For the lower then upper tool,
draw radius 1.1–1.4 then 0.8–1, offset ±1, distance from
the nearer cap 3.5–4.5 and spin 4–80°. Use zero inclination
in the first group and draw ±10° elsewhere. For each blind
end draw a signed depth ±1. Use a clear end at 8 otherwise.
Draw entrance distance 7–9. Preserve failures for diagnosis.
This is independent development validation. It does not
constitute the general kernel evaluation.

The first independent run exposed incorrect velocities after
large rotations. Retain that sample. After the incidence fix
and protocol commit, repeat the middle group of four with
seed 737425 and X rotations of magnitude 55–75°, alternating
sign from positive. Use the same draw sequence, both orders,
both resolutions and all gates above.

### Three and four separated transverse drills

Keep [the two-drill gates](#two-separated-transverse-drills)
and resolve [the order-dependent failures](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/parallel-drills.md#what-a-third-and-fourth-cut-revealed).
Retain all 128 orders and every direct and retained
export. Do not reorder the model to satisfy a test.
Start with rows 80–83 and 104–107 from
`scripts/probe_separated_drills.py --long`. Require all
twelve incorrect exports to preserve reciprocal shared
trims before import, one seam per drill, volume within
10⁻⁸ relative and sampled residuals below 10⁻⁶ mm against
both incident supports. Keep the 52 passing histories.

Test all 128 orders at both 24 and 48 requested segments.
At orders 80 and 104, offset the fourth cutter seam from
its fourth regular station by 0 and ±0.00001, 0.0001, 0.0005,
0.001, 0.0014, 0.0016, 0.002 and 0.005 mm of cutter arc.
Preserve exact coincidence as a separate control. Use the
[order driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_drill_order.py). After the
protocol commit draw twelve sets with Python `random.Random(741253)`.
Alternate through and mixed histories starting with through.
In level order multiply each radius by a uniform factor
0.95–1.05, then add independent uniform offsets to lateral
position (±0.06 mm), height (±0.2 mm) and azimuth (±1°).
For the last tool draw a distance 0.00005–0.00135 mm, with
sign alternating every two sets starting positive. Draw the
first three spin angles from 5–75°. Test both 0123 and
2013 at both resolutions. Keep every failure. Count
reciprocal STEP and continuous motion separately.

[Round 74](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drill-order.md) recovered all twelve exports,
including the near-seam controls and the new draw. Keep seed
741253 as regression data. Of 336 directional probes only the
64 end-station checks passed. Reuse all eight states from
[the motion screen](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_four_drill_motion.py) and
require 336/336, including mixed derivatives. Retain the
[seam normal](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_drill_spin_normals.py) as a
separate material check. Require all 32 native rates and
compatible fresh differences within 10⁻⁶ of π/180 per
degree, with all layout changes reported.

Next recover the 64 parallel refusals. Bound the affected
axial intervals before joining more bands. Distinguish
same-half placement, near contact, clipping, overlap,
unequal grids and a truly disjoint cutter. Include tests
where the first two cutters flank a later one. Check that
the next operation cannot discard an earlier trim, floor
or motion frame. Test changes of order and depth at both
24 and 48 segments. Retain every signed layout change
and check motions, mixed adjoints, normals, volume slopes
and independently transformed supports for every hole.
Measure cost by feature count and capture status. Freeze
fresh cases before drawing a new independent sample.

### Multi-band insertion and replay

Preserve all 112 paired captures, comparing mesh and STEP
bytes, native velocities, reverse contractions and a mixed
replay on the same parameters. Keep the v1.74 orders,
phase cases and motion gates. Test the first four cuts of
orders 80–82, 104–106, 32 and 56. Require every cutter's
entrance normal to move at π/180 per degree within 10⁻⁶
at both probe steps. A change in divider fraction must
refuse a stale replay in either direction even at equal
signature. Probe a switch by moving the lower 1 mm drill
from 7−11×10⁻⁶ mm to 7−9×10⁻⁶ mm on the 16 mm stock
with the other cutter at 12 mm.

After committing the candidate and protocol, draw four
new histories with Python `random.Random(752164)`. Use
orders 3021, 1203, 3021 and 1203. All cutters are through
in the first and third. Levels 1 and 3 are blind in the
others. Use parallel axes for the first two sets. For
each of the last two first draw an azimuth increment
from 24–56° and multiply by level. At each level in order
draw radius 0.84–1.28 mm, lateral offset ±0.36 mm,
height perturbation ±0.18 mm from 2+4i, end station
±0.9 mm (replace with 7 mm if through) and spin 8–72°,
all independently uniform. Use both resolutions,
20 individual directions and one mixed direction at both
steps. Target 336/336 motion checks, 672/672 signed edits,
16/16 direct and retained imports and the static gates
above. Retain all misses. This is a development sample.

[Round 75](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drill-frames.md) passes the above
criteria. Keep seed 752164 as regression data.

### Intersecting transverse drills

Use [the crossing screen](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_drill_crossings.py)
on a bar of radius 5 and length 16 mm. Subtract through
cutters of radii 1.25 and 1 mm along X and Y in both
orders at heights 8±d/2. Preserve the eight static passes
at d = 0, 0.24, 2.26 and 4. Recover the six regular
refusals at 0.26, 1 and 2.24. Keep the four tangency
cases at 0.25 and 2.25 visible. Do not accept an
uncertified cut or treat a contact as a regular
derivative. Validate intersections of the two inner
cylinders separately from the external openings. Require
reciprocal B-rep edges, consistent shell orientation,
all STEP references paired, a single valid OCCT solid,
volume within 10⁻⁸ relative of independent integration,
support residual below 10⁻⁶ mm, and closed oriented
meshes with volume and both radius slopes within 1%.
Use direct and retained STEP at 24 and 48 segments.

Measure continuous position and normal derivatives for
radius, height and spin of both tools in each regular
regime. Preserve mixed adjoints, central steps, replay
bounds and independent material checks from the
multi-band study. Compare layout and topology changes
separately. Preserve all separated histories. Record
cost and freeze an additional sample before any new draw.

Before evaluation freeze the following additional sample.
Use Python Random(762164) and the same stock, heights,
directions and through lengths as above. For each overlap
regime (two rings, one ring), draw six cases in order.
Draw a uniformly in [1.15, 1.45], b in [0.8, 1.1], then d in
[0.01, a−b−0.01] or [a−b+0.01, a+b−0.01] respectively.
Draw both tool spins independently in [5°, 85°]. Test both
orders at both resolutions, including direct STEP. Draw only
after the native candidate and drivers are fixed. Apply the
same gates to every case and retain refusals in the denominator.

Use both implicit wall rates at the mutual stations and
verify the fixed height fraction on a single loop including
both turning points. Require a nonempty mutual sample for
overlaps, all four outer seams and maximum material error
below 10⁻⁶. Keep fresh and replay position and normal
agreement below 10⁻⁷, derivatives and adjoint errors below
10⁻⁶ at both 5×10⁻⁶ and 10⁻⁶. Report the two contacts
separately. Sample STEP curves on both supports including the
mutual trim. Report CPU costs separately from these gates.

[Round 76](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drill-crossings.md) meets these regular gates for
14 original and 24 additional perpendicular orders. The four
contact orders refuse. Seed 762164 is now regression data.

### Nonperpendicular intersecting drills

Start from the [angle screen](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drill-crossings.md#angle-boundary).
Use both orders at 60°, 89.999°, 90.001° and 120°, with the
same radii and d = 0.24, 1 and 2.26 mm. Preserve all eight
separated controls and recover the sixteen regular overlapping
orders. Preserve the perpendicular cases, including conservative
contact refusals. Repeat the static gates and both mesh settings
above. The overlap correction is proportional to 1/|sin θ|
only when the whole parallelogram lies inside the bar.
Explicitly reject use of this reference outside that range.

Check the azimuth direction as well as the original six
directions and a mixed edit. Include perturbations on both
sides of 90°. Require stable phase on both kinds of mutual
trim, fresh and frozen position and normal checks, adjoints,
radius slopes and an independent angle slope where defined.
Report the absolute angle slope error at perpendicularity.
Separate rejections, topology changes and incorrect results.
Record timings and retain the separated histories. Freeze
additional angles, dimensions and a seed before the next draw.

For v1.77 use the angle screen plus both orders at exactly
90° for all three distances. Before tuning, reserve Python
Random(772091) for eight overlapping pairs. For two rings
then one loop, draw four cases in order. Draw a in [1.16, 1.4],
b in [0.85, 1.07], d in [0.02, a−b−0.02] for two rings or
[a−b+0.02, a+b−0.02] for one loop. Then draw both spins
in [5°, 85°] and the angle in [60°, 120°]. Draw uniformly,
evaluate both orders at 24 and 48 and retain every failure.
Use the v1.76 directional and static gates, adding the second
azimuth in degrees. For the continuous angle slope compare
against −overlap × cot θ × π/180. Require absolute error
below 0.001 mm³/degree, including at the stationary angle
and on separated controls. Keep scalar volume bias separate
from same-plan and fresh mesh differentiation.

[Round 77](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drill-angles.md) passes 138 STEP imports,
960/960 development and 504/512 independent directional
checks with two rows. It restores all 16 refused orders.
The motion gate stays open. Seed 772091 is now regression data.

### Stock strip connectivity during angular edits

Reproduce with [the diagonal trace](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/trace_drill_diagonals.py).
The final independent pair changes four diagonals on the
negative radius and mixed edits of size 5×10⁻⁶ in both
orders and both tessellation settings. Keep the original
candidate and its eight failures. Do not mask layout changes
or count valid frozen replay as a fresh pass. Test a choice of
connectivity based on material stations or a triangulation
without an ambiguous diagonal. Include a sweep of the actual
decision boundaries. Look for switches moving to other inputs.

Retain every earlier geometry and derivative check. Require
stable layouts on these eight edits, no lost directional checks,
the two-row angle threshold for all 183 development entries
and continued four-row accuracy. Record per-case worst errors,
cost, vertex count and memory. Preserve the separated four-hole
controls and all 112 one-row paired captures. Freeze a new
protocol and seed before tuning. Keep broader angular coverage,
true near-contact tests, clipped trims, second derivatives and
recovery experiments visible separately.

For v1.78 use the v1.77 draw with seed 781307, keeping
the same ranges, order, static and motion checks. Run the
reserved cases after committing the candidate. Test the public
default of two rows, including both resolution settings for
every order. Keep any follow-up on these cases separate.
Test the old switch using negative first-radius steps of 0
through 10 nanometres in increments of 0.5, in
both orders with 48 segments and two rows. Repeat with the
mixed direction. Compare all fresh triangles and replayed
positions at each step. Report gains and regressions even
if the original case passes.

[Round 78](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drill-stations.md) restores all eight
edits and passes all 183 angle slopes at the default setting.
Both the previous and reserved samples pass 512/512 directional
checks. Both are now regression data.

### Global clearance of circular helical sweeps

The [twelve-case baseline](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drill-stations.md#helical-sweeps-can-intersect-themselves)
exports eight self-intersecting solids, all accepted by the
ordinary OCCT validity check. Require a typed failure before
capture and before STEP export on those eight. Retain all
four clear cases. Do not depend on a tessellation or on OCCT
to enforce safety. Check signed winding and height, partial
turns, the circular arc and straight limits, local curvature
and contact. Keep compatibility pitch independent of the path.
Do not replace the disk clearance test by a pitch threshold.

On each accepted case require one valid reimported STEP solid,
no reported self-intersection or analyzer error, and relative
volume error under 10⁻⁶ against πr² times centerline length.
At 48 circle segments require positive oriented mesh volume
and relative errors below 1% on volume and its radius, rise
and turn derivatives for the four regular clear programs.
Keep existing [survey](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/occt_inner/helix/README.md)
and [gradient](../../tests/differentiation/test_gradcheck.py) programs as controls.
For tested smooth directions compare direct differentiation
against fresh and frozen central differences with steps 10⁻⁵
and 5 × 10⁻⁶. Use 10⁻⁶ absolute error per velocity component
and normalized by max(1, absolute reference) for contractions.
Report refusals and mesh layout changes separately.

After committing a candidate, use Python Random(791483)
for twelve new low-pitch cases, drawing independently in
each case. Draw R uniformly in [5, 14] mm, r/R in [0.06, 0.2],
the turn magnitude in [1.1, 2.6], and a spacing factor in
[0.75, 0.99] for even zero-based indices or [1.01, 1.4]
otherwise. Multiply the factor by 2r and the turn magnitude
for total rise. Negate rise when bit 1 is set and turns when
bit 2 is set. Use the same independent plane witnesses and
STEP gates. Keep near-contact pairs and any refused controls
visible. Assess retained-handle replay separately.

[Round 79](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/helix-clearance.md) rejects all 14
self-intersecting sweeps and preserves all ten clear imports.
Seed 791483 is now regression data. At 48 segments only 20/48
central pairs have stable layouts. Seven slopes miss.

### Helical sweep cap stability and volume derivatives

Use the [motion driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_helix_motion.py).
At 48 circle segments retain the same four clear controls,
directions and steps. Require 96/96 layouts, all 48 fresh
and frozen central pairs, closed oriented meshes, unchanged
native seeding and all continuous slopes within the existing
1% threshold. Protect the new contact and replay refusals,
all ten accepted imports and the original SweepHelix survey.
Keep changed triangle counts for each cap. Check the effect
of path and section resolution separately on integration
error, cost and vertex count. Before tuning reserve seed
801483 for six new clear controls using the same generator
as the previous sample, selecting only odd zero-based indices.
Run after committing a candidate. Preserve failures in the
denominator.

[Round 80](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/helix-layout.md) passes 96/96 original
and 144/144 reserved edits. All 40 nonzero volume derivatives
pass at 48 segments. Seed 801483 is now regression data.
CPU forward and reverse costs rose 27% and 25%.

### Operation survey beyond the original dimensions

Include BicubicBlock in the [public node survey](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/validation/occt_inner/operations.py).
Use a 12 × 10 × 10 mm block with interior offsets (2, −1, 0.5, 1.5)
and vary the first control height. Check the reference roof
volume of 1222.5 mm³ and its derivative of 7.5 mm². Preserve
all previous operation examples and cutoffs.

Run the [variation driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/validation/occt_inner/operation_sample.py)
after committing the candidate. In ascending lexical order
of the 28 operation names, use Python Random(807024) to draw
two uniform multipliers per example, first [0.81, 0.93], then
[1.08, 1.20]. Vary only the existing scalar, keep 128 segments
and require the original STEP, mesh, rebuilt, frozen and OCCT
gates. Use frozen steps 10⁻⁵ and 5 × 10⁻⁶ and fresh and OCCT
steps 10⁻⁴ and 5 × 10⁻⁵. Retain all failures. This measures
neighboring scalar values on the same designs. It is separate
from a held-out evaluation on new designs or feature histories.

[Round 80](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/helix-layout.md#operation-survey) passed
all 28 examples and 56 variations. Seed 807024 is now public
regression data.

### Circular edge selection after a through bore

Start with the [ten plate cases](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/helix-layout.md#finishing-a-bore-after-drilling).
A query on the circular rim must never select a more distant
straight edge. Require zero silent wrong results in capture
and direct STEP. Report explicit refusals separately. Keep
both plain controls, existing planar near queries and revolved
rim tests. Probe displaced points, both caps and outer edges,
including the distance tie. Use actual bounded edges, avoiding
infinite support extensions and endpoint-only distance.

For full modeling coverage require eight finished plates and
successful radius and finish edits. Require one valid STEP solid
with a coaxial cone or torus at the intended rim, correct
radii, tangency where applicable and no unexpected split walls.
Check direct and retained STEP volume to 10⁻⁶ relative and
centroid to 10⁻⁵ mm against an independent OCCT construction.
At 48 circle segments require oriented closure and volume
and both nonzero slope errors below 1%. Check direct and
mixed position and normal contractions against fresh and
frozen differences at 10⁻⁵ and 5 × 10⁻⁶, with 10⁻⁶ scaled
error, stable layout and native seeding. Freeze an additional
sample before tuning the construction.

[Round 81](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-rims.md) removes eight wrong-edge
results across 16 finishes. All 16 finishes now explicitly
refuse. Keep the original eight and the eight training cases
from seed 811303 as the development gate. Require both plain
controls, both sharp exterior completions and all cylinder
and cup tests to retain their behavior. Keep the planar
faceting and two exterior refusals visible as open gaps.

### Exact through-bore finishing

Before tuning the construction, reserve all eight cases
from [displaced](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_bore_rims.py) at
`e4046bd5` with Python 3.12 seed 821097. Do not inspect
them until the candidate passes the development gate.
Cross plain and rounded plates, top and bottom rims, chamfer
and fillet. Sample centers over [6,14] × [5,10] mm, radius
over [1.25,2.5] mm, size over [0.2,1.1] mm and independent
radial and axial offsets up to 0.15 mm. Apply the full
modeling gates above at base and on separate ±2% edits of
the two dimensions. Keep near points fixed. Require one
unchanged opposite rim, one cylindrical wall, one intended
transition surface and no faceted substitutes. At nominal
dimensions test the two unit parameter directions and
(0.6,−0.8) with both finite difference steps. Count refusals
as failures. Use new confirmation data after tuning on any
of the reserved cases. Separately require explicit rejection
of an ambiguous bore versus outside edge tie, an oversized
finish reaching the other cap and one reaching the stock
perimeter or another bore.

[Round 82](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-finishing.md) passed all 16
development and eight reserved cases including the four edits
per case. The 240 direct and retained imports met the profile,
volume and centroid gates. All 144 directional pairs passed.
Keep seed 821097 as regression data. A second operation after
a finish can lose the verified sampling policy.

### Independent through bores and operation order

[Current histories](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-finishing.md#two-separated-through-bores)
use two parallel through cuts A and B and one finish F on A.
Keep all twelve programs including the two misses and eight
refusals. Require the same result for ABF, BAF and AFB on
plain and rounded plates with a safe positive web. Expand to
a finish on B, both caps, permutations of both radii, drilling
direction and rigid placement. Detect a contact or overlap of
the expanded radius with the neighboring cylinder. Refuse a
pick tied between holes. Test small positive gaps at the
declared precision boundary. Preserve unsupported cases as
refusals if a safe construction is unavailable.

Require the single-bore geometry, closure, STEP and derivative
gates for all twelve programs. Verify two original cylinder
radii, only the intended transition, both unaffected rims of B
and no unexpected extra trims or walls. Check derivatives of
both radii and the finish dimension, fresh and frozen. Include
the unit direction (2,−1,2)/3 in (A,B,F) dimension order.
Check nominal and separate ±2% edits with the other dimensions
held constant. Test mesh densities 24, 48, 128 and 256 for
closure, with derivative accuracy at 48. Track seeding,
rebuild overhead and any additional samples. Freeze any
additional evaluation sample before tuning.

Reserve twelve checks on a moved plate before implementation.
Use Python 3.12 random.Random with seed 836927. For each
(rounded, treatment) in product((False, True), ("chamfer",
"fillet")) draw in order x₁ ∈ [4,6], y₁ ∈ [5,10], x₂ ∈ [13,15],
y₂ ∈ [5,10], r₁ ∈ [1.1,1.9], r₂ ∈ [1.9,2.4], c ∈ [0.25,0.85]
and angle ∈ [10,40] in degrees, all uniform. Target the
right-hand hole on the lower cap in the chamfer rows and
the left-hand hole on the lower cap in the fillet rows.
Call the target A and the other bore B. Drill down through
the stock from z=11 mm. Apply the rotation about X and
translation (−3,2,5) mm to the completed program. Run ABF,
BAF and AFB for each set with the same gates as above.
Leave this draw untouched until the candidate passes all
development histories. Add an equal-radius tie control.

[Round 83](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-orders.md) passed all twelve original
and twelve reserved histories. The 168 builds, 336 imports,
192 derivative pairs and 96 density checks passed. At the
original plate dimensions 48 positive webs passed from 10⁻⁷
to 10⁻² mm. Sixty smaller, touching or overlapping cases
refused. Keep seed 836927 as regression data.

### Continuous volume and first moments for recovery

The [three-parameter fit](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-orders.md#recovering-dimensions-from-mass-properties)
knows the plate geometry, hole centers, treatment and placement.
Its only measurements are volume and first moments along X
and Z. It fits both drill radii and the finish dimension.
Reproduce the eight mesh solves and report each error, the
two-resolution estimate, the final geometry and a +0.05 mm
finish edit. At each resolution require all four programs to
recover each dimension to 10⁻⁴ relative. Reimport fitted and
edited STEP and require one valid solid, the intended trimmed
surfaces, relative volume error below 10⁻⁶ against the
intended geometry and centroid error below 10⁻⁵ mm.

Evaluate native continuous mass properties on the ordinary
capture. Keep the mesh objective available separately.
Start with certified straight through bores in rectangular or
vertically rounded plates, including the two-hole finish in
all three orders. Reject unsupported boundaries explicitly.
Compare volume and centroid with independent OCCT import to
10⁻⁸ relative and 10⁻⁷ mm on the plate study. Check gradient
contractions for the two radii, finish size, placement and
mixed directions against independent continuous references
and fresh central differences at 10⁻⁵ and 5 × 10⁻⁶, within
10⁻⁶ scaled error. Preserve face orientation and placement.
Measure overhead on reused and new captures and compare
against mesh autograd. Avoid introducing extra work when
mass properties are unused. Separate discretization bias,
solver convergence and conditioning. Before tuning, freeze
a broader recovery set with varying stocks, poses, hole
locations and unseen true dimensions and initial guesses.
Reserve noisy measurements for a separate uncertainty study.

Reserve twelve recovery cases before implementation. With
Python 3.12 random.Random(841073), iterate over the product
of (sharp, rounded), (chamfer, fillet), (ABF, BAF, AFB)
in that order. Draw one uniform sample for each of the
following in sequence, including the unused corner value on
sharp stock. Units are mm except the angle in degrees.

- Width [20,30], depth [14,20], height [6,13], corner [1,2].
- Ax [5,7], Ay [5,9], Bx as width minus [4,6], By [5,9].
- Target A radius [1.4,2.2], B radius [1.1,1.9], finish [0.35,0.85].
- Initial guesses for A [1.35,2.25], B [1.05,1.95], finish [0.3,0.9].
- X rotation [10,55] and translation components each [−10,10].

Use the upper cap of A. Measure volume and local first
moments along X and Z about (Ax,0,height/2), using the
known placement. Fix the selector from the starting guess.
Keep all twelve cases unseen until the four original plates
pass. Use fresh captures on each step. Verify the final
dimensions, the +0.05 mm finish edit and both exports.
Report derivative results separately from the fit. Never
use reference dimensions to choose a step or stopping rule.

[Round 84](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/plate-moments.md) passes all 16 plates
at both resolutions, 64 STEP reimports and 256 derivative
checks. Keep seed 841073 as regression data. The general
mesh objective still has discretization bias.

### Two independently finished openings

A single stored cap, wall and band limits composition.
Measure second-operation refusal, wrong solids, fallback
and derivative coverage before changing representation.
Start with two independent through holes on the original
20 × 15 × 10 mm plates. Use centers (8,7) and (15,7),
radii 2 and 1.5 mm and finish sizes 0.5 and 0.35 mm.
Cross sharp and vertically rounded stock, all four
assignments of chamfer or fillet to A and B, both on top
or A on top and B below, and histories ABFG, ABGF and
AFBG where F treats A and G treats B. Keep all 48
attempts. Independent OCCT construction must pass before
scoring a reference. Verify both profiles and a positive
web. Count any unsupported or faceted replacement as a
modeling miss.

At 48 segments require one valid solid, correct face kinds,
profile errors below 10⁻⁷, volume within 10⁻⁶ relative
and centroid within 10⁻⁵ mm after STEP reimport, including
individual ±2% size edits. Check orientation and closure.
Keep continuous masses within the round 84 thresholds.
Check both radii, both finishes, placement and a mixed
direction against independent mass derivatives and fresh
and frozen mesh differences at 10⁻⁵ and 5 × 10⁻⁶.
Require analytic seeding and scaled errors below 10⁻⁶ on
stable layouts. Report refusals and switches separately.
Test expanded rim conflicts even with separated stems.
Retain single-finish and contact regressions. Reserve a
fresh sample before tuning. Opposing ends of one bore
and exterior blends remain separate tasks.

Reserve 16 additional histories before implementation. Use Python
3.12 Random(851963) in product order of sharp then rounded, A and
B each chamfer then fillet, and B upper then lower. Choose the
history at zero-based index rounded + (same finish types) from the
order above. For each draw uniform Ax [4,7], Ay [4,10], Bx [13,16],
By [4,10], both radii [1.1,1.9], then both sizes [0.25,0.8], X
rotation [10,55] degrees and Y translation [−6,6] mm. Keep these
cases unseen until a candidate passes the initial nominal geometries.

[Round 85](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/paired-finishes.md) passes the 48 initial
and 16 reserved histories with 1,152 STEP imports, 896
derivative pairs and 168 web checks. Keep seed 851963 for
regression tests. Changing either selected end requires
a fresh capture.

### Exterior edges after drilling

Reproduce the [four controls](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/paired-finishes.md#limits-and-next-priority)
with `python scripts/probe_bore_rims.py target/exterior.json --outside`.
Classify faceted replacements separately even if OCCT
reports a valid solid. For the 20 × 15 × 10 plate with a
2 mm through hole at (8,7), treat the upper front edge
near (8,0,10). Start with the sharp stock. Chamfering
should add one plane and rounding should add one
cylindrical patch. Preserve the exact through cylinder,
both trimmed openings, original planar supports and
shared edge identities. Use an independent OCCT reference.
The removed volumes for length L and size c are Lc²/2
and Lc²(1−π/4). Reject contact with the hole and adjacent
stock boundaries before exporting an invalid solid.

Cross all four straight perimeter edges, upper and lower
caps, chamfer or fillet and 0.25 or 1 mm sizes. Verify
the 32 nominal solids and ±2% edits of drill radius and
blend size. At 48 segments require oriented closed meshes,
analytic seeding, signed volume and nonzero size and drill
slopes within 1% relative. Check face kinds, both trims,
one valid solid, volume within 10⁻⁶ relative and centroid
within 10⁻⁵ mm for direct and captured STEP. Require
independent mass derivatives and fresh and frozen checks
of positions, split normals and mixed motion within 10⁻⁶
scaled error at 10⁻⁵ and 5 × 10⁻⁶. Include placement.
Reserve new cases before tuning and keep paired rim,
thin web and recovery gates. Track tangent propagation
around vertically rounded stock separately. Until supported,
return an explicit diagnostic for that limitation.

Before implementation reserve 16 histories with Python 3.12
Random(862193). Iterate over the product of front, right, back,
left, then upper and lower, then chamfer and fillet, in that
order. Draw independently and uniformly in sequence for bore X
[6,14], Y [5,10], radius [1.2,2.1], finish [0.25,1.15], X
rotation [10,50] degrees and Y shift [−8,8] mm. Keep stock
20 × 15 × 10. Select each edge at its midpoint before placement.
Use both radius and finish edits of ±2%. Keep these histories
unseen until the initial 32 pass nominal geometry. Require the
same checks as above. Reject a finish extending to or beyond
the hole on either cap and leave a positive web. Check switch
detection with equal counts on different edges.

[Round 86](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drilled-edges.md) passes all 32 sharp cases
and all 16 reserved cases with 480 STEP imports, 480 directional
pairs and 112 web checks. Seed 862193 is regression data.
Two rounded-stock controls return an explicit refusal.

### Tangent chains around drilled caps

Start from the two rounded controls in
`scripts/probe_bore_rims.py --outside`. Use 20 × 15 × 10 stock
with four vertical edges rounded by 1.5 mm, then drill a 2 mm
through hole at (8,7). Finishing a straight portion of the upper
or lower outer boundary should follow its closed tangent chain.
Cross both caps with all four straight midpoint picks, chamfer
or fillet and sizes 0.25 and 1 mm. Require all 32 queries and
matching geometry across picks of the same chain. Compare to
OCCT propagation and independently integrate the changing
rounded-rectangle area through the setback depth. The strip
needs four straight runs and four corner patches. Verify the
shrinking corner radii, tangent transitions, both unchanged
hole openings and positive web. Reject collapsed radii and
setbacks reaching the hole or opposite cap.

Keep round 86 STEP, mesh and directional thresholds. Include
individual ±2% edits of drill radius, corner radius and finish,
two-step central checks, global placement and mixed motion.
Preserve first-order native derivatives and continuous moments.
Characterize conditioning near the corner-radius limit separately.
Freeze new poses and dimensions before tuning. Retain the
single-edge and paired rim regressions. Arbitrary non-tangent
edge networks and operations on both caps are separate goals.

Reserve 16 new histories before implementation. Use Python
3.12 Random(872431), in product order of front, right, back,
left, then top, bottom, then chamfer, fillet. Keep the stock
20 × 15 × 10 and the midpoint pick in local coordinates.
Draw bore X [6,14], bore Y [5,10], bore radius [1.25,2],
vertical corner radius [1.3,2.2], finish [0.3,1.1], X angle
[10,55] degrees and Y shift [−8,8] mm, each uniformly in order.
Keep these programs unseen until the 32 nominal builds pass.
Probe the corner limit separately at remaining radii 0.1,
0.01, 0.001, 10⁻⁵, 10⁻⁷, 0 and −0.01 mm. Report any
additional exclusions and keep those cases in the denominator.

[Round 87](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drilled-chain.md) passes all 48 histories,
336 builds, 672 STEP imports, 576 derivative pairs, 112 clearance
checks and 28 corner-limit decisions. The retained angular
stations also pass eight extra yaw programs on sharp and rounded
plates. Seed 872431 is now regression data. Mixed finishing,
arbitrary edge networks and gradients at collapse remain open.

### Combining an outside finish and a bore rim

The [16-case screen](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/stock-rotation.md#combining-plate-finishes)
finds twelve construction refusals and four missing continuous
mass evaluations. Treat independence of disjoint operations as a
modeling requirement. Keep feature history and selectors intact.
Do not approximate an unknown curved edge by its chord to certify
the nearest edge. Preserve the drill, the unaffected cap, both
treatments and their separate editable sizes. A rounded stock
needs tangent propagation around the outside. Sharp stock gets
one straight edge. Require the same geometry and derivatives
after reversing operation order.

Reproduce `scripts/probe_plate_finishes.py` on 20 × 15 × 10 mm
stock, optional 1.5 mm vertical rounds, a 2 mm bore at (8,7),
an outer setback of 0.5 and a rim setback of 0.375 mm. Use
both fillet and chamfer independently. Repeat on the bottom cap.
Cross both orders for 32 histories. Use the [exterior gates](#exterior-edges-after-drilling)
including ±2% edits of bore radius and each finish size, analytical
seeding, orientation, provenance, direct and retained STEP, mesh
slopes and fresh and frozen directional checks. Compare continuous
mass and its rates with the sum of the two independent losses,
the first moments with OCCT and the two orderings with each other.
Include yaw and mixed derivatives. At the closest straight wall
check remaining web of 0.1, 0.001, 10⁻⁵, 0 and −0.01 mm. Reject
interference and ties explicitly. Keep the original single-finish,
paired rim, exterior chain and selector regressions.

Reserve 16 additional histories. In `scripts/probe_plate_finishes.py`
case order use Python 3.12 Random(913007). Draw bore x in [6,14],
y in [5,10], radius in [1.25,2], vertical radius in [1.3,2.2]
(draw even on sharp stock), outer size in [0.2,0.9], rim size
in [0.2,0.95], yaw in [10,55] degrees and X shift in [−8,8] mm,
uniformly in that order. Alternate top and bottom by index starting
at the top. Use the front midpoint and positive-X rim point in the
local frame. Keep the picks fixed across edits. Only evaluate after
the development screen passes. Report costs and failures by order.


The [round 91 study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/plate-finishes.md) covers disjoint finishes
and both ordering choices. Seed 913007 is now regression data. Retain the
straight and curved web checks, independent cutter spin, recapture
across angular splits and explicit handling of interference and ties.

### Selecting a rim in a three-hole pattern

Reproduce the [twelve refusals](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/plate-finishes.md#three-hole-pattern)
with `scripts/probe_pattern_rims.py`. On 20 × 15 × 10 stock, optionally
with 1.5 mm vertical rounds, drill three through holes in sequence.
Use centers (5,5), (15,5) and (10,10) and radii 1.5, 1.25 and 1 mm.
Pick each upper opening in turn at its positive-X point. Apply one
0.35 mm chamfer or fillet. Repeat on the bottom and reverse drilling
order with the same physical picks. Require all 48 histories. Keep the
other bores, all outer faces, the shoulder and the enlarged lip exact.
Use actual curved distances for competitors. Reject ambiguous picks,
wall contact and contact with another opening on both export and capture.
Sweep nearest web at 0.1, 0.001, 10⁻⁵, 0 and −0.01 mm against another bore
and the stock. Count failures even if OCCT accepts a faceted result.

At 48 segments apply the [mixed plate gates](#combining-an-outside-finish-and-a-bore-rim)
including ±2% edits to each hole radius and the finish, independent
continuous volume and first moments, yaw, shift, split normals, velocity
and mixed probes. Keep world placement separate from material spin.
Check geometric and derivative agreement after reversing cut order.
Trace any limit on the number of loops through sewing, tessellation,
replay, analytic seeding and moment integration. Prefer a representation
that handles an arbitrary number of disjoint rings. Verify generality
separately before making wider claims. Keep the two-hole, mixed finish
and unmodified three-hole regression groups.

Reserve 12 additional programs in `probe_pattern_rims.cases()` order
using Python 3.12 Random(923021). Draw X and Y offsets for each center in
the order above, each uniform in [−0.7,0.7] mm. Then draw three radii in
[1,1.7], a finish in [0.2,0.65], yaw in [10,55] degrees and X shift
in [−6,6] mm, all uniformly and independently in that order. Use the
bottom cap on odd zero-based indices and reverse the drilling order
on indices 2, 3, 6, 7, 10 and 11. Keep picks fixed in the local frame
through edits. Open only after the development cases pass. Report
workload, latency, memory and every failure.


The [round 92 results](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/pattern-rims.md) cover all 48 initial and
12 reserved histories. Use seed 923021 only for regression. Keep the
528 clearance and selection decisions and the untouched cutter checks.
The [mounting plate screen](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/pattern-rims.md#regular-hole-patterns)
found two limits. First address a failure that already affects a single
drill on rounded stock. Then extend the current two-treatment history.

### A clear bore near a rounded corner

Reproduce with `scripts/probe_pattern_certification.py` and its
`--threshold` switch. Use 12 × 12 × 10 mm stock with rounded vertical
edges, corner radius R = 1.5. Drill a through cylinder of radius
r = 1.25 centered at (d,d) from Z = −1 to 11. At d = 3, even before
the edge treatment, the [STEP import](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/pattern-rims/cert.json.gz)
has seven cylindrical faces instead of five. A valid solid of the
right volume can still lose its certified feature history. Recover
one unbroken cylindrical wall per tool, intact corner quarters and
both caps. Verify native continuous moments before and after applying
a rim chamfer or fillet. Preserve genuine intersections and contact
diagnostics. Treat the distance to a bounded patch separately from
distance to its untrimmed surface.

Pass all 36 controls and 11 threshold positions with the existing
script. For the full geometry and derivative screen use d = 3,
d = 3.5 and d = R + (R+r+δ)/√2 with δ in {−0.01, −0.001, 0, 0.001}.
Cross upper and lower cap and chamfer or fillet of size 0.35. Run
the [pattern gates](#selecting-a-rim-in-a-three-hole-pattern) with
±2% edits to r, R, d and size, and yaw, shift and mixed direction.
Keep fixed initial near points on the positive-X side of the opening.
For four holes at the reflected centers (d,d), (12−d,d), (d,12−d)
and (12−d,12−d), check all four corner picks and reversed cut order
at d = 3. Preserve unmodified patterns, exterior blends, narrow web
and true side contact cases. Recheck the 48 mounting plates and
classify third and later finishes separately.

Reserve 16 single-hole programs. Using Python 3.12 Random(932119),
draw R in [1.3,1.7], r in [1,1.4], δ in [−0.45,0.1], angle α in
[32,58] degrees, treatment size in [0.2,0.45], yaw in [10,55]
degrees and X shift in [−6,6] mm uniformly in this order. Place
the center at (R,R)+(R+r+δ)(cos α,sin α), reflecting X about 6
on indices with bit 2 set (mask 4) and Y on indices with bit 3
set (mask 8). Use zero-based indices. Use the bottom on odd
indices and fillet on indices with mask 2 set, otherwise top and
chamfer respectively. For edits vary the distance along the initial
ray instead of d. Vary R independently at fixed bore center. Keep
the programs unseen until development passes.


The [round 93 study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/corner-trims.md) passes all 47 initial
controls and the full geometry and motion screen, including seed
932119. The [contact probe](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/corner-trims/contact2.json.gz)
finds three clear holes refused near the physical arc. The separate
[chord probe](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/corner-trims/chord.json.gz) exposes a more
serious error in three other placements.

### A drill inside the arc and across its chord

Use the stock and 1 mm tool in `scripts/probe_corner_contact.py`.
Test all 27 positions from `--chords`. Each tool is entirely inside
the stock with at least 0.32 mm clearance to the arc. At −0.001 mm
signed distance to the chord the old STEP passes OCCT validity but
loses about 8.56 mm³. Check the independent volume and centroid,
both cap loops and cylindrical radii, material side and continuity.
Preserve all 12 passing cases, recover the remaining 15 and recover
the three positive diagonal gaps in the 18-case contact probe.
Require valid cuts or explicit refusal on crossings. Preserve all
three supported straight side crossings. Reject singular tangencies.
Test the previous apparent-support study as a regression.

Use R = 3, r = 1 on the 12 × 12 × 10 plate. For angles 30°, 45°
and 60° cross the three arc gaps {0.1, 0.001, 0.00001} and all
four reflections about X = 6 and Y = 6. Before reflection use
(x,y) = (R,R) − (R−r−gap)(cos α,sin α). The primary programs
leave both rims unfinished. Test both STEP paths against OCCT
and the analytic volume and first moments. Require one valid
solid, six planes, five cylinders, centroid and boundary errors
below 10⁻⁷ mm and relative volume error below 10⁻⁸. Require closed,
oriented meshes at 24 and 48 segments and under 1% volume and
nonzero volume slope error at 48. Check the analytic moment
derivatives and repeat the [motion checks](#a-clear-bore-near-a-rounded-corner)
at 48 with r, R, independent X and Y translations of the bore,
yaw, stock X translation and a mixed direction. Perturb R holding
the center fixed. Use central steps h = min(10⁻⁵, gap/10) and h/2,
with mixed direction (0.3, −0.4, 0.6, −0.35, 0.7, 0.45).
Report correspondence changes separately. Do not count failed
rebuilds as passing derivatives.

Reserve 16 single holes. With Python 3.12 Random(943103) draw
R in [2.7,3.3], r in [0.8,1.2], angle in [25,65] degrees,
log10(gap in mm) in [−4,−1], yaw in [10,55] degrees and X shift
in [−6,6] mm uniformly in that order. Reflect X for odd indices
and Y when index mask 2 is set. Keep the cases unopened until
the development gates pass.


The [round 94 results](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/arc-clearance.md) cover 36 planned
cases, 18 extra angles and all 16 reserved programs. Seed 943103
is regression data. All 27 chord placements pass. The new requirement
for recapture prevents 15 invalid replays. Separately, after expanding
the lip, all 18 clear treatments build but 44 of 252 derivative pairs
require recapture at 0.00001 mm clearance. Keep those misses visible.
No stable near-contact step size is established.

### Multiple independent finished openings

The [48 mounting plates](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/arc-clearance/final/reg/mount.json.gz)
exercise four, six and eight through holes on a 6 mm pitch with
sharp or vertically rounded stock. At v1.94 all 24 requests for three
treatments or more failed. This is a common mechanical feature pattern.
Prioritize extending the two-entry treatment history over tuning
discretization thresholds for the six ultra-thin webs that already
report their correspondence changes. Recheck the latter separately.

1. Pass all 48 requests with `scripts/probe_mounting_plates.py`.
   Start with three cuts and treat all three openings in the
   [three-hole protocol](#selecting-a-rim-in-a-three-hole-pattern).
   Keep that stock, centers and radii. Drill in the listed order.
   Set nominal sizes to 0.3, 0.35 and 0.4 mm by opening index.
   Use the high cap on all three or the low cap on the middle
   opening only. Test all chamfers, all fillets and a fillet on the
   middle hole with chamfers on the other two. Cross each combination
   with sharp or 1.5 mm vertical rounds and both forward and reverse
   treatment order. Each of these 24 histories has six editable
   dimensions, yaw and X shift. Pick the positive X rim at its
   initial position. Independent ±2% edits of the six dimensions
   and the nominal case give 312 builds and 624 STEP checks.
2. Compare the actual selected openings, wall heights, full circles,
   transition profiles, oriented meshes, direct and retained STEP,
   analytic volume rates and first moment derivatives as in the
   three-hole protocol. Require equal results for opposite histories.
   Check all eight coordinates and the mixed direction (0.3, −0.4,
   0.6, −0.35, 0.7, 0.45, −0.5, 0.25) at 10⁻⁵ and 5 × 10⁻⁶.
   Test replay after changing an earlier selected opening. Reject
   ties and contact with any earlier treatment, including the first.
   Recheck the previous patterns, paired caps and rounded corners.
   The scope is one finish per through hole. Repeated treatments
   on one wall and intersecting lips are outside this gate.
3. Reserve 12 additional histories with Python 3.12 Random(953241).
   In the loop over zero-based index i draw three radii in [1,1.6],
   three sizes in [0.2,0.5], yaw in [10,55] degrees and X shift
   in [−6,6] mm in that order, independently and uniformly. Use
   rounded stock for odd i, alternate caps for indices with bit
   mask 2 and cycle the three treatment styles in the listed order
   by i modulo 3. Reverse the treatment sequence for i ≥ 6. Keep
   the centers fixed. Open the reserve only after development passes.


### Stepped cylindrical cavities

The [counterbore pilot](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/mounting-rims.md#counterbores) builds
the expected solid but lacks continuous moments. Extend
`plate_moments` from a constant-radius through wall to verified
parallel cylindrical segments between planar supports. Retain the
existing finish history, trimming and exact-mode safety checks. A
partial arc or unverified floor cannot count as a full disk.

1. Repeat the 16 histories in `scripts/probe_counterbores.py`.
   Use a 20 × 15 × 10 mm block with sharp corners or 1.5 mm vertical
   rounds. For each of one or two centers in the given order,
   subtract a through drill and a larger blind drill, or swap
   these two subtractions. Select the same end for all heads.
   Use centers (5, 6) and (15, 9) mm. Share stem radius r, head
   radius R and head depth d across openings. Add X translation
   of both centers u, rotation about X in degrees a and world Y
   shift b. Nominal (r, R, d, u, a, b) is (1.5, 2.75, 3, 0, 17, 2).
   The local stock extends from the origin in positive coordinates.
   Also test eight blind-only histories by omitting the stems
   and r. Cover both end planes, stock types and counts.
2. For nominal and independent ±2% edits of the two or three
   dimensions, require one valid closed shell, a conforming
   oriented mesh, the expected number and height of intact walls,
   full circular trims and complete planar floors or annuli.
   Check direct and retained STEP in OCCT with relative volume
   error below 10⁻⁶ and centroid error below 10⁻⁵ mm. Compare
   continuous volume and first moments against both OCCT and an
   independent sum of signed cylinders. Each void removes
   π(R²d + r²(10 − d)) mm³, with r zero in blind controls.
   Require relative volume error below 10⁻⁸ and centroid error
   below 10⁻⁷ mm. Verify invariance at 24 and 48 segments.
3. At nominal parameters, compare each of the four moment
   Jacobian rows to closed form to 10⁻⁷ scaled by max(1, |reference|).
   Require analytical seeding and test each direction and
   (0.3, −0.4, 0.6, −0.35, 0.7, 0.45), omitting the first entry
   for blind controls. Use the previous 48-segment position,
   normal, adjoint, fresh and replay gates and the same two
   steps. Distinguish limitations of fresh mesh correspondence
   from those of the solid integral. Recheck existing plate
   history tests. Include negative controls for partial walls,
   merged bores and clipped floors. Refuse unverified moments.
4. Reserve 16 new counterbore histories in pilot order. Using
   Python 3.12 Random(963481), draw r in [1, 1.6], R in [2.2, 3.2],
   d in [1, 7], u in [−0.5, 0.5], a in [−60, 60] and b in [−6, 6]
   independently and uniformly, once per case in that order.
   Keep these draws unopened until development passes. Measure
   the cost of moments and their Jacobian separately from capture.


#### Shoulder ordering confirmation

The initial run with seed 963481 at `d27165d2d` changed 57
of 448 signed layouts in four programs. Use this set for
regression from now on. Recheck all 24 original and 16
seeded programs, then use seed 963527 with the same pilot
order, ranges, edits and tolerances as above. Require all 16
new programs, 112 builds, 224 STEP imports and 224 derivative
pairs. Keep this second draw unopened until the two earlier
sets pass. Check whether any index changes alter the actual
triangles before changing the mesh algorithm.

#### Application check for stepped cavities

Use a supplementary noiseless recovery test. Keep one cut at
(5 + u, 6) on the same 20 × 15 × 10 mm plate. Cross both stock
types, both entry sides and blind versus counterbored. Take the
stem radius as known (1.5 mm for the counterbore). Apply a known
17° X rotation and 2 mm Y shift. Generate independent OCCT volume
and centroid targets for (R, d, u) = (2.75, 3, 0.25) mm. Recover
those three variables with the existing ten-iteration plate solver
at 48 segments from each of (2.45, 3.5, −0.1) and (3.1, 2.6, 0.5)
mm. Use only the volume and first moments about the plate's X and
Z midplanes in the solve. Require all 16 runs to reach absolute
dimension error below 10⁻⁶ mm. Check a direct STEP of the result
and the same part with 0.1 mm more depth against independent
construction under the same shape and export gates above. Report
the conditioning and limits of this small inverse problem separately
from the seeded cavity checks.

### Native motion of line and arc extrusions

The [obround screen](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/stepped-cavities.md#lines-and-arcs)
combines a frequent mechanical feature with two distinct derivative
failures. A correct volume gradient can coexist with a wrong local
velocity. Work on the general line and circular arc extrusion path
and preserve tangential motion at line-to-arc junctions. Keep the
existing numerical fallback for unverified wall correspondence.
Do not change the mesh just to hide a derivative discrepancy.

1. Repeat all 16 cases from `scripts/probe_obround_slots.py`.
   Use a horizontal racetrack with end centers (±L/2, 0),
   radius r, two straight runs, and either one semicircle or
   two quarter arcs on each end. Extrude 12 mm, rotate about Z
   by θ degrees and translate by (10+u, 7.5, −1) mm. Test the tool
   alone and its subtraction from a 20 × 15 × 10 mm block starting
   at the origin. Use nominal L = 6 mm, r in {1, 2} mm, θ in
   {0, 27} degrees and u = 0. Make all four variables editable
   in the order (r, L, θ, u). Keep the old two-variable screen.
   Require both that screen and the 41-angle radius sweep from
   `scripts/localize_slot_velocity.py --sweep` to have zero
   velocity failures under the same 10⁻⁶ absolute limit.
2. At nominal and independent ±2% edits of r and L require direct
   and retained STEP to give one valid solid with the correct
   plane and cylinder trims. Each end must have a total angle π.
   Require relative volume error below 10⁻⁶ and centroid error
   below 10⁻⁵ mm against OCCT and closed form. Require a closed,
   oriented mesh at 48 segments and relative volume and nonzero
   shape-rate errors below 1%. The section area is πr² + 2rL.
   Require zero analytical volume slopes for pose and absolute
   mesh slopes below 10⁻⁷ for both pose dimensions.
3. For each nominal program require no numerical seeding steps,
   unchanged topology, stable fresh indexing and fresh and
   frozen motion agreement. Probe four coordinates and the
   mixed direction (0.3, −0.4, 0.6, −0.35) at steps 10⁻⁵ and
   5 × 10⁻⁶. Use the position, split normal, velocity and
   adjoint gates in `scripts/probe_bore_finish.py`. Require the
   seven errors below 10⁻⁶, replay deviations below 10⁻⁷ and
   validity at both signs. Compare forward velocities at straight
   and curved junctions to the analytical motion. Keep material
   correspondence distinct from normal motion. Recheck polygon
   extrusions and rounded profile tests. Report timing of capture,
   replay and backward before and after.
4. Reserve 16 new programs. With Python 3.12 Random(973417) in
   the same order as the screen, keep the two construction flags
   and draw r in [0.9, 2.1], L in [4, 7], θ in [−55, 55] and
   u in [−1, 1] independently and uniformly per program in that
   order. Open after development passes. See the [Round 128 outcome](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cap-indexing.md#reserved-slot-programs).

#### Slot regressions after the incidence repair

Keep the [four-parameter measurements](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-incidence.md#four-parameter-baseline)
and the fixed two-variable screen. Recheck all 42 fine radius
probes and the 40 closer cases in `scripts/validate_slot_incidence.py`.
Require no new refusals or wrong velocities. Keep the four existing
topology changes visible. Check the angular motion of intermediate
stations on split arcs as well as the eight line junctions.
Compare mesh volume differences against both the analytical zero
and autograd. The original criteria and unopened seed still apply.

Keep the [80 edited measurements](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/arc-seeding.md#edited-solids)
and both construction variants. Check the motion of the common
generator of two consecutive arcs on one cylinder before checking
the interpolated samples. Verify the exact pose invariants and
keep all 16 programs free of local and full numerical probes.

#### Shared generators and half-disk cuts

Keep the [split arc motion results](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/arc-phase.md) as
regression data. All 85 pairs retaining indices must still pass.
Keep the 75 remaining failures visible, including the 12 with
measured derivative errors. Require all nine shared endpoint
tests and all 24 tilted cases to retain their accuracy.

Preserve the [half-disk repair](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/half-disk.md) for the
[cut volume error](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/arc-phase.md#half-disk-cuts). Use
`scripts/probe_arc_phase.py` on all nine programs. Require one
valid solid in all 18 STEP imports, relative volume error below
10⁻⁶, centroid error below 10⁻⁵ mm and a total cylindrical sweep
of π with circular boundaries at each end. Require all four
diameter endpoints on the two cylinders within 10⁻⁸ mm on the
native through cuts and verify that the mesh is closed and
oriented. Retain the near-transition probes and existing narrow
gap tests. Extend to both signs of rotation, reversed winding,
other radii, translations and near contacts before claiming
general support. Preserve the original thresholds and reserve.

#### Winding and close approaches

Retain all [41 half-disk cases](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/half-disk.md#geometry),
including both windings, the exact 82 STEP comparisons and all
246 motion pairs. Keep the thresholds in `scripts/probe_bore_finish.py`.
Preserve all 188 passing [motion pairs](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/wall-clearance.md),
the 60 analytical stock edge rates, all four rotation and
translation tests and all previously passing slot controls.
Keep the current 33 of 41 angular volume errors visible.
A layout change is still a failed pair.

Recheck both windings at stock clearances 0.0005, 0.00015,
0.0001, 0.00008, 0.00005, 0.00002 and 0.00001 mm with the
[clearance diagnostic](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/half-disk.md#small-clearances).
Require no spurious contact constraint, no missed true contact,
and endpoint error below 10⁻⁸ mm and velocity error below 10⁻⁶
on valid positive gaps. Test the zero and negative boundary
separately. On the seven positive gaps require all 14
gradient requests and all 28 STEP checks to pass. Repeat the
original probes without enlarging or shrinking their steps.
Check nearby gaps, translated tools and different scales.
Preserve the 48 observed topology refusals in the
historical record and keep the 103/104-segment transition in
future evaluation. Never compare unrelated vertex arrays after
a layout change. Keep the reserve closed.

#### Wall crossings

Use both windings of the [contact study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/wall-clearance.md#contact-and-crossing).
Retain the two tangencies, the 12 crossings and all 14 positive
clearances. At tangency require an explicit diagnostic for
the singular case. Do not report the derivative of an invalid
mesh as a valid solid derivative. For each negative gap require
a closed oriented mesh, a radius slope within 1% of the
circular segment reference and two valid single-solid STEP
reimports with relative volume error below 10⁻⁶ and centroid
error below 10⁻⁵ mm. Check crossing station speeds against
the circle and wall equations, compare fresh and frozen
results and preserve previously passing gradients. Track
grouped results for the six smallest crossings, the five
working controls and the reversed −0.1 mm case. Check
neighboring depths, orientations and translations.
Preserve the 48 positive size and pose controls, 192 station
pairs and historical slot checks. Keep the reserve closed.

#### Trimmed arc volume

Preserve the [wall crossing results](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/wall-crossings.md)
and [seven recoveries](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/stock-trim.md) in both windings.
[Round 131](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/intersection-volumes.md) resolves the five
volume failures. Keep all 30 original Boolean programs, including
the two disconnected ends of the enclosed reverse subtraction.
Require valid imports on direct and retained export with the
expected solid and surface counts, relative volume error below
10⁻⁶ and centroid error below 10⁻⁵ mm. Retain 86 semicircular
intersections, 86 edited exports and 118 offset chords. Keep the
654 earlier cuts, 188 moment Jacobians and short STEP trims.
Preserve the 1% radius and nonzero translation targets, 10⁻⁸
absolute limit at zero translation rate and 10⁻⁸ position,
split normal and scaled velocity and pullback limits on the
258 station checks. Require fresh and frozen mesh derivatives
to agree with autograd within 10⁻⁴ scaled by max(1, |rate|) on
the 1,032 bounded perturbations. Track the ten larger-step
refusals separately.

##### Intersections across the closing edge

[Round 132](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/chord-intersections.md) resolves the
[60 wall and chord crossings](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/intersection-volumes.md#when-the-wall-meets-the-chord).
Keep 156 placements, 156 edited solids and 108 clearance cases
passing the import, closure and derivative gates above. Also
keep the 10⁻⁸ mm line and circle length, endpoint and shared
vertex checks. Preserve all 1,872 bounded perturbations and
156 topology change refusals. Keep separate the [external OCCT
rebuilds](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/chord-intersections.md#independent-open-cascade-reconstruction).
At original scale OCCT 7.9.3 omitted the clipping face in 40 of
108 clearance cases. At 1,000 times that scale all 108 passed.
These are measured development cases and only cover transverse
clips on rectangular stock.

##### Arc endpoint contact

[Round 133](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/arc-contact.md) resolves the original
28 placements. Preserve all 168 exact contacts, including both
windings, mirrors and operand orders, three scales and offset
chords. Require closed oriented meshes at 48 and 128 requested
segments. Keep the direct and retained STEP results, external
rebuilds, volume and centroid gates above, incident edges and
10⁻⁸ mm endpoint and interval checks. At contact retain the
explicit gradient diagnostic and same-state replay. Verify
one-sided motion before admitting any additional derivatives.
Track the endpoint speed jump separately from the continuous
volume rate. Keep all 336 edited solids, their slope limits
and the position and normal replay refusals.

##### Small edits around contact

[Round 134](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/clip-clearance.md) closes all 280 original
edits and passes both slopes. Keep the 1,120 expanded meshes,
distinct cap stations, 10⁻⁸ scaled velocity and pullback gates,
560 bounded derivative checks within 10⁻⁴ and explicit diagnostic
on a change in sampling. Preserve the original 56 refusals and
eight finite-step misses as evidence of sensitivity to probe size.
Maintain the 156 larger edits, 336 contact probes, 24 other
profile studies, 654 previous cuts and 188 moment Jacobians.

The verified reader transfers 1,024 direct and retained pairs.
The other 96 have a clip edge below 10⁻⁷ mm. Preserve explicit
refusal until correct exchange at original size is demonstrated.
Require identical edge and support counts, incidence, 10⁻⁸ mm
endpoint and interval accuracy, 10⁻⁶ relative volume and 10⁻⁵ mm
centroid limits. Keep the 120 threshold probes, 96 enlarged builds
and 560 resolution probes. Of the latter, 464 have an unresolved
wall classification. Separate valid native derivatives from
successful STEP transfer.

##### Continuous intersection moments

[Round 135](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/clip-moments.md) resolves all [1,288 previous
refusals](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/clip-clearance.md#continuous-moments). Preserve
the 96 posed 4 × 8 Jacobians and 144 noiseless fits starting at
contact. Keep the 10⁻⁸ mm parameter error target and both STEP
paths with one valid reimport, relative volume within 10⁻⁸ and
centroid error within 10⁻⁸ mm. Keep finite secant discrepancies
separate from derivatives at the limit.
For the 1,120 smooth edits require analytical volume and first
moments and a full 4 × 2 Jacobian with respect to radius and
horizontal center. Use 10⁻⁸ absolute error scaled by the larger
of one and reference magnitude. Compare independent formulas,
fresh and retained captures and at least two resolutions.
Check both operand orders, both windings and mirrors. Include
the 96 valid native solids with short STEP edges. Require finite,
stable derivatives without local reconstruction probes. Extend
to offset chords, rigid placements and additional dimensions.

Check continuity and both one-sided rates independently at the
168 exact contacts before accepting any integral derivative.
Keep the vertex diagnostic where the two motions disagree.
Do not accept an unsupported region as zero area or a mesh
volume as the continuous integral. Preserve existing supported
through cuts, cavities and negative controls. Maintain explicit
refusal outside verified geometry and provenance.

##### Continuous slot moments

[Round 136](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-moments.md) resolves the
[112 measured refusals](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/clip-moments/after/slots135.json.gz)
and passes 96 tapered profiles plus 96 confirmation programs.
Keep all 304 models, the 56 wall cases, the 20 permanent tests
and the previous arc studies.
The 56 independent extrusions and 56 cuts have two straight lines
and two semicircular ends. Check whole and split arcs, pose and
translation. Require continuous volume and three first moments
plus all four rates for radius, span, rotation and horizontal
shift. Apply the 10⁻⁸ component limit scaled by the larger of
one and absolute reference. Check fresh and retained values at
48 and 128 segments, native Jacobians, weighted reverse gradients
and independent reference solids. Require no local probes or
fallbacks. Reject incompatible geometry and ambiguous motions.

Test neighboring profiles including nonparallel sides or unequal
radii so the implementation can serve more than slots. Preserve
the arc studies above, including refusal for ambiguous vertices.
Keep STEP validity, shape derivatives and mesh motion separate.
Seed 136491 is now regression data. The eight larger wall
penetrations still fail during construction.

##### Continuous centroidal inertia

The [208 symmetric slots](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-moments.md#observability-and-inertia)
have a rank-two Jacobian for volume and first moments, rising to
four with inertia. Implement a separate continuous measurement for
supported extrusions and through cuts. Preserve the public four
outputs of `plate_moments` and the simulation mesh API. Start with
the [unit-density analytical tensors](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/slot-moments/after/inertia136.json.gz).
Use centroidal world components xx, yy, zz, xy, xz, yz, with
negative mixed second moments off the diagonal. Require values,
6 × 4 Jacobians and reverse contractions within 10⁻⁸ scaled by
the larger of one and reference magnitude on all 208. Test 48
and 128 segments, fresh and retained captures and explicit
refusal when analytic surface motion is unavailable. Preserve
the original mesh measurements and three OCCT tolerances.

Check rigid translation invariance, rotation covariance, unequal
radii, tilted stock and positive principal moments. Compare
against independent formulas, fresh differences and OCCT at
10⁻¹⁴ integration tolerance. Track sensitivity to cancellation
far from the origin. Use fresh 24-placement seed 137218 only
after locking the method, following the same confirmation
distributions and four variants. Test a local parameter fit
with and without inertia and report rank loss and the half-turn
ambiguity independently of solver success.

The [development study](../benchmarks/plate-inertia.md) and
[shared reverse pass](../benchmarks/inertia-reverse.md) passed the 208
programs. Both paths passed the [reserved confirmation](../benchmarks/inertia-confirmation.md)
on all 96 additional programs. Seed 137218 is now regression data.
Retain the 35 small-step discrepancies and the previous large-offset
refusals. This evidence covers the specified slot family.

##### Slots through one side wall

Start from the [construction diagnosis](../benchmarks/slot-wall.md) and
[176 programs](https://github.com/lassiiter/solidgrad-benchmarks/blob/30b48b6c582f2e7506724498478fdff6f27a1d66/results/architecture/a6-wall-955e49f1/input.jsonl.gz).
Keep all 88 enclosed successes and all 40 near-contact refusals as
controls. Resolve the 16 original and 32 rotated transverse exits
at 0.0001 and 0.1 mm penetration. Report both orders, whole and
split arcs and each depth separately. The two intersections may
belong to one arc or to different pieces of the same circle.

1. Require a paired, oriented boundary on one solid. Verify both
   cap contours against the stock and tool walls. Each exit must
   have exactly two incident faces. Reimport native STEP and check
   validity, solid count, bounds, volume and opening coordinates.
   Test the mesh at 48 and 128 segments separately for closure and
   orientation. Retain exact-mode refusal of any mesh fallback.
2. Retain source face keys and directed trim intervals through final
   assembly, including multiple surviving fragments of one face.
   Check support, endpoint identity and orientation before enabling
   motion. Reject unresolved contact, stale handles and invalid
   correspondence. Never treat a missing record as zero motion.
3. Compare volume and four rates with the circular-segment reference.
   Check first moments and the six centroidal inertia components and
   their rates against the [controls](https://github.com/lassiiter/solidgrad-benchmarks/blob/30b48b6c582f2e7506724498478fdff6f27a1d66/results/architecture/a6-wall-955e49f1/control.jsonl).
   Use 10⁻⁸ componentwise error scaled by max(1, absolute reference).
   Verify native forward motion, signed reverse products, the adjoint
   identity and fresh regular edits. Separate endpoint and mesh
   derivatives from continuous integrals. Trace numerical probes and
   rebuilds and require zero on supported native derivatives.
4. Compare runtime and heap with the same inputs and retain A5 budgets
   and the enclosed-slot regressions. Report unsupported geometries
   separately. This screen covers a single transverse exit through
   a circular end. It does not establish corner or multi-wall support.

The [first repair](../benchmarks/slot-notch.md) builds all 48 transverse
exits at `8386d5c2`. Preserve these results, including the fresh edit
and finite-difference diagnostics, as regression data.

##### Transverse exits at an arc junction

Replay the [40 paired programs](https://github.com/lassiiter/solidgrad-benchmarks/blob/078847b7fa8567c6f535c29bf6fcc6ae723979cc/results/architecture/a6-notch-8386d5c2/junction.jsonl)
with both placement orders and both penetration depths. The
end radius is 1 mm, span is 6 mm and signed distances from the
split vertex to the wall are 0, ±0.0000005 and ±0.000002 mm.
All 20 whole arcs and eight split controls build. Twelve split
cases fail despite regular circle intersections.

1. Recover all 40 builds without relaxing the 40 physical contact guards.
   Verify coincident supports, orientation and parameter motion before
   treating a subdivision as redundant. Preserve source intervals and
   reject incompatible histories. Test noncoincident and independently
   movable neighbors as controls.
2. Repeat the single-wall geometry, STEP, derivative and cost checks
   above. Include edits crossing the sketch split. Compare continuous
   properties to the unsplit reference and the segment formulas.
   Distinguish a change in mesh correspondence from a physical change
   of topology. Refuse invalid frozen motion and report all switches.

The [junction repair](../benchmarks/slot-junction.md) at `c86a9091` builds
all 40 cases. Both frozen outputs pass the local edits. Keep the
independent-motion rejection and all original controls.

##### Side exit mesh correspondence

Use the [96 wider edits](https://github.com/lassiiter/solidgrad-benchmarks/blob/21959fda2e73cf1f8a98f91ca6690c4638b56b69/results/architecture/a6-junction-c86a9091/expanded.jsonl) as development
data. The start is the exact split position, including matching
whole-arc controls. Vary angle and shift together to place the
split at ±0.000007, ±0.000010 and ±0.000020 mm while holding the
penetration fixed. Separate both depths, both placements, both
grids and each representation.

1. Preserve the 40 successful replays. Investigate all 32 distance
   refusals with unchanged mesh layout. Check trim ownership, station
   order and branch identity independently of coordinate distance.
   Keep the global matching tolerance unchanged. Never accept a
   replay based on counts or connectivity alone.
2. Require positions and corner normals within 10⁻⁸ scaled by
   max(1, absolute reference) on verified corresponding fresh samples.
   Exercise forward and reverse motion, normals, signed loads,
   cancellation, fresh edits, rollback and a new capture after rejection.
   Check geometry and continuous rates on all 96 fresh builds.
3. Retain the 16 changed B-reps and eight further mesh switches as
   separate controls. Reject stale correspondence. Compare time and
   memory with the existing paths and rerun the A5 and slot checks.
   Extend to nearby dimensions and poses before generalizing.

The [wider replay study](../benchmarks/slot-replay.md) at `dacdaf15`
preserved 40 successes, recovered 32 and refused the 24 switches.
Keep the 64 posed neighbors, including the angular bin change with
unchanged indices. The short-face finite differences remain diagnostic.

##### Slot replay cost

The [recorded costs](https://github.com/lassiiter/solidgrad-benchmarks/blob/0bfec9e3ff5f450cc5e68bfaaba5dfbfdd1092b5/results/architecture/a6-replay-dacdaf15/summary.json)
show the median peak requested heap on the 40 previously accepted
edits grew from 96,011 to 141,506 bytes. Recovering correspondence
on the other 32 successes currently needs a fresh tessellation.

1. Measure live allocations at build, history resolution, ordinary
   evaluation and checked replay. Compare retaining the full build
   with keeping only the information needed to verify identity.
   Preserve one edited solid build per call, zero fresh tessellations
   on ordinary success and at most one on a distance refusal.
2. For the 40 ordinary successes, target median peak requested heap
   within 10% of 96,011 bytes for each output. For the recovered,
   mesh switch and topology switch groups, keep median peak within
   10% of the `dacdaf15` group medians. Check zero net allocation
   after drop. Compare paired warmed times per group on the same
   host, with a limit of 1.25 times baseline plus 50 µs per output.
3. Preserve every decision in the 96 edits and 64 posed controls,
   the geometry and derivative checks above, and A5 limits. Keep
   the fresh connectivity check unless an equivalent independent
   test is demonstrated. Report costs for refused calls separately.

The [memory study](../benchmarks/slot-replay-memory.md) at `7444ec77`
met the replay limits. Retain the 96 wider edits and the angular
switch in the 64 posed neighbors.

##### Mixed line and arc side exits

At `e0931bbf` the [clipper](https://github.com/lassiiter/solidgrad/blob/e0931bbf/crates/solidgrad-booleans/src/arc_opening/tangent/notch.rs)
kept straight rails whole. Extending a slot farther through the
same stock wall moves an exit from a circular arc to a straight rail.
Use this transition to check general profile clipping, trim ownership
and derivative validity when a source face disappears.

1. Start with the 20 × 15 × 10 mm stock and 12 mm through cutter
   centered at (10 + shift, 7.5) in section, radius 1 and span 6 mm.
   Use angles θ = ±15° and ±35°. Set the right end center's signed
   distance to the wall to d = k r |sin θ| with k = 1.25, 0.5, −0.5
   and −1.25. Set shift = 10 − d − 3 cos θ. Use whole and split ends,
   and both placement orders, for 64 regular programs. Report the
   16 arc-only, 32 mixed and 16 straight-only exits separately. Add
   32 junction controls at k = ±1. Keep all cases in the denominator.
2. Establish a baseline before changing construction. Compare both
   mouth roots with directed line and arc intersections. Check one
   valid paired solid, retained and discarded intervals, orientations
   and direct and captured STEP against independent OCCT cuts and
   section integrals. Test 48 and 128 segments for mesh closure.
   Keep exact-mode failures visible, including any wrong successes.
3. Apply the [single-wall accuracy and derivative checks](#slots-through-one-side-wall)
   on regular cases, including all ten properties, four rates per
   property and signed loads. Trace native work and compare alternate
   program orders. Distinguish an endpoint moving between supports
   from a change in physical topology. Refuse unverifiable gradients
   and stale mesh reuse. Test neighboring dimensions and both sides
   of the junction before generalizing. Retain A5 and replay budgets.

The [mixed study](../benchmarks/slot-mixed.md) at `afae0450` passed
all 64 regular programs and 48 additional crossings.

##### Exact line and arc junctions

1. Replay the 32 exact line and arc controls at k = ±1 on both
   grids. First prevent unverified shift derivatives on the 16
   existing builds. Check positions, corner normals, signed and
   zero loads before contraction. Keep valid construction, STEP
   and recapture available. Test solver rollback and stale reuse.
2. Recover all 32 solids with the same paired, oriented boundary
   and STEP checks as the regular exits. Prove the transverse
   root at a shared endpoint using scale-aware roundoff bounds.
   Avoid sliver faces and retain directed source ownership for
   every surviving and discarded wall. Keep physical near-contact
   refusals and the existing clearance policy.
3. Check the ten continuous properties separately from mesh
   correspondence. Verify four rates and signed pullbacks against
   independent section integrals and both one-sided limits.
   Refuse any unresolved derivative. Vary dimensions, orientation,
   placement, profile partition and distance on either side of
   the junction. Retain the regular exits, wider replay, trace
   and A5 limits. Report unsupported cases separately.

The [support study](../benchmarks/slot-support.md) at `9281ad39` verified
the 32 exact cases and 128 new programs. Retain separate validity
checks for continuous and sampled outputs.

##### Short strips near a junction

1. Start from the [384 offsets](https://github.com/lassiiter/solidgrad-benchmarks/blob/809069c41feb8e1f64af7a2b721af706de2f3616/results/architecture/a6-support-f9581d7a/band.jsonl.gz). Each
   endpoint moves by ±10⁻⁴, ±10⁻⁵, ±2 × 10⁻⁶, ±5 × 10⁻⁷, ±10⁻⁸
   or ±10⁻¹⁰ mm in x. Keep the 192 regular successes. Reproduce
   96 rejected constructions near k = +1 and 96 valid solids near
   k = −1 with missing continuous rates. Begin with 15° and the
   two signs of 5 × 10⁻⁷ mm. Test both grids and orderings.
2. Separate representable trims from uncertain incidence. Measure
   signed source length and projected gap, coordinate roundoff,
   edge pairing, chord spacing and STEP resolution. Check local
   construction, large translations and changes of units before
   adopting scale-dependent bounds. Do not broaden the exact event
   window or change global welding or physical tangency tolerances.
3. Target one paired solid and native STEP with independent section
   and OCCT checks for every resolvable case. Keep all attempts
   in the denominator. Verify continuous properties, signed pullbacks,
   source ownership and opening rates to the [existing limits](#slots-through-one-side-wall).
   Require fresh correspondence before enabling mesh edits.
   Keep uncertain motion blocked even for zero loads and measure
   costs separately for successes and refusals. Preserve A5, replay
   and the IDR v1 compatibility cases.

The [short-strip study](../benchmarks/slot-strips.md) at `0f596bdf`
verified 320 histories. Keep 32 refusals and 32 unverified solids
explicit until the sub-resolution cases have a separate proof.

##### Translated slot closure

1. Replay the [65 scale and translation cases](https://github.com/lassiiter/solidgrad-benchmarks/blob/8a4c92aed9f2f2c8c2ea40231b74a701bf78a8b0/results/architecture/a6-strips-0f596bdf/verified-scale.jsonl.gz)
   with [the original driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/8a4c92aed9f2f2c8c2ea40231b74a701bf78a8b0/results/architecture/a6-strips-0f596bdf/scale.py). Minimize the two
   unpaired meshes at x = 100,000 mm with −10⁻⁷ and −9 × 10⁻⁸ mm
   offsets. Compare the same model built locally then placed, with
   placement of both operands before subtraction. Check all three
   length scales, both signs of k, both placement orders, split ends,
   both grids and a sweep of neighboring origins.
2. Check opposite edge uses, oriented cap and wall contours, shell
   count, signed volume and exact-mode status before returning a
   capture. A failed exact construction must refuse explicitly.
   No mesh fallback or unpaired success. Keep the 34 valid exchanges.
   Compare against local section integrals and independent OCCT cuts
   using coordinates relative to the stock. Test the 13 refusals
   at x = 10⁸ mm separately. Record rounding before clipping,
   assembly and export. Do not loosen global tolerances.
3. Preserve the 320 supported programs, the 32 exact controls,
   fresh replay vetoes and continuous and mesh validity checks.
   Keep unresolved motion blocked before zero loads. Report costs
   separately for refusal and valid solids. Retain the wider
   replay controls, A5 budgets and both IDR v1 cases.

The [closure study](../benchmarks/slot-closure.md) at `a0b5f546` blocks
all 28 unpaired results. Preserve the 146 closed builds and 191
explicit failures until a construction replacement proves closure.

##### Narrow cylindrical STEP faces

1. Start from [programs 221 and 222](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/programs.jsonl.gz).
   In a 20,000 × 15,000 × 10,000 mm block translated 100,000 mm,
   use k = −1 and δ = −5 × 10⁻⁷ mm. Compare moving both operands
   with moving the finished solid. Preserve the native result.
   Reproduce the eight failing cases on all three export routes and
   compare with 189 and 190, whose imports pass the validity check. Preserve the
   [13 independent face areas](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/area.jsonl.gz), including
   27, 28, 189 and 190 with a 3.16% error.
2. Measure the actual cylindrical face area, radius, signed sweep,
   local edge length, endpoint identity, seam and edge tolerances.
   Compare with directed trim intervals and independent intervals
   computed in local coordinates. Check uncertainty separately
   from angular resolution. The [reference direction probes](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/frame.jsonl.gz)
   sometimes change reader validity while moving the recovered
   area. Do not accept a passing import that loses the strip.
   Test both angular directions, scales, placements, neighboring
   origins and sweeps on both sides of the reader precision.
3. Target one valid native STEP solid on direct and both captured
   routes for each representable case. Verify short-face area and
   edge length within 1% relative error and retain the volume and
   bounds limits. Require explicit export refusal if unsupported.
   Report validity, fidelity and refusal separately. Preserve 414
   valid reads and investigate the 27 property discrepancies.
   Do not inflate tolerances or alter the analytic solid to make
   a reader accept it. Keep all 337 programs and prior derivative,
   replay, A5 and IDR checks in scope.

The [narrow face study](../benchmarks/slot-step.md) at `51f1d244` verified
all 438 exchanges. Of 169 focused programs, 167 built and passed,
including 94 on length-scaled rational arcs. Two failed construction.

##### Translated slot inertia

1. Replay the [27 discrepancies](https://github.com/lassiiter/solidgrad-benchmarks/blob/20d47dd4d94ff47a4bed0e2bdbef8c432966ae32/results/architecture/a6-step-51f1d244/analysis.jsonl.gz) and
   the 310 other programs from the closure study. Start with program 66
   (scale 0.001 at 100,000 mm) and 336 (unit scale at 10⁸ mm).
   Reproduce all three exchange paths. For program 46, retain the failed
   local reconstruction as a separate outcome.
2. Compare section quadrature with direct B-rep evaluation and
   imported mass properties in a common local frame. Keep the four
   earlier independent OCCT disagreements among 51 controls visible.
   Measure errors in cap planes, circle centers, trim endpoints and
   generator alignment before and after writing and reading. Use
   the symmetry of an extruded section to check that centroidal xz
   and yz vanish. Distinguish integration error, loss during world
   placement and loss in decimal serialization. Test neighboring
   placements, reversed axes and both orders of cutting and moving.
3. Require scaled error ≤10⁻⁸ per component for volume, three first
   moments and six centroidal inertia entries after unit normalization.
   Use max(1, |reference|) as denominator. Report all failures,
   including previously passing controls. Preserve the physical
   placement, 438 valid imports, native closure guard, short-face
   checks and earlier derivative, replay, A5 and IDR results.
   Do not count a local reconstruction in place of a world export.

The [precision study](../benchmarks/slot-frame.md) at `ecd83056`
recovered seven programs. Keep the other 20 open. Replay all 337
after each change. After resolving orientation, trace loss in the
construction and world placement of 66 and 336, including discrepancies
between their cap models and the reference. Track 330, 334 and 336
where the two ends disagree. Keep the 48 neighbors, 169 short-face
probes and 40 tilted cylinders as controls.

The [shared-circle study](../benchmarks/slot-stations.md) at `d25265e2`
removed 76 measured rim mismatches. The worst component error on
the 20 misses fell to 7.82 × 10⁻⁷. All 20 remain open. Track the
xy regressions on 88 and 96 and xz regressions on 98 and 106.

##### Local geometry and placement

1. On the 78 successful programs that translate a finished cut,
   compare a single local B-rep plus rigid placement with actual
   world coordinates. Start with 66 and 336. Track the original
   cap stations and supports, local shape identity, mass properties,
   transform composition and placement through both the SolidGrad
   and OCCT readers. Check correctness in the world frame and after
   physical inverse translation separately. A consumer that ignores
   a placement must not silently receive a part at the origin.
2. Test if precision can survive a consumer's physical copy. Compare
   the actual vertices, trim curves and surface frames before and
   after that copy. Distinguish errors from transforming geometry
   from errors in the consumer's property integration. Compare against
   a high-precision transform of the source, including sub-unit and
   rotated cases. Keep alternative instance measurements separate.
3. Retain the original world-exchange criteria, both cut orders,
   all 337 construction outcomes, the 48 neighboring slots, 169
   short faces and the signed-volume controls. Keep all 76 shared
   circles. Repeat the [160 offsets](https://github.com/lassiiter/solidgrad-benchmarks/blob/7518ea2eef4f48042def6c09defe9c9fde28b2a7/results/architecture/a6-stations-d25265e2/sample-new.jsonl.gz)
   and [80 rotations](https://github.com/lassiiter/solidgrad-benchmarks/blob/7518ea2eef4f48042def6c09defe9c9fde28b2a7/results/architecture/a6-stations-d25265e2/rotation-new.jsonl.gz). Track the
   total, each pass lost or gained and every inertia component.
   Preserve the A5, derivative, replay and IDR checks.

At `1c54c472` the [reader comparison](../benchmarks/slot-placement.md)
passed 78 translation and 80 rotation checks on standalone and
assembly placements. Mapped items remain unsupported. The alternative
physical copy missed on 21 translations and all 80 rotations.
Retain the world export and the original 20 open cases.

##### Face contributions to translated inertia

1. Start with [case 66](https://github.com/lassiiter/solidgrad-benchmarks/blob/f7aee7a234b3ce8058ad93a206e2ac8092b8c886/results/architecture/a6-local-1c54c472/66-world.step) at scale 0.001,
   [336](https://github.com/lassiiter/solidgrad-benchmarks/blob/f7aee7a234b3ce8058ad93a206e2ac8092b8c886/results/architecture/a6-local-1c54c472/336-world.step) at unit scale and 320 as a passing
   world control. Include 72, 80, 88, 96 and 328 where the world
   cap estimates pass and the full inertia fails. Keep the original
   order of operations and both direct and captured files.
2. Compare each 3D trim with its two uses on the adjacent surfaces
   after OCCT import and physical inverse translation. Measure the
   endpoint and interior gaps, face orientation and the signed
   closure residual. Distinguish what was written in STEP from
   what the reader reconstructed. Check both caps against the
   [independent section integrals](https://github.com/lassiiter/solidgrad-benchmarks/blob/f7aee7a234b3ce8058ad93a206e2ac8092b8c886/results/architecture/a6-local-1c54c472/caps.jsonl.gz).
3. Integrate signed contributions to volume, first moments and all
   six inertia entries in a nearby frame. Check convergence, compare
   with OCCT and isolate xz and yz cancellation. Only infer zero
   from symmetry in the reference. Preserve measured cross terms in
   the implementation. Test any proposed correction on real exported
   solids before accepting it.
4. Require a reduction in the original 20 misses at 10⁻⁸ without
   losing a passing program. Report all changes per component. Retain
   every [placement and exchange control](#local-geometry-and-placement),
   A5 budgets, derivative checks, replay and IDR. Keep the five
   distant tilted-cylinder volume discrepancies open.

At `e76135fb`, [matching the cap directions](../benchmarks/slot-cap-frames.md)
recovered five programs. Fifteen still miss at 10⁻⁸. The world
measurement before inverse translation misses on 57 of 78, with
a larger peak. Preserve the separate measurements.

##### Trim closure on adjacent faces

1. Reproduce the [15 physical misses](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/summary.json).
   Track 330 and 336 where the peak error worsened and 334 where
   xz remains high. Use 72 for a near-threshold xy miss, 98 for
   a short segment, 104 for a larger xy error and 66, 320 and 328
   as passing controls. Preserve the original componentwise gate.
2. Trace each endpoint from the writer’s 3D trim to the imported
   3D curve and both reconstructed parameter curves. Compare equal
   parameters, closest physical points and vertex agreement separately.
   Locate orientation or parameter mismatches, gaps within each face
   loop and disagreement across each edge. Compare adjacent faces
   with the independent section and [signed surface integral](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/flux-new.jsonl.gz).
3. Test explicit STEP parameter curves against reader reconstruction
   on the same solids. Show that curve geometry, both endpoint senses,
   signed closure, validity and cross-reader placement survive. Measure
   how the result changes when the integration starting point moves.
   [Closing gaps in quadrature](https://github.com/lassiiter/solidgrad-benchmarks/blob/d86790020a3cf15cd700909a45606384e1aa6c00/results/architecture/a6-cap-frames-e76135fb/links_uv.jsonl.gz) remains
   diagnostic. Count only real world exports and physical inverse
   copies toward the exchange target.
4. Reduce the 15 misses without losing a passing program. Track
   all six inertia terms and the larger direct-world peak. Keep
   all 337 construction outcomes, 438 valid imports, 48 neighbors,
   169 short faces, 76 shared rims, 160 offsets, 80 oblique rotations,
   80 signed Y and Z placements and all earlier placement, cylinder,
   A5, derivative, replay and IDR controls. Repeat separate and paired
   export timings. Keep the five distant cylinder volume misses open.

The [explicit wall curves](../benchmarks/slot-trim-closure.md) retained
the same 15 misses and increased endpoint disagreement. The largest
original interior gap is a chord on a cylinder. The prototype reduced
it without changing which programs pass. No writer change shipped.

##### Short transverse arcs and plane origins

1. Reproduce [122, edge 258](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/122-world.step) and its
   [circular alternative](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/122-circles.step). Trace the 32 chords
   through native topology, reconstruction and the STEP writer.
   Distinguish one shared edge from a chain or an orphan. Test
   near and far placements, either traversal, both caps, tilted
   axes, small radii and sweeps near the reader’s full-turn cutoff.
2. Recover a short arc only from its own transverse plane and
   cylinder. Bound endpoint, radius and axis residuals by measured
   roundoff. Require an unambiguous turn and distinguishable
   endpoints. Preserve the existing rejection of ambiguous supports,
   seams, diameters and unrelated straight edges. Check the actual
   number, radius and length of circular edges on both readers.
   Verify the extra interior samples follow the short interval.
   Minimize an example under the owning tests.
3. Measure [all 2,340 shared edges](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/closest.jsonl.gz) again.
   Target the [prototype’s](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/summary.json) maximum sampled gap
   below 10⁻⁸ in design units with no new physical inertia miss.
   Record changes in signed closure, physical and direct world
   peaks, including the larger prototype errors on the 98 family.
   Count geometric accuracy and inertia separately.
4. Follow the [11 xy misses from rounding plane origins alone](https://github.com/lassiiter/solidgrad-benchmarks/blob/dda557d519281e45b8f2a0cd50b27be16a09c1f2/results/architecture/a6-pcurve-42ba75b9/rounding.jsonl.gz).
   Separate the cap and side planes. Compare their signed distances
   to native vertices, lines and cylinder junctions before and after
   placement. Test equivalent plane origins with preserved local
   offsets. Reject any change that moves a support beyond roundoff.
   Keep the 15 physical misses open until the original component
   checks recover on real exports. Retain all [trim controls](#trim-closure-on-adjacent-faces),
   earlier regression budgets, confirmations and IDR checks.

At `7144d700`, [58 short edges](../benchmarks/slot-short-arcs.md)
recovered their circles. The largest sampled gap between face uses
fell to 9.57 × 10⁻⁹. All 15 physical misses remain. Correcting
sloped plane origins in isolation recovered three of 11 xy misses
but did not recover a world export.

##### Signed volume under translation

1. Compare [native local results](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/local-surfaces.jsonl.gz) with
   [world placements](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/programs-surfaces.jsonl.gz) for the same
   [337 programs](https://github.com/lassiiter/solidgrad-benchmarks/blob/0c69d03cc85ea2faab0155a9c849a0c589202677/results/architecture/a6-closure-a0b5f546/programs.jsonl.gz).
   Of 197 that move both operands before cutting, 50 built only
   locally. Start with the 21 reporting inverted volume. Minimize
   52 and 53 at unit scale and 65 at 0.001. Compare 66 where the
   completed cut moves last. Retain 46, which builds only in world
   coordinates, and 60 and 61 where the measured gap rounds to zero.
2. Trace the actual Boolean route and each volume decision for
   operands and result. Compare oriented mesh sums about the world
   origin and a nearby reference with independent high-precision
   evaluation on the same vertices. Check closure, face winding,
   signed section quadrature and OCCT separately. Establish whether
   construction, volume validation or earlier operand rounding is
   responsible. Use reversed shells, open boundaries and genuinely
   unchanged differences as negative controls.
3. Recover valid exact cuts with preserved construction history.
   Keep the [closure guard](#translated-slot-closure), original
   clearance limits and explicit uncertainty and motion refusals.
   Never take the absolute value to hide inversion. Verify retained
   and value-only routes, both grids, direct and captured STEP,
   independent properties and regular derivatives. Do not count
   a moved local replacement as a successful world construction.
4. Retain the [146 existing builds and 438 imports](https://github.com/lassiiter/solidgrad-benchmarks/blob/6f6a2c950b79b49452cfb858d77935a89ea2d8cc/results/architecture/a6-arcs-7144d700/summary.json).
   Separate new solids from these controls. Preserve the [short
   edges and plane checks](#short-transverse-arcs-and-plane-origins),
   all earlier accuracy, cost, replay and IDR gates. Keep the
   15 physical inertia misses, the 57 direct world misses and five
   tilted cylinder volume discrepancies open. Track the 26 open trim,
   two no-removal and one watertightness failures separately.

At `fa2556c5` the [volume study](../benchmarks/slot-volume.md) found
21 open candidates and recovered eight through analytic construction.
The other 13 remain open. Keep the prior 438 imports and 24 new
imports separate. The new cuts miss inertia accuracy in all eight
cases. The broader comparison found an angular motion error with
unchanged connectivity. Address this before further coverage.

##### Split arc motion at large offsets

1. Reproduce the [96 comparisons](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/split-rate.jsonl.gz)
   on the eight newly retained slots, both grids, both construction
   orders and the local controls. Start with 81, vertex 25 at 48
   segments, versus unsplit 65. Follow 87, 113 and 119. Vary the
   angle at fixed shift by ±10⁻⁴ and ±10⁻⁵ degrees. Check station
   identity, layout and ownership before comparing derivatives.
2. At the redundant split and the adjacent samples of the uncut
   semicircle, compare to the rigid tool rotation about its own
   placed center. Use the original sketch vector and angle to
   compute the reference without subtracting distant positions.
   Isolate chart selection, cylinder phase and interpolation. Inspect
   [the shared meridian](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-diff/src/seam.rs) and
   transpose on both caps. Check non-seam and ambiguous controls.
   Preserve the incidence and clearance limits. Do not merge nearby
   generators or infer a station from the current loss.
3. Require scaled error below 10⁻⁷ against the analytic rotation on
   the affected stations, agreement of a signed mesh load and its
   transpose within 10⁻⁸, and no new probes or fallbacks. Report
   fresh and frozen differences separately, including world rounding
   and normal errors. Check the local controls within 10⁻⁸. Retain the
   full comparisons across all four inputs, refusals, 154 solids,
   462 imports, 48 neighbors, 48 randomized cases, independent
   properties, STEP, A5, replay, IDR and cost checks.
4. Next, extend the weighted inertia graph to translated stock.
   Keep all [192 placement outcomes](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/reverse.jsonl.gz),
   especially the 60 reverse refusals and four disagreements.
   Compare signed loads against section quadrature, explicit
   Jacobians and fresh edits. Preserve the no-column reverse rule.
   Keep open the remaining 42 local-only builds, inertia misses and
   tilted cylinder discrepancies.

[Rotation result](../benchmarks/slot-meridian.md) at `6812f67c`. All
240 captures passed the analytic angular and signed load tests.
The worst angular error fell from 0.01724 to 4.10 × 10⁻¹⁰ radii per
degree. Finite differences remain noisy at large offsets.

##### Weighted inertia for translated stock

1. Replay the [192 controls](https://github.com/lassiiter/solidgrad-benchmarks/blob/68666d6205af4fbdd117c623937a8c6782a407f6/results/architecture/a6-volume-fa2556c5/reverse.jsonl.gz) at both scales,
   all six offsets and both placement orders. Preserve the 20 build
   failures and eight closed-capture refusals as separate categories.
   Support all 60 translated stock cases with a valid Jacobian. Retain
   the 104 existing reverse results and isolate the four discrepancies
   above 10⁻⁸. Require normalized signed load error below 10⁻⁸ across
   the 164 eligible cases. Report unresolved accuracy misses separately
   from coverage.
2. Trace [the two operands](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/inertia.rs)
   through actual construction ancestry. Distinguish the stock, the
   cutter and transforms applied after the cut. Exercise both node
   orders, chained shifts, shared expressions, equal and opposite
   translations, stock dimensions and vertical motion within through
   clearance. Require cancellation under a common translation and
   zero load on a final shift. Preserve refusal for unsupported
   ancestry, invalid history and non-through cuts.
3. Test all six tensor components and mixed signed weights against
   independent section quadrature, explicit Jacobians and fresh edits.
   Separate rounding in the placed geometry from errors in the
   reverse pass. Verify execution without parameter columns, local
   probes or rebuild fallbacks. Measure runtime and memory. Keep the
   240 motion checks, 337 construction outcomes, 462 STEP imports,
   randomized neighbors, A5, replay, IDR and confirmation checks.
4. Track the 42 local-only builds, 15 prior and eight new inverse
   inertia misses, 57 direct world misses and five tilted cylinder
   discrepancies independently. A successful reverse call alone
   does not verify a physical property.

[Stock result](../benchmarks/slot-stock.md) at `64872309`. All 60 newly
supported cases met the signed transpose target. The 104 previous
calls kept identical results. The accuracy target remains open on
four completed cuts translated by 10⁸ radii.

##### Inertia gradients after distant placement

1. Start with the [measured rates](https://github.com/lassiiter/solidgrad-benchmarks/blob/b09d3673ed4c32526f170b8117ff8e2a786058a0/results/architecture/a6-stock-64872309/study.jsonl.gz) for 71
   versus 65. Repeat 87, 103 and 119. At radius 0.001 mm, compare
   the local cut, the cut with translated operands and the cut
   followed by a 100,000 mm shift. The four signed discrepancies
   occur in the angle column. Resolve the individual contributions
   of straight and circular supports to rotation. Compare the
   forward plane velocity at the final rail to the torque computed
   from the authored endpoints and retained trim interval.
2. Compare evaluating centroidal properties before final translation
   with transposing the measured wall motion in the placed frame.
   Keep values, Jacobians and pullbacks consistent across retained
   and value-only captures. Preserve physical units, signed tensor
   conventions, actual history, closure checks and the rule against
   using columns or probes in reverse. Exercise nonzero final Euler
   rotations, axes, signed offsets and nearby cuts.
3. Require signed and six-component transpose error below 10⁻⁸ in
   all 164 eligible cases. Check the 14 signed and 18 component
   reverse misses and 20 Jacobian misses against independent
   quadrature separately. Keep the 10⁻⁸ physical target. Report fresh
   edit failures, layout changes and world rounding. Preserve all
   [192 outcomes](https://github.com/lassiiter/solidgrad-benchmarks/blob/b09d3673ed4c32526f170b8117ff8e2a786058a0/results/architecture/a6-stock-64872309/reverse.jsonl.gz), 24 randomized stock
   cases, negative controls, 240 mesh gradients, 337 builds and
   refusals, 462 STEP imports, neighbors, A5, replay, costs and IDR.
   Keep the earlier construction, inertia and cylinder misses open.

[Centroidal result](../benchmarks/slot-centroid.md) at `16f6e5b1`. All
164 eligible cases now pass both transpose checks, including all
88 placed after construction. The 76 other cases still contain
eight signed and ten component misses against quadrature. All 24
additional tilted slots pass locally. Of those, 12 lose mesh
closure after translation.

##### Tilted slot mesh closure

1. Use the [48 mesh pairs](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/mesh.jsonl.gz) and [pose generator](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/shift.py)
   with seed 156. Start with cut 6, eight single-use edges, then
   cut 0, 44 such edges. Retain all 24 through cuts, their 24 uncut
   prisms, both original placements and signed shifts. Start at 48
   segments and repeat at 128. Inspect the original B-rep, frozen
   plan and native export separately. Check straight and curved
   supports on the two caps and each corresponding wall.
2. Trace the first change in station identity, sample count,
   triangle ownership or vertex welding. Compare the same rotation
   with and without translation, then vary the offset, axis and
   stock dimensions. Keep small features distinct. Preserve actual
   station ancestry and the existing closure and reuse rules.
3. Require one reverse use per directed edge, no degenerate or
   duplicate triangles, positive signed volume and Euler
   characteristic zero on the through cuts and two on the prisms.
   Target zero unpaired edges across all 48 placed cases, down
   from 670 on 12 cuts at the original grid. Compare surface
   residuals and volume with local controls and verify STEP and
   motion separately. Require the same local and placed centroidal
   tensor and gradients on every eligible pair.
4. Retain the [192 inertia attempts](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/reverse.jsonl.gz) and
   account for any recovered closure refusals. Keep the 164 prior
   transpose successes, 240 station checks, 337 construction
   outcomes, 462 imports, all randomized controls, IDR, A5 and
   replay budgets. Keep the operand-first inertia errors, local-only
   builds, earlier STEP property and tilted cylinder misses open.

[Mesh result](../benchmarks/slot-tilted-mesh.md) at `07d2377f`. Every
edge has a reverse use across all 384 captures. All 192 local and
placed pairs agree exactly on inertia and gradients. All 192
STEP imports passed. The earlier 192 attempts now have 172
successful transposes and 20 build failures. The separate angular
motion check still fails for 35 placed cuts and 47 placed prisms.

##### Tilted slot angular motion

1. Keep all [192 pairs](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/candidate.jsonl.gz) and the
   [independent rotation law](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/spin.py). At 48 segments
   begin with original cut 0 and prism 0, then repeat at 128.
   Parameter 2 turns the profile about its own center and also
   translates the finished part in X. Check each contribution
   and their sum. Stock corners receive only the translation.
2. Inspect the [native rails](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/rails.jsonl.gz) and
   frozen sample recipes. In 52 of the [82 misses](https://github.com/lassiiter/solidgrad-benchmarks/blob/cd539f8906e7699531d12f919a663755edf0b07d/results/architecture/a6-tilted-mesh-07d2377f/spin.jsonl.gz)
   at least one wall lacks a generator within 10⁻⁹ mm of parallel
   to its axis. Isolate the other 30. Compare endpoint recovery,
   angular station validation and new interior samples separately.
   Retain real sketch ancestry. Preserve tiny distinct features,
   clipped openings, reverse edge pairing and refusal boundaries.
3. Target zero failures above 10⁻⁶ mm per degree in the maximum
   per-node velocity norm for each local and placed capture. Check
   common translations, tilt, radius, normals and signed adjoints.
   Compare same-plan differences at 10⁻⁴ with the independent
   reference and fresh builds where correspondence holds. Account
   for rounding and report refusals at 0.01 and 0.1 degrees.
4. Preserve all 384 closed captures, 192 paired tensor and gradient
   identities, 192 STEP imports and 172 prior transpose passes.
   Keep 240 station checks, 337 construction outcomes, 462 earlier
   imports, randomized controls, A5, replay budgets and IDR. Retain
   operand-first inertia errors, construction failures, earlier STEP
   property discrepancies and tilted cylinder limitations.

[Angular motion result](../benchmarks/slot-tilted-spin.md) at `eb510ad4`.
The 192 placed cases now have zero angular velocity failures.
All 48 additional oblique tests pass. Large frozen probes retain
their correspondence refusals. Small fresh edits still switch
layouts in 123 cases.

##### Tilted slot layout stability

1. Keep the [192 placed stencils](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/layout.jsonl.gz) and
   their local controls at ±10⁻⁴ degrees. Start at original prism
   1 at 48 segments and additional cut 3 at both resolutions for
   changed counts. Compare original cut 0 at 48 for fixed counts.
   Separate rail recognition, height rows, diagonal selection,
   cap triangulation, face order and vertex indexing. Verify
   station ancestry before and after translation.
2. Recover stable row counts for the six switches first. Keep all
   69 stable layouts and target zero changes on the 117 other
   fixed-count switches where both triangulations are regular.
   Report genuine event boundaries, verify signed orientation,
   nondegeneracy, support residuals, edge pairing and chord error.
   Require the same B-rep and continuous results. Keep strict
   layout comparison and rejection on real correspondence loss.
   Never hide an index change by relaxing the solver guard.
3. Test neighboring steps and signed offsets, the 48 extra
   [arbitrary-axis cases](https://github.com/lassiiter/solidgrad-benchmarks/blob/0a75842fbfde197da1376c508df42c4b87619731/results/architecture/a6-tilted-spin-eb510ad4/split.jsonl.gz) and new
   independent rotations. Require angular velocity errors below
   10⁻⁶ mm per degree, check normals and signed pullbacks, and
   compare fresh and frozen differences where the layouts agree.
   Measure rounding against rigid translation controls.
4. Retain 384 closures, 192 paired tensors and STEP imports,
   172 earlier inertia successes, 240 station checks, 337
   construction outcomes, 462 imports, randomized controls,
   A5, replay budgets and IDR. Retain known operand-first,
   construction, STEP property and tilted cylinder issues.

[Layout stability result](../benchmarks/slot-tilted-layout.md) at `726d410c`
(`neon/solidgrad-goal`). All 192 placed stencils (0 count switches, 0
fixed-count switches), all 192 local controls, all 48 oblique cases and
all 144 unseen `seed 159` arbitrary-axis confirmations retain stable
layouts with 192/192 local-to-placed layout parity, 384/384 closures,
192/192 STEP imports and strict frozen refusal preserved.

##### Distant operand-first slot construction

1. Investigate the remaining operand-first distant through-slot build
   failures recorded in [slot-volume](../benchmarks/slot-volume.md) (including
   the eight plane-check inversions at `10⁸ mm` such as cases 52 and 53
   where `arc_opening/tangent.rs` tests `(v - p.origin) · n` and
   generator/circle residuals against a fixed `10⁻⁹ mm` floor despite
   `~1.5 × 10⁻⁸ mm` binary64 rounding at `10⁸ mm`).
2. Audit every world-space `EPS = 10⁻⁹` comparison in
   `crates/solidgrad-booleans/src/arc_opening.rs` and `tangent.rs`.
   Use exact B-rep topology/surface directions and scale-aware
   coordinate rounding bounds without ever substituting an uncertified
   local cut or weakening clearance, tangency, near-contact or closure
   guards.
3. Require valid closed B-reps with exact history, reciprocal twins,
   positive signed volume, native derivatives (zero local probes or full
   fallbacks), valid single-solid OCCT STEP reimports and preserved
   refusals on genuine near-contact/zero-gap/blind/disjoint inputs.
4. Retain all 384 tilted closures, 192+48+144 layout stability checks,
   A5 timing/heap budgets, full Rust/Python/OCCT suites and IDR
   compatibility.

[Distant operand-first construction result](../benchmarks/slot-distant-construction.md)
at `0c3c1b17` (`neon/solidgrad-goal`). All 192/192 translated slot inertia
controls build cleanly (recovering 20/20 prior failures with 0 mesh, probe or
OCCT failures), 337 programs rise from 154 to 156 (recovering 52 and 64 with
154/154 prior preserved and 16/16 guards refused), and 48/48 unseen `seed 160`
distant cuts (32 3D-tilted) pass closure, STEP, plate moments/inertia and
angular velocity parity (`3.58 × 10⁻⁸` relative).

##### Operand-first distant centroidal inertia accuracy

1. Reproduce the operand-first `10⁷–10⁸`-radius centroidal inertia derivative
   discrepancies across the now-complete 192 translated slot inertia controls
   (up to `7.59 × 10⁻⁸` reverse-vs-Jacobian transpose error and
   `2.56 × 10⁻⁷` signed / `1.62 × 10⁻⁷` component error vs local/quadrature
   at `10⁸` radii, and `1.71 × 10⁻⁸` at `10⁷` radii, whereas all 96
   `order = after` controls stay below `4.40 × 10⁻¹⁴`).
2. Locate where shared operand translations cancel in
   `crates/solidgrad-core/src/seed/plate/trimmed.rs`, `trimmed/inertia.rs`,
   `program/inertia.rs` and `diff.rs` (e.g., world-frame plane origins and
   tool torque lever arms when stock and tool share a large common shift
   before cutting).
3. Require all 192/192 translated slot inertia controls (both `order = before`
   and `order = after`, `s ∈ {0.001, 1}`, `radii ∈ [0, 10⁸]`) and unseen
   distant operand-first cohorts to pass both reverse-vs-Jacobian transpose
   and independent quadrature checks below `10⁻⁸`, with zero local probes,
   zero full fallbacks and exact cancellation of common stock+tool shifts.
4. Preserve all 156/337 distant constructions, 48/48 `seed 160`, 384 tilted
   closures, 192+48+144 layout stability checks, A5 timing/heap budgets, full
   Rust/Python/OCCT suites and IDR compatibility.

[Operand-first and pre-rotation distant centroidal inertia
result](../benchmarks/slot-operand-inertia.md) at `f77e3571`
(`neon/solidgrad-goal`). All 192/192 translated slot inertia controls pass
transpose (`5.43 × 10⁻¹⁴`), exact-program (`2.23 × 10⁻¹³`), 64-pt Gauss
quadrature (`4.54 × 10⁻¹³`) and bit-for-bit inference (`0.0`) checks, and all
192/192 clean separate-`Translate` controls match `x = 0` and quadrature
(`4.15 × 10⁻¹³`). All 48/48 unseen `common = ±10⁷, ±10⁸` 15-parameter tilted
`variants()` (`9.15 × 10⁻¹³`, exact `0.0` on common/vertical/final shifts),
48/48 `seed 160` 3D-tilted cuts (`0.0` parity) and 24/24 unseen `seed 161`
post-origin `Translate -> Rotate/RotateAxis` cuts and prisms (`8.03 × 10⁻¹²`)
pass with zero probes/fallbacks and `0 B` A5 heap delta.

##### Continuous centroidal inertia for drilled plates

1. Extend continuous centroidal inertia (`plate_inertia`,
   `plate_inertia_jacobian`, and `plate_inertia_pullback` where supported)
   beyond single through slots and line-and-arc prisms to certified
   rectangular and vertically rounded plates with independent cylindrical
   through bores, blind/stepped cylindrical cavities, and rim/exterior blends
   (already supported by `plate_moments` in
   `crates/solidgrad-core/src/seed/plate.rs`), including arbitrary 3D poses
   and distant translations (`InertiaFrame`).
2. Derive exact closed-form dual-number centroidal covariance and inertia
   integrals (including parallel-axis shifts, arbitrary 3D orientation, exact
   quarter-circle rounded corners, stepped coaxial cylindrical cavities, and
   circular rim/exterior fillets and chamfers) without triangulation or
   numerical probes, and verify invariance under mesh refinement (`n = 24, 48, 128`)
   and translation (`0` to `10⁸ mm`).
3. Validate values, forward Jacobians, reverse pullbacks, and inference
   captures against independent analytical / PyTorch quadrature and OCCT STEP
   mass properties (`< 10⁻¹⁰` analytic / `< 10⁻⁶` OCCT), with zero local
   probes, zero full fallbacks, explicit refusals on unsupported/open shapes,
   and preserved `IDR-RBOX-001` / `IDR-SLOT-001` compatibility.
4. Preserve all prior A6 slot/prism inertia, distant construction, layout
   stability, A5 timing/heap budgets (`0 B` heap delta on unchanged paths),
   and full Rust/Python/OCCT/IDR suites.

[Continuous centroidal inertia for certified drilled plates
result](../benchmarks/drilled-plate-inertia.md) at `878a4b4d`
(`neon/solidgrad-goal`). All 18/18 feature-matrix programs across all six
certified families (`≤ 6.40 × 10⁻¹²` OCCT `I`, `≤ 8.84 × 10⁻¹⁶` OCCT vol,
`0.00` resolution/inference parity, 18/18 PyTorch `gradcheck`), 18/18 distant
`10⁸ mm` translations and post-origin rotations (`8.64 × 10⁻¹⁶` val,
`4.55 × 10⁻¹³` Jac), and 48/48 unseen `seed 162` 3D-posed multi-feature plates
(`≤ 8.19 × 10⁻¹²` OCCT, `5.49 × 10⁻⁹` FD at `h = 10⁻⁴`, `0.00` res) pass with
zero probes/fallbacks, explicit negative-control refusals and `0 B` A5 Rust
heap delta. `plate_inertia_pullback` remains explicitly refused on drilled
plates until `v1.163`.

##### Shared reverse pass for drilled-plate inertia

1. Extend `Capture::plate_inertia_pullback` (and Python
   `p.plate_inertia(t, shared_reverse=True)`) to certified drilled and
   vertically rounded plates (rectangular/rounded stocks, multi-bore through,
   blind and stepped coaxial cavities, bore rim fillets/chamfers, exterior
   edge blends, eight-segment perimeter cap chains, arbitrary 3D `Rotate` and
   `RotateAxis` poses, shared parameters and distant `10⁸ mm` `InertiaFrame`
   centering) in one O(nodes) reverse traversal with zero per-parameter columns,
   zero local probes and zero full fallbacks.
2. Differentiate the closed-form local centroidal inertia integrator backwards
   to its compact local geometric seeds (stock extents, vertical corner radius,
   per-bore placement/radius/z-limits, finish sizes and 3D rigid frame torque),
   then propagate cotangents in one reverse pass through the program DAG using
   the shared `Linearization` and rotation-transpose infrastructure.
3. Require exact transpose agreement (`plate_inertia_pullback(w)` vs
   `plate_inertia_jacobian()ᵀ w` within `10⁻¹²` relative) across all 18 feature
   matrix cases, 18 distant `10⁸ mm` cases, 48 `seed 162` plates and a fresh
   unseen `seed 163` cohort (including shared-parameter cancellation and
   parameter-scaling checks at `P = 8, 32, 128` via `architecture-trace` work
   counters proving O(1) graph traversal independent of `P`), while keeping
   inference captures and unsupported shapes explicitly refused.
4. Preserve all prior A6 slot/prism/drilled inertia checks, A5 single-threaded
   timing and `0 B` heap budgets, full Rust/Python/OCCT suites and IDR
   compatibility.

[Shared reverse pass for certified drilled-plate inertia
result](../benchmarks/drilled-inertia-reverse.md) at `074fdf57`
(`neon/solidgrad-goal`). All 18/18 feature-matrix plates (`≤ 1.59 × 10⁻¹⁵`
transpose, 18/18 PyTorch `gradcheck`), 18/18 distant `10⁸ mm` plates
(`1.32 × 10⁻¹⁵` transpose, `7.66 × 10⁻¹⁶` vs origin, exact `0.0` shift),
48/48 `seed 162` plates (`≤ 1.41 × 10⁻¹⁵`), and 48/48 unseen `seed 163`
coupled/`RotateAxis`/shared-shift/shared-rotation plates (`≤ 8.63 × 10⁻¹⁵`
transpose, `4.77 × 10⁻¹⁶` shared-shift cancellation, `2.94 × 10⁻⁸` directional
FD) pass with all 5 zero-load soundness controls refused, `17.9×` first /
`403.6×` repeat speedup at `P = 128` (`10` DAG visits, `0` repeat surface
comparisons, `2P + 1` scalar reverse steps), `79/79` A5 timing (`0.871`) and
`84/84` native Rust heap checks (`[0, 0] B`).

##### Distant tilted drilled-plate mesh closure

1. Reproduce the `273–891` open mesh edges observed on all 18 `10⁸ mm` tilted
   drilled and rounded plates from `v1.162` Part 2 (`post_origin_euler_1e8`,
   `post_origin_rotaxis_1e8`, `trailing_1e8`, plain & rounded, none/fillet/chamfer),
   where the B-rep topology is 100% closed (`half_edges` all twinned) yet
   `solidgrad-tessellate`'s fixed `10⁻⁸ mm` spatial weld threshold falls below
   `1 ULP ≈ 1.49 × 10⁻⁸ mm`.
2. Close adjacent face boundaries in `solidgrad-tessellate` using exact
   topological half-edge twin station matching (generalizing the `v1.158`
   shared-station mechanism beyond `split_arc_opening` without loosening spatial
   weld radii or merging distinct features), preserving local-frame sampling
   precision and frozen-plan vertex/normal correspondence.
3. Require **0 open edges** (watertight closed meshes), matching triangle counts
   and vertex/normal derivatives (`< 10⁻⁸` relative to origin controls) across
   all 18 distant `10⁸ mm` drilled plates and an unseen `seed 164` cohort of
   distant 3D-tilted drilled, rounded, stepped and blended plates, while
   preserving strict rejection of genuinely open B-reps, all prior A6 slot
   closure/layout/inertia checks, A5 single-threaded budgets and IDR
   compatibility.

The [distant drilled-plate mesh study](../benchmarks/drilled-distant-mesh.md)
verified all 54 multi-resolution `10⁸ mm` captures (`n = 24, 48, 128`), all 24
distant captures across all 12 families (`trailing_1e8` and `post_euler_1e8`),
and all 48 unseen `seed 164` (`10⁶–10⁸ mm`) 3D-tilted multi-feature plates with
**0** open edges, **0** flipped-winding edges, exact vertex/triangle/corner
parity, `≤ 7.52 × 10⁻¹⁰` signed volume error, `≤ 8.9 × 10⁻⁸` vertex and
`≤ 3.06 × 10⁻⁷` split-normal pullback error (`≤ 1.6 × 10⁻⁷` vs independent
origin FD, `0` local probes/fallbacks), `1.942 × 10⁻⁹ mm/deg` post-origin bore
chamfer angular velocity accuracy (1,000,000× reduction after fixing coaxial
`Cylinder ∩ Cone` `Carry` row gauge leakage), preserved open-shell/topology-change
refusals, `79/79` A5 timing (`worst budget fraction = 0.842`), and `0 B` native
Rust heap delta (`159` live / `126` peak, `work_diff = 0`).

##### Continuous inertia for revolved solids

1. Extend exact continuous volume, centroid, and centroidal inertia (plus
   forward `Dual<f64>` Jacobians and O(1) shared reverse `plate_inertia_pullback`
   with zero probes, zero fallbacks, and zero A5 heap delta) to intact full-turn
   revolved solids (cylinders, frusta, cones, spheres, tori, stepped shafts, and
   capped/open-wall revolved cups such as `IDR-CUP-001`-class vessels) under
   arbitrary 3D `Rotate` / `RotateAxis` poses, coupled smooth expressions, and
   distant `10⁸ mm` placements.
2. Verify against OpenCASCADE (`BRepGProp`) exact volume, centroid, and
   centroidal inertia tensors (`< 10⁻¹⁰` relative), independent central
   differences, PyTorch `gradcheck`, `P ∈ {8, 32, 128}` O(1) work traces,
   resolution invariance, inference refusal, and strict zero-load soundness
   refusals while preserving all A5 budgets, prior A6 checks, and IDR
   compatibility.

##### Tilted cylinder orientation

1. Reproduce [case 26](https://github.com/lassiiter/solidgrad-benchmarks/blob/144b528a0f759bcba9e084c5e09b2115db42bbea/results/architecture/a6-frame-ecd83056/signed-final.jsonl.gz) using
   [the signed volume driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/144b528a0f759bcba9e084c5e09b2115db42bbea/results/architecture/a6-frame-ecd83056/signed.py). Translate a radius
   3 mm, height 8 mm cylinder by (10⁸, −2 × 10⁸, 3 × 10⁸) mm,
   then rotate 73° around x. Reverse those transforms after import.
   OCCT accepts one solid yet reports approximately −226.195 mm³.
2. Compare the native cap and wall senses, edge directions, periodic
   trim and STEP shell with imported face orientations and signed
   volume before and after each inverse transform. Check seam and
   ordinary curve paths separately. Identify the first incorrect
   sign before changing precision or parameterization. Preserve
   physical placement. Absolute volume cannot detect this failure.
3. Require positive volume within 10⁻⁶ relative to 72π mm³ and
   center within 10⁻⁵ mm of (0, 0, 4) after undoing the pose, one
   valid solid and matching direct and captured exports. Replay
   all 40 cases including the two 31° guards. Probe neighboring
   angles and offsets, opposite signs and both transform orders.
   Record all failures. Keep the translated slot, short-face, A5,
   derivative, wider replay and IDR checks.

The [orientation study](../benchmarks/cylinder-orientation.md) at
`4b954a88` passed 436 posed exports and 108 boundary checks after
undoing the pose. Keep these as controls. World-space volume
magnitude remains outside tolerance on five inputs. Retain all
12 [measurement-frame discrepancies](https://github.com/lassiiter/solidgrad-benchmarks/blob/2f1b27ca259a3a44a5b139ac459a91bea53ca6af/results/architecture/a6-tilt-4b954a88/integrate.jsonl.gz)
and compare the signed volume in each frame independently.

##### Signed mesh volume

Use the [chord study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/wall-crossings.md#chord-error)
to distinguish the signed triangle volume from the solid
integral. Check both radius and center rates. Keep the 1%
radius slope gate for the mesh, including small overlaps.
Retain all 90 resolution probes and all three difference
steps. Inspect why grid refinement depends on winding.
Never substitute a different derivative for the derivative
of a mesh objective.

For a separate continuous objective, first target verified
through cuts with one planar stock and a trimmed circular
opening. Require relative volume error below 10⁻⁶, centroid
error below 10⁻⁵ mm and gradient error below 10⁻⁶ normalized
by max(1, absolute reference). Compare both windings at
positive clearance and across the 11 supported crossings.
Require native forward and transpose derivatives, independent
solid checks, support for pose and edited parameters and
an explicit refusal on unsupported or singular configurations.
Retain the previous continuous plate tests. Establish adjacent
shapes, performance and limitations before claiming wider
coverage.

#### Stock trim closure

Preserve the [91 supported cuts](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/trimmed-moments.md),
including all 182 STEP files, the independent solid and
eight-parameter checks, all three fresh steps, the 220 controls
and the six negative cases. Extend the same continuous gates
to all seven [valid but refused openings](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/trimmed-moments.md#coverage).
Require closed oriented meshes and paired boundary edges,
one valid solid on both STEP paths, relative volume error
below 10⁻⁶ and centroid distance below 10⁻⁵ mm. Require both
radius and center motion on the stock wall, verified on fresh
rebuilds that stay within each smooth region. Track changes
in sampling separately. Keep raw differences and both
extrapolations, including the six misses at the finest step.
Continue to reject singular or genuinely open results.

Probe adjacent overlap depths, angles, sizes and sketch
windings. Time both passing and repaired cases. Investigate
median capture slowdowns over 10% on unchanged cases. Preserve
the mesh slope, intersection export and slot targets above.
Keep the slot reserve separate from development.

#### Partial gaps at cut endpoints

Keep the [recovered cuts](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/stock-trim.md) and the
160 accepted continuous Jacobians, with scaled error below
10⁻⁶ against the high-precision reference. Preserve all 320
associated STEP reimports and 30 other Boolean programs.
Keep all five motion steps and report raw misses separately.
Require the 84 extra overlaps to close in both windings or
fail explicitly before exposing an open mesh. For geometry
coverage require all 84 to pass. Recover the nine open
nonsingular cases first. Require rejection of all six exact
tangencies with nonmanifold contact. Test near the threshold
where the chord itself starts crossing the stock wall, and
check static geometry, cap agreement and both derivatives
under scaling. Keep the stock trim limits and cost checks
above. Retain the previous near-wall and slot studies.

#### Chord endpoint contact

In [the 54-case transition study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/partial-gaps.md#when-the-chord-endpoint-reaches-the-wall)
require all 54 cuts to produce one closed oriented solid.
Repair the three open meshes and six negative STEP volumes
first. Refuse unsafe results while unsupported. Compare both
cap loops and endpoints against the analytical section. Check
each STEP path for validity, solid count, positive signed
volume within 10⁻⁶ relative error and centroid distance under
10⁻⁵ mm. Preserve all 39 successful mesh outcomes and 34
continuous checks. Require all 48 smooth cases to meet the
same motion and derivative criteria. At exact contact evaluate
one-sided behavior and distinguish topology changes from
a smooth local derivative. Probe additional rotations,
translations and scales. Preserve 169 continuous Jacobians
and 338 STEP imports in the previous two studies. Keep the
13 remaining overlap refusals, mesh bias, other Boolean
targets and reserve policy visible until resolved.

#### Motion near the chord

Keep the [46 exact contacts](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/chord-endpoint.md#coverage),
including both windings and all signed STEP checks. Preserve
the 175 continuous Jacobians and 350 associated STEP imports.
Track both endpoints on both caps to within 10⁻⁸ mm. Use the
[48 smooth cases](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/chord-endpoint.md#remaining-motion-failures)
to test both radius and center motion. Require native forward
and reverse errors below 10⁻⁷, fresh and frozen differences
below 10⁻⁶ at all three recorded steps, and fresh continuous
volume differences below 10⁻⁶. Scale errors by the greater
of one and the absolute reference. Start from the two wrong
rates at scale 0.5. Recover all nine velocity refusals and
nine capture refusals. Require all 120 additional cuts to
pass the geometric and continuous checks and extend the
motion check to the 80 with nonzero offsets. Report layout
changes separately. Check one-sided limits at exact contact.
Preserve prior gap, tangent, mesh slope and cost controls.

#### Nearby surface constraints

Preserve the [173 smooth passes](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/chord-motion.md#motion-checks)
and recover all 13 velocity refusals and 14 build refusals.
Use the prior motion thresholds and require all 200 to
pass. First address the four velocity failures in the
72 new cuts. Check true incidence at the chord, circle
and wall, including both caps and both windings. Preserve
all 296 fresh and frozen normal checks. Require all 74
weighted normal derivatives to pass. Add nearby cases that
straddle the incidence tolerance and reject ambiguous
matches. Preserve the 46 exact contacts and report the 60
failed one-sided edits. Require the same STEP thresholds
on all new cuts. Recover both exports on rows 6, 7, 8 and
10 in [the cap study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/chord-motion.md#short-spans-in-step),
checking both the cap areas and boundary types. Retain all
previous controls, performance thresholds and reserve policy.

#### Three-point welds

Use the [296 smooth cuts](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/corner-incidence.md#sweep-across-the-incidence-tolerance).
Preserve all 262 native derivatives and 255 complete passes.
Require all 296 to pass the preceding motion and STEP limits.
First restore both cap endpoints within 10⁻⁸ mm on the
15 new cuts with a [misplaced upper vertex](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/corner-incidence.md#where-geometry-still-fails).
Check both windings, additional scales and neighboring offsets.
Require correct solid moments and slopes, both directions of
vertex motion and stable frozen matches. Test the 170 normal
probes, retaining all usable fresh and frozen comparisons
and recovering the 15 missing reverse derivatives. Keep
explicit failures for unsafe trims. Preserve all 70 exact
contact refusals for the mesh derivative, both one-sided
studies, the 175 full Jacobians and previous cost checks.
Retain the 14 build failures, five earlier velocity failures,
seven incomplete layout comparisons and all 12 STEP misses
as separate targets until resolved.

#### Unedited cap replay

Use the [448 valid captures](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/weld-corners.md#unedited-replay).
At the original parameters require all positions and all split
normals to match within 10⁻⁸ in Euclidean norm (mm for positions).
Recover the eight failures at −33°, including the 96 edits
with stable layout and all 32 frozen normal probes. Add nearby
angles, scales and short edges in both windings. Retain prior
rejections of ambiguous vertices, disconnected supports and
changes of edge connectivity. Preserve the 375 native and 349
complete passes and aim for all 392 smooth cuts under the
existing thresholds. Keep the 266 normal pullbacks, 70
contact safeguards, all verified solid Jacobians, STEP checks
and paired cost measurements. Track the four station volume
misses and three earlier motion refusals separately.

#### Small cylindrical fans

On the [114 affected programs](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cap-replay.md#moving-the-center-of-a-triangle-fan)
require the center to follow the projected boundary mean
when the fan covers a cylindrical strip with a regular rim.
Test positions and split normals against the f64 construction
within 10⁻⁸, native velocities and weighted pullbacks within
10⁻⁷, frozen and fresh central differences within 10⁻⁶
at steps k times 10⁻⁶, 5 × 10⁻⁷ and 2.5 × 10⁻⁷ mm, with
k the scale factor. Check second derivatives on smooth
examples. Report changing layouts separately. Add neighboring
angles near the fan threshold, both windings, varied scale,
pose and trims. Reject unsupported motion explicitly.
Preserve the 67 passing whole meshes, all 544 unedited
captures, 449 complete endpoint comparisons, 362 planar
normal pullbacks, prior exact contacts, STEP and cost checks.
Require all 192 whole meshes and all 488 smooth endpoints
to pass before declaring these groups complete.

#### Circular trim fidelity

Preserve the [277 passing whole meshes](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cylinder-fans.md)
and all 640 unedited captures. Require valid single solids,
relative volume error below 10⁻⁶ and centroid error below
10⁻⁵ mm on both STEP paths for all 640. On circular edges
shared by a cap and a perpendicular cylindrical wall,
require the correct circle, endpoints and sweep even for
one to three short edges. Check both ends of the 32 small
[cutoff parts](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cylinder-fans.md#short-arcs-in-step)
and the six [station cases](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/chord-motion.md#short-spans-in-step).
Include straight segments on purpose, sparse polygons,
reversed trims and independently generated nearby scales.
Do not infer curvature from two endpoints or a small
residual alone. Preserve the prior contacts, full moment
Jacobians, derivative and cost checks.

#### Lower arc at a stock opening

On the [24 negative offsets](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/short-rims.md#where-the-arc-is-already-missing)
keep both distinct endpoints of the second arc at both
heights. Require a valid closed solid for both windings,
distinct indices, endpoint and arc length errors below
10⁻⁸ mm against the analytical construction, and circular
trims on both STEP paths. Check all 24 continuous volume
gradients, both endpoint velocities and weighted pullbacks
within 10⁻⁷ scaled error. Test same-plan and fresh central
differences at three steps within 10⁻⁶ on smooth edits.
Report every layout change. Sweep into exact contact, with
nearby randomized scales, angles and offsets. Preserve the
70 exact-contact refusals, 640 previous STEP and replay
passes, full moment and mesh results, the 86 split rim
checks and straight polygon controls. Record the cost of
any new construction or repair.

[Round 114](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/lower-arcs.md) passes all 24 original
and 32 randomized gaps in this family. The full sweep has
651/654 successful captures and 463/488 passing smooth edits.

#### Crossings on different sketch arcs

Recover [extra rows 21, 27 and 87](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/lower-arcs.md#broader-checks-and-open-issues)
without losing the 651 accepted solids. Require 654/654 closed,
oriented meshes and single valid STEP solids through both paths
with relative volume error below 10⁻⁶ and centroid distance below
10⁻⁵ mm. Compare trim endpoints, lengths and contiguous circular
coverage within 10⁻⁸ mm on both caps. Sweep the sketch junction
across the stock side at multiple scales and both windings.
Include new randomized inputs. Check that removing the original
junction does not swap support ownership or lose analytic seeding.
At smooth inputs require scaled error under 10⁻⁷ for analytic endpoint
rates and volume gradients, under 10⁻⁶ for same-plan and fresh
differences at three probe sizes. Report any changed mesh layout
and any rejected topology transition. Preserve the 70 contact
safeguards, 182 full Jacobians, 56 eight-parameter checks and 277
stable whole meshes. Compare runtime and ordinary mesh closure.

[Round 115](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/arc-partitions.md) passes all 654 captures,
both STEP paths and 840 one-sided contact edits. It also passes
1,248 small edits on 104 smooth cases including four- and five-arc
profiles. The six exact partition inputs retain 26 signature
changes and four additional layout changes across 72 edits.

#### When the chord crosses the stock wall

Start with the [22 positive offsets](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/arc-partitions.md#remaining-layout-changes)
where the diameter crosses the wall. Recover 488/488 smooth
endpoint comparisons, including all three step sizes in both
directions for radius and center, and all 288 whole-mesh cases.
Require unchanged layout for smooth probes, fresh and frozen
position differences below 10⁻⁶ scaled error and endpoint
velocities and weighted pullbacks below 10⁻⁷. Probe the
chord-wall and circle-wall crossings separately. Check split
normals, cap loops and the entire mesh, including the ordinary
f32 export. Require unedited replay error below 10⁻⁸ mm.
Sweep scale, offset and rotation in both windings including
randomized cases. Verify rejection at genuine transitions.
Preserve all 654 base builds and both STEP paths with relative
volume error below 10⁻⁶ and centroid distance below 10⁻⁵ mm,
the 70 exact chord safeguards and 840 one-sided fresh edits,
182 moment Jacobians and the two preceding arc studies.
Record runtime and memory alongside geometry and motion.

[Round 116](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/chord-wall.md) passes all 488 smooth
endpoint comparisons, 288 whole meshes and both export paths
on all 654 base cases. The 70 contact safeguards remain active.
All 560 parameter columns in 70 new and repeated probes pass.

#### Near-tangent circular stock openings

Recover [six transverse cuts](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/chord-wall.md#near-tangent-failures)
at 5 × 10⁻⁷ mm penetration. Require all 84 overlaps in the
extended sweep and all 188 supported moment inputs out of
200 to pass. Require 48/48 positive penetrations in the
[clearance sweep](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/chord-wall/after/tangent.json.gz)
and preserve all six tangent refusals in that sweep. Keep the eight exact tangencies and four
insufficient-depth controls as explicit refusals. Preserve
the previous 182 Jacobians and both STEP paths. Check full
eight-parameter analytical motion and weighted reverse
derivatives against high-precision section integrals with
scaled error below 10⁻⁶. Use perturbations smaller than the
available clearance for smooth comparisons. Report cancellation
and step convergence. Require no silent reuse through contact.

On both caps check end positions within 10⁻⁸ mm, directed edge
pairs and positive volume. Compare direct and retained STEP
against an independently constructed single valid OCCT solid
and analytical volume within 10⁻⁶ relative error and centroid
distance below 10⁻⁵ mm. Separate reference failures. Sweep
both windings, scale, rotation and penetration above and below
the current cutoff including randomized inputs. Compare native
position and normal motion with analytical and fresh and
frozen differences, tracking layout changes separately.
Preserve the 654 base, 488 smooth, 288 whole-mesh and 70
exact contact checks. Measure CPU time and peak memory.
Keep the separate mesh volume slope, slot, intersection and
general curved Boolean targets open.

[Round 117](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/shallow-openings.md) passes all 84
overlaps in the extended study, all 188 supported moment
Jacobians and all 48 penetrations in the clearance sweep.
On the 80-case study including random placements, both
STEP paths pass and all 1,280 small edits keep layout.
The two smallest-step normal misses remain recorded.

#### Thin stock between a circular cut and the exterior

Start with the [80 matched inward edits](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/shallow-openings.md#earlier-studies-and-remaining-failures).
Require 80 closed oriented meshes, including the 28 open
results and one refusal, with no triangle bridging the gap.
An unsafe case must refuse before exposing an invalid mesh.
Check both windings and distinguish a fresh dimensional edit
from recreating the placed program. Require all 80 placed
moment Jacobians and weighted reverse products within 10⁻⁶
scaled error against high precision. Check both STEP paths
for one valid solid, volume within 10⁻⁶ relative error and
centroid within 10⁻⁵ mm of an independent reference. Verify
that the inner wire survives on both caps. Preserve the 65
passing STEP pairs and all 51 closed meshes. The 14 valid
STEP pairs with open meshes require independent inspection.

Probe both sides of tangency, scales, randomized placements,
nearby sketch junctions and absolute translation. Compare
endpoint velocities and split normals against analytical
motion within 10⁻⁷ scaled error and fresh and frozen differences
within 10⁻⁶ over a step sweep. Report layout changes and all
misses. Keep the 80 transverse cuts, 188 Jacobians, 654 chord
cases and the exact contact safeguards. Measure runtime and
memory. Keep the held-out seed sealed.

[Round 118](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/thin-stock.md) closes all 80 double-precision
meshes, recovers 15 STEP pairs and 31 placed moment Jacobians and
passes all 640 whole-mesh columns. Across 142 enclosed cuts, 28
of 3,408 signed edits change layout near sketch junctions. All
1,704 frozen pairs pass. The 30 mirrored junction openings still
refuse fresh construction.

#### Precision loss on thin walls

Start with the [142 enclosed cuts](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/thin-stock.md#precision-limits).
Keep all 98 usable float32 meshes. For the 44 collapsed gaps, require
a faithful representation or explicit diagnostic before exposing
unusable geometry. Report usable, refused and silently invalid
outputs separately. A refusal counts against coverage. Preserve
the requested coordinates and model units. Do not widen the gap
or discard a triangle to hide the collapse. Test both the Python
differentiable API and Rust display path, including mixed input
and mesh dtypes, frozen replay and any available export paths.
Require positive clearance, positive triangle areas, paired
directed edges and consistent orientation on returned meshes.
Check positions against correctly rounded double precision,
and verify derivatives on regular inputs. Preserve the high
precision path, both STEP exports and the 80 transverse cases.

Vary translation and wall distance independently, including
negative coordinates, offsets close to a power of two, both
windings and reordered axes. Record false alarms, latency and
peak memory on unaffected geometry. Probe neighboring ordinary
parts as controls. For the [30 mirrored openings](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/thin-stock.md#neighboring-cases),
separately recover valid double-precision solids wherever two
transverse crossings are well separated from the sketch junction.
Check signed separation along the arc and preserve true contact
refusals. Keep the development and held-out sets separate.

[Round 119](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/mesh-precision.md) keeps the 98 usable
float32 outputs and detects all 44 collapses. On the expanded
366-part screen there are 278 usable results and 88 refusals
with double parameters. The checked Rust APIs also catch
eight oblique inversions. The infallible Rust APIs warn and
can still return the original invalid triangles. The 30
mirrored junction cuts remain open.

#### Explicit local mesh coordinates

Reproduce the [coordinate-frame experiment](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/mesh-precision.md#coordinate-frames)
through an opt-in differentiable interface. Keep world output
as the default. Use a declared, fixed right-handed orthonormal
frame in double precision, including its origin and units.
Require unambiguous recovery of world pose and matching positions,
split normals, winding, indices, face IDs and topology metadata.
Retain the original capture for world-space queries, edits and STEP.
Reject invalid, non-finite, reflected or ambiguous frames before use.

On the 238 enclosed cuts, match the correctly rounded local
coordinates, recover positive oriented meshes and preserve the
clearance to 10⁻⁶ relative error and world placement to 3 × 10⁻⁶ mm
using the specified wall frames. Keep all 80 double-input transverse
outputs and the ordinary controls. Verify both forward paths,
capture reuse, edited frozen replay and reverse transport for
positions and normals against independent rigid transforms.
Use 10⁻⁷ scaled derivative error against native double motion
with the same cotangents and 10⁻⁶ against well-resolved double
finite differences. Report all quantization and correspondence
misses separately. Measure overhead and memory. Test adjacent
wall angles, random placements, unsuitable frames and changes
of clearance that require a refusal. Keep moving-frame derivatives
and automated frame selection separate. Preserve the STEP, STL
and contact controls and keep held-out inputs sealed.

[Round 120](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/local-mesh.md) passes the fixed-frame base
checks on all 414 parts. The largest relative wall gap error is
2.78 × 10⁻⁷. All 3,660 edited meshes build. Forty frozen edits
refuse and 30 fresh layouts change. Keep these counts separate
from the derivative comparisons. Wider double probes resolve
the aligned clearance checks. Float32 differences remain unreliable.

#### Shallow crossings near sketch junctions

Mirror the last 30 [thin stock inputs](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/thin-stock/after/thin.json.gz)
across zero clearance by negating the gap. Keep both windings,
all three scales and five angles. Distinguish the separation
along the arc from the radial gap to the stock. Require 30 valid
closed outward meshes, replay at the base, continuous integrals
and both STEP routes. Check intersection endpoints to 10⁻⁸ mm,
native velocities and weighted pullbacks to 10⁻⁷ scaled error
against independent high-precision geometry and to 10⁻⁶ against
resolved fresh and frozen differences on matching layouts.
Require one valid solid on OpenCASCADE reimport with relative
volume error below 10⁻⁶ and centroid error below 10⁻⁵ mm.
Report reindexing, singularities and unsupported columns separately.

Preserve all six tangency refusals, exact sketch contacts and
rejection of topology-changing reuse. Retain the earlier 654
base cases, 188 supported moment Jacobians, 80 transverse cuts
and 286 enclosed cases including the 48 new placements. Probe
both sides of any new decision boundary. Keep the slot reserve separate from development.

[Round 121](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/junction-crossings.md) recovers all 30 mirrored
cuts and 32 randomized cuts. All 124 STEP reimports pass. The 240
whole-mesh columns pass in both modes with the smaller tilt probe.
Ten larger probes exceed the node correspondence limit. The
remaining near-junction boundary cases are tracked below.

#### Short retained arcs at shallow openings

Use the [boundary sweep](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/junction-crossings/after/boundary.json.gz).
At both ends of the notch, require the 24 internal stations **on
the retained side** at 1.01 nm and 5 nm along the arc to
build and preserve the short rail. Require one valid solid, closed
oriented meshes, correct cylinder face count and connected trim
intervals, stable replay and direct and retained STEP. Require the
same geometric, integral and derivative bounds as the preceding
milestone. Verify the surviving station and the wall intersection
separately. Check both split normals and compare the motion of
the short strip to its endpoints. Test multiple segment counts,
both sides of the threshold, random placements and rotations.
Preserve all 24 discarded-side successes, refuse ambiguous
contacts within the weld margin and reject cross-partition
replay. Rerun the previous development controls. Keep the slot reserve separate from development.

[Round 122](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/retained-junctions.md) restores all 24 short
rails and 24 randomized cuts. All 144 mesh evaluations and
288 resolved derivative columns per mode pass. All 96 imported
solids meet validity, trim position and mass checks. The
independent reader changes one tiny circular edge to a line
on every solid. Keep curve identity open.

#### Preserving circular edges on STEP import

Use the [short-rail STEP study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/retained-junctions.md#step-curve-identity)
as the baseline. Require six circular edges per part on both
direct and retained import for the 48 parts. Check both
orientations, closure, interval coverage and the original
1e-8 mm trim tolerance, including the axial endpoint heights.
Keep native and imported curve checks separate. Locate the
change during transfer or healing. Measure angular and length
thresholds on both sides. Test explicit surface parameter curves
if warranted. Preserve both adjacent planar and cylindrical
surfaces and use the same default independent reader. Recheck
the 654 earlier cuts and 62 discarded-junction cases. Keep
development experiments separate from independent evaluations.
Seed 973417 was opened in [Round 128](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cap-indexing.md#reserved-slot-programs)
and is now regression data.

[Round 123](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/step-transfer.md) preserves all six circles
on all 96 original imports. [Round 129](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-clearance.md#boundary-and-regression-checks)
still found 36 shifted vertices and 18 paired failures.
[Round 130](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/step-notches.md) brings all 232 single
openings within 10⁻⁸ mm on curve endpoints and shared vertices.
Preserve all eight circles on the original 24 pairs and the
additional 64 placements on both export paths. Keep the analytic
plane and cylinder classifications, reciprocal edge use, measured
support residuals below declared uncertainty, vertex and interval
errors below 10⁻⁸ mm, relative volume error below 10⁻⁶ and
centroid error below 10⁻⁵ mm. Keep diagnostic repair switches
out of acceptance. Wider coordinate ranges, multi-body files,
other readers and general trims remain open.

#### Mesh gradients at shallow openings

Use the [90 resolution probes](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/step-transfer.md#mesh-volume-gradients)
for five overlaps, two windings and nine segment requests.
Require closed oriented meshes and signed volume derivatives
within 1% of the solid for both radius and center translation
on all 90. Require zero sign errors. Current counts are 58
and 18 within tolerance, with 40 wrong translation signs.
Keep the same objective in the forward and backward passes.
Measure chord bias and compare mesh velocities, normals and
volume derivatives with fresh and frozen differences at three
steps. Track layout changes and refusals separately. Recheck
small gaps, tangencies, neighboring placements, both directions
of sketch traversal, prior continuous moment and STEP results.
Report actual station counts, vertex cost, runtime and memory.
Keep the slot reserve separate from development.

[Round 124](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/mesh-slopes.md) meets both slope gates
on 90/90 inputs with no wrong signs. All 540 derivative
checks per mode agree with measured mesh motion at 10⁻⁴.
Median vertex count rose from 417 to 561. Preserve these
results and track the two new requests for recapture on the
256 randomized edits.

#### Volume gradients on narrow cylinder strips

Keep all [184 extended cases](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/mesh-slopes.md#generalization-and-remaining-errors).
Among the 38 cases with a one-interval crossing strip, 0/38
translation and 12/38 radius slopes meet 1%. There are 26
incorrect translation signs. Require both slopes within 1%
on all 184, no incorrect signs, closed oriented meshes and
valid fresh edits. Account for the projected fan center when
checking chord volume. Include single-interval and subdivided
fans, the π/16 transition, short sketch junctions, rotations,
nearby overlaps, both windings and chord crossings. Explicitly
test for stale sampling after crossing a bin boundary. Preserve
the 90 original results, 288 whole-mesh checks and historical
STEP and moment controls. Track additional recaptures and
cost separately. Keep the held-out evaluation sealed.

[Round 125](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/short-strip-slopes.md) restores all 38
misses. Both slopes pass on 184/184, the original 90 requests
and 80 further development cuts. Preserve the 48 boundary
edits and the larger-step derivative misses. Six boundary
probes beyond the shallow domain still miss translation.

#### Error from sampling deeper cuts

On the [360-case depth sweep](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/short-strip-slopes.md#depth-sweep)
all 360 radius derivatives and 304 translation derivatives
are within 1%. The worst translation error is 11.92%. Require
both slopes within 1% for every case, including the six misses
on the shallow boundary. Keep all signs, placements and winding
variants. Check several resolutions and both sides of any new
sampling transition. Use the measured chord and fan errors to
predict when refinement is needed. Preserve resolved tiny
junctions, 288 whole-mesh controls, 654 captures and 188 moment
Jacobians. Verify solid and mesh derivatives independently and
keep the timing and memory comparison. Continue tracking the
cost of increased sampling on the 90 original cases.
Keep the held-out evaluation sealed.

The [depth study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/depth-slopes.md) now meets this gate.
Keep all 480 fixed-split and 420 variable-split cases within
1% for both derivatives, all 96 boundary results and the
three-step motion comparisons. Use the same STEP and moment
thresholds, signed edits and timing controls.

#### Rigid motion of obround slots

The [round 126 controls](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/depth-slopes.md#regression-checks-and-priorities)
reproduce the 85/160 pairs and 13 angular volume misses. First
resolve the 12 angle and mixed errors on cuts 9, 12 and 13.
Require maximum error below 10⁻⁶ for each measured derivative,
both step sizes and both signs. Track each of the 75 indexing
failures separately. A missing fresh comparison still fails a
pair. Preserve the 85 passing pairs, eight junctions per program,
all 160 STEP imports and every previously passing angular
volume check. Require absolute rotation and shift slopes below
10⁻⁷ for the final pose gate. Check position, normal and
adjoint errors, direct and frozen differences, runtime and
memory. Keep all 16 programs on native seeds and the held-out
seed closed until the [full gate](#native-motion-of-line-and-arc-extrusions)
passes.

The [tangent profile construction](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-replay.md)
now passes all 12 measured derivative comparisons and all
80 rotation and shift slopes. Both the native and numerical
seed paths agree with all 64 one-sided angle probes. Preserve
these checks, 24 tilt probes, 40 fine radius results and
16 recapture decisions. Eight near-wall derivatives are still
refused below a clearance of 10⁻⁶ mm.

#### Planar cap indexing under edits

The [signed triangle inventory](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-replay.md#remaining-cap-changes)
finds 100 standalone and 32 cut edits changing connectivity.
Every removed triangle is on a cap. Require stable triangulation
for each of the 59 failing tool pairs, then the 16 cut pairs.
Keep both fresh index arrays, corner normals, every derivative
and orientation gate. Preserve vertex correspondence. Avoid new
skinny or invalid triangles and measure minimum area, runtime
and memory. A matched position alone cannot count as a passing
comparison. Keep the 204/240 passing rounded rectangle pairs
and restore the remaining 36. Check nearby angles and scale
changes, both profile subdivisions, the two-step signed edits,
display precision and STEP. Recheck the [depth gate](#error-from-sampling-deeper-cuts)
and the [native slot gate](#native-motion-of-line-and-arc-extrusions)
before opening the reserve.

The [cap indexing study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cap-indexing.md) passes
160/160 four-variable and 96/96 two-variable slot pairs plus
240/240 rounded profile pairs. Keep these and the f32 and f64
quality records. Across the newly measured support switch,
36/384 additional signed angle edits still change connectivity.
Any future change must preserve the stable pairs. Compare the
same layout tests and quality metrics at both resolutions.
Seed 973417 was opened after these development gates passed.
The 16 reserved slots passed all 160 pairs and 160 STEP imports.
They now serve as regression cases. Keep the broader independent
evaluation separate.

#### Slot clearance at a lateral wall

Start with the [16 clearance records](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/cap-indexing/after/clearance.json.gz).
For through slots with nominal span 6 mm and angle zero, set
u = 7 − r − g in mm. Use both splits and radii 1 and 2 mm.
At baseline, all eight gradients at g = 0.5 or 0.8 × 10⁻⁶ mm were refused.
At 1.2 and 1.5 × 10⁻⁶ mm they pass. Distinguish the signed
gap in the exact solid from mesh rounding and the clearance
test in the construction. Do not merge a positive gap into
contact or infer a derivative through tangency.

1. Trace both adjacent surfaces and generator identities at
   the closest point. Require all 16 positive gaps to preserve
   the enclosed topology, orientations, double precision gap,
   correct plane and cylinder trims, native seeding, the slot
   volume and derivative gates and both STEP paths. Measure
   display precision separately. Require a clear diagnostic
   where f32 cannot resolve a gap.
2. Check fresh and frozen mesh and normal indexing for both
   signs of 5% and 2.5% gap changes through u and r. Compare
   analytical velocities at endpoints and adjacent samples
   using the original 10⁻⁶ limit. Report cancellation on the
   smaller steps. Check the other two coordinates and mixed
   directions without crossing contact. Revisit the 16 old
   edits across the numerical threshold. Require agreement
   when the plans match and explicit rejection where a new
   plan is necessary.
3. Include the closest resolvable offsets around each threshold,
   displaced and rotated variants, true contact, crossings and
   a second scale. Keep stale replay and derivative checks on
   both sides. Confirm the chosen construction guard against
   roundoff and modeling tolerances. Preserve the earlier
   depth, tilt and polygon tests and compare time and memory.
   Record every refusal.

[Round 129](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-clearance.md) restores all eight gradients.
Retain the 16 base cases, 160 derivative pairs, 48 signed edits,
32 STEP imports and separate display checks. Of 132 additional
boundary probes, 72 accept and 60 refuse. Keep explicit errors
at contact and around the tangency exclusion. The 36 earlier
layout switches around the cap support rule remain open.

### Polygon extrusion and cap closure

Use the [24 development programs](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/polygon-extrusion-baseline.md)
and the [generator](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_polygon_extrusion.py).
The initial failure was open mesh edges at the two aligned holes.
Separate three gates so a repair can be verified independently.

1. **Closure.** Require all 24 bases and all 1,032 edited fresh
   meshes and replays to be closed with unique opposite edge
   incidence, positive signed volume and positive corner normal
   agreement. Preserve the boundary stations on each hole. Check
   the ordinary f32 path independently, including vertex reuse
   along cap and wall seams. For 48 original and edited STEP files
   require one valid solid, correct wire counts, relative volume
   error below 1e-6 and centroid error below 1e-5 mm. Add controls
   with staggered edges, more than two holes, rigid transforms and
   scale changes. Preserve all prior mesh passes.
2. **Correspondence.** Require all 1,032 signed edits to retain
   signature and mesh layout with position and normal replay
   errors below 1e-7. Compare ±1e-5 and ±5e-6 in parameter units
   along all 258 directions. Check normal and position projections
   and forward position velocities against both fresh and frozen
   central differences, absolute discrepancies below 1e-6. Keep
   the 3,216 narrow-web edits visible and retain the two-hole
   layout guard tests. Diagnose any remaining planar switches.
3. **Analytical motion.** For line profiles require zero local
   probes and full fallback parameters. At probe settings 1e-4,
   1e-6 and 1e-8 compare volume and each gradient component with
   the independent prism integral to absolute error below 1e-6.
   Check mixed directions and adjoint consistency in addition
   to the per-parameter tests. Include reversed windings,
   negative depths, editable frames, hole motion and oblique
   directions. Keep arc panels and other unsupported cases
   explicit. Preserve the public feature screen and both suites.

The original protocol reserved seed 921463 to repeat the
24-program test with its randomized dimensions, sketch tilts,
translations and rotations. Report all gate counts separately.
Time capture, replay, forward and reverse on matching programs,
using three processes with one initial and five warm calls per
stage. Include peak RSS and investigate changes above 10%.

[Round 30](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/polygon-caps.md) passes the closure and
correspondence gates on both sets. Treat seed 921463 as regression
data. Keep all 48 programs, both signed step sizes, the 648 scaled
controls, the 13 modeled features, 39 feature probes and previous
opening reports. Measure split normals independently of positions
using [the prism corner check](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_prism_directions.py).
Require maximum corner and split normal error below 1e-9 in the base
configuration, directional velocity and separate position and normal
pullback errors below 1e-6 at each probe setting, position adjoint
error below 1e-9 and zero local probes and full fallback parameters
for the 48 line programs. Preserve derivatives of holes and all
current analytical paths on the public feature screen. Check explicit
line segments as well as point lists, and the fallback behavior for
arcs. Include rejected inputs and incompatible capture reuse.

For independent confirmation after committing a derivative candidate,
use seed 134259 for a further 24 programs and the same distributions
and gates. Add all 1,032 signed edits and two STEP imports per
program. Compare runtime on identical inputs with the cap checkpoint.
For the public one-parameter L section require the known volume
derivative 612 mm² within 1e-6 without probes at all three settings.

[Round 31](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/prism-motion.md) passes these gates on all
three cohorts. Seed 134259 is now regression data. Arc profiles,
extrusions without retained build history and weakly constrained
corner motion need separate treatment.

### Sliding sketch vertices

A corner may move along a straight wall even when all supporting
planes stay fixed. Nearly parallel walls can also lose a direction
in the intersection solve. Validate the motion of the actual sketch
point independently of the incident planes and the adjoint.

- Require all 11 [offsets](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/prism-motion/slide.json) and
  72 [variants](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/prism-motion/stations.json) to retain the
  same mesh layout under both signs of 1e-5 and 5e-6 mm. Check
  position velocity and projected reverse error below 1e-6
  against the explicit moving station and both fresh and frozen
  differences. Require projected split normal discrepancies below
  1e-6 and forward/reverse position agreement below 1e-9. Keep
  zero probes and zero full fallbacks for retained line captures.
- Test a changing extrusion vector, translated or tilted sketch,
  independently moving neighboring stations, negative depth and
  an interior loop. Check both endpoints of the ruling separately.
  Preserve fully constrained corners, dependent-row consistency
  checks and the semantics of curved trims and Boolean outputs.
  Document any limits on transformed or rebuilt solids, missing
  provenance, second derivatives and unsupported captures.
- Before a candidate commit keep seed 683729 unused. For independent
  confirmation sample 24 additional profiles with rotations,
  signed offsets around zero and a mix of outer and inner stations.
  Compare against the same explicit motion and layout gates.
  Keep the 72 original line programs and scaled controls as
  regressions, including STEP, timing, probes and both CPU suites.

[Round 32](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/prism-stations.md) passes all original offsets,
profiles and both new samples. Seed 683729 exposed a layout
failure after the derivative change. Keep the successful repair
on this sample and on seed 462113, reserved before the cap edit,
as regression data. Require all 600 display and legacy mesh checks
on the 120 variants, stable indices on edits and both endpoints
on the 16 changing-frame cases. Preserve the rejection of
inconsistent origin and plane seeds. This result covers direct
line extrusions. Material correspondence after trimming, splits
and Boolean combinations remains open.

### Diagonal bore separation

Use [the angle sweep](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/two-bores/angles.json) to resolve all
eight refusals while retaining the 34 successes. With the two
centers separated by a Euclidean distance greater than the sum of
radii plus the certification margin, overlapping bounding rectangles
alone must not trigger refusal in this tested domain. Require a valid
STEP solid and closed, oriented meshes at both resolutions on all 42.
Keep near-contact, touching, overlapping and submargin cases separate.
Do not remove a conservative guard without certifying that every
downstream representation can handle the new layout.

Freeze the executable generator before kernel changes. For the
independent set, reserve seed 864259 until the candidate commit.
Use 16 stocks, both orders and the same height, lifts, translation-free
pose, tolerances and performance measurements as the two-bore study.
Draw the midpoint uniformly within ±0.5 mm on each axis of (6, 5),
each radius independently in [1.05, 1.5] mm and the physical gap in
[0.25, 0.55] mm. Set the center distance to the sum of the radii plus
that gap. Draw the center-line angle uniformly in [40°, 50°] and
alternate the sign to exercise both diagonals. Every pair then has
overlapping projections along both stock axes. Enlarge the second
radius by 0.2 mm for the edited STEP comparison.

Require all 32 ordered evaluations to meet the [two-bore gates](#two-circular-openings)
including native motion, the 1% shape gradient limit, fresh and
frozen comparisons, both periodic seams and positive triangle
orientation. Test symmetric layouts at 45° and both signs of small
changes to the center line. Check replay across the old projected
clearance boundary. Preserve the published square, mixed and
two-bore studies, the 120 rotated meshes, 49 historical reports
and full Rust and Python suites.

### Correspondence at small feature separations

Use [the unequal-radius motion test](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/diagonal-bores/unequal-motion.json)
and [all individual edits](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/diagonal-bores/unequal-replay.json)
as regressions. Require all six motion cases to pass the existing
two-step 13-parameter checks. On all 312 signed edits require
closed, oriented fresh and replayed meshes, matching topology,
triangle indices and split-normal indices and differences below
1e-7 for positions in mm and unit normals. Check the identity of
both rims and the angular station on each wall. Distinct valid
features can approach more closely than the generic vertex lookup
radius. Preserve ambiguity rejection for unrelated topologies.
Exercise edits that close the gap, cross into another tool, invalidate
the stock or change topology. These must fail safely. Include local
pose changes that leave physical clearance unchanged.

Freeze an executable protocol before changing correspondence.
Reserve seed 516293 until after a candidate commit. Use 16 stocks
and both orders. Draw the first radius uniformly in [1.8, 2.1] mm
and the second in [0.5, 0.7] mm. Center the pair on (6, 5) mm.
Use angles of +45° and −45° on alternating stocks so that opposing
rim stations are aligned. Draw the gap log-uniformly from 0.0002
to 0.0009 mm. Use the [diagonal protocol](#diagonal-bore-separation)
for stock height, lifts and pose. At 24 segments require the same
motion and replay limits as on the six regressions. At 24 and 48
require closed oriented meshes, full shared boundaries, seam
consistency and native seeding without numerical fallback. At 48
measure mesh volume and scaled gradient errors against the same
quadrature, retaining the 1% target. Require valid STEP, volume
and centroid before and after **shrinking** the second tool by
0.1 mm. The enlargement from the earlier study would join the
holes. Measure capture, replay and derivative cost separately.

Retain the diagonal, square, mixed and axis-separated studies, the
120 rotated checks, 49 historical reports and both full suites.
Track the single-bore wall row change at zero lift, thin axial gaps
and deeper Boolean histories independently.

### Stability near a change of diagonal

The [reserved study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-correspondence.md) fell short on
stock 10 in both orders. The [four affected edits](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/bore-correspondence/failures.json)
compressed the web enough to invert the frozen triangles. Preserve
the orientation guard. Test whether a common diagonal with greater
projected area exists at both endpoints. Require the full
[correspondence protocol](#correspondence-at-small-feature-separations)
on the six original and 32 published ordered inputs, including
1,976 signed edits. Keep these as regression cases.

Include the [cost ties](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/bore-correspondence/transitions.json).
Require all 12 pure rotation cases to keep the layout and meet the
replay limits in both directions. Retain valid, oriented meshes
for all 12 radius transitions and measure layout and volume changes
separately. Explicitly report any fresh connectivity changes.

Freeze the confirmation protocol before touching the kernel.
Reserve seed 934817 until the next candidate commit. Use the same
generator, 16 new stocks, both orders and unchanged acceptance
criteria. Retain the prior mesh, derivative, STEP, regression and
cost checks. Close the gate only if all confirmation cases and the
published motion failures pass.

### Single-bore wall rows through flat stock

Make the [single-bore transition](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/mixed-openings.md#edits-on-a-flat-roof)
pass all six existing cases. Preserve every requested wall row through
zero lift. Check at one, two and four height segments, with 24 and 48
circle segments. For each intermediate ring verify alignment with
both endpoints and linear interpolation along the cylinder generator
in positions and velocities. Require a closed oriented mesh, both
directions of replay, matching signatures and indices and errors below
1e-7 in position coordinates (mm) and split normal components.

Freeze the executable generator before kernel work. Reserve seed
842639 for 12 new stocks until the candidate commit. Use a 12 by 10 mm
block, zero initial lifts, height uniform in [6, 10] mm, center
coordinates uniform in [4, 8] and [3.5, 6.5] mm, radius uniform in
[0.9, 2.1] mm and both rotations uniform in [−55°, 55°]. Vary one
control by ±1e-5 mm, cycling through the four controls. At 24 segments
check all ten parameter directions at both step sizes with two height
segments. Use the [single-cut](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/roof-cuts.md) volume, gradient,
motion and STEP limits, including the edited tool. Measure row count,
triangle count, capture, replay, derivative and memory costs. Quantify
changes to historical meshes, keeping the previous evidence intact.

Retain the narrow-gap and earlier paired studies, rotated meshes, 49
historical reports and both full suites. Account explicitly for any
subdivision changes in the comparisons. General curve intersections,
deeper feature histories and multi-parameter recovery remain open.

### Discrete costs during a smooth edit

The [clearance study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-diagonals.md) retains the
orientation guard and addresses the earlier inverted triangles.
Keep the diagonal motion gate open until the stock 4 radius changes
also preserve the layout. Use the observed radius boundary as a
development case, including offsets on either side and both signs
of the rounding error. Include uniform scaling and rigid placement.
Check the induced change in mesh volume and its derivative by
comparing fresh captures, frozen central differences and the
analytical solid reference.

A global promise of fixed triangles across arbitrary edits is
inappropriate. Define the domain for each layout, including what
happens when the geometry remains smooth but a discretization
choice changes. Test whether a consistent choice can be made in
a neighborhood of the reported switch without creating slivers
or introducing a different transition in the published stocks.
Retain every orientation guard, the earlier motion limits and
all prior regression cases. For a new diagonal candidate, freeze
the generator before changing the code and reserve seed 627841
for another 16 stocks under the same protocol. Treat seeds 516293
and 934817 as regressions.

The [single-bore study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-rows.md) passed all 24 published
and 144 independent checks, including two and four height segments.
Retain those cases and both signs of every control edit. Compare
with the new [historical reports](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/bore-rows/regressions.json)
where the intentional wall subdivision changed mesh counts.

Next test both cutting orders and the exact half steps 132.5/64
and 38.5/64 mm on the published large and small radius cases. Include
offsets of ±2e-6 mm and ±2e-5 mm around the half steps, scaled with
the model. Test 0.5×, 1× and 2×, with zero and original rotations.
Use a 24-segment grid, central differences at the two existing steps
scaled with the stock, and require the same topology, triangle and
normal indices across each stencil. Require positive oriented area,
fresh and frozen agreement within 1e-7 per component, and relative
error below 1% for the radius derivative of volume against the
integral reference. Bound the discrepancy between each central
difference and the native derivative by 1e-6 times the absolute
reference derivative. Record the minimum area and comparisons
between scales separately. Keep the earlier 48-segment accuracy
requirements, new confirmation, native diagnostics and complete
regression checks. Report any sampled layout switches outside the
stencils separately.

### Fresh tessellation and local motion

The [radius study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-costs.md) closed the two observed
rounding boundaries. Keep every radius, orientation and clearance
check. Seed 627841 is now public. Require all 102 ordered tests,
including the 40 mismatches on stock 7, to pass the existing
motion protocol. Preserve the quality and area measurements on
the meshes that changed. Quantify any tradeoff against both
`a7707845` and `07587a11`. Include neighborhoods of the new
switches and both signs of edits that narrow the gap. Use seed
375219 for 16 additional stocks with the same generator, both
orders and all 52 signed edits. Freeze the protocol and commit the
candidate before opening that set. Keep independent failures
separate from regressions. A local fixed plan must still reject
folds and invalid reuse. Do not infer a global fixed layout.

For the next comparison run a broader development screen on seeds
704000 through 704015 inclusive with the same generator. On all 256
stocks use the order given by the parity of the stock ID. Compare
triangle and split-normal index arrays after editing either center
coordinate or radius by ±1e-5 mm, giving 3,072 edits. Require a
reduction in layout changes relative to `07587a11` without build
errors. Keep this development screen separate from the stricter
52-edit evaluations above. Check both diagonals at the observed
quality crossings for clearance, area and local objective value.

### Open box shells

Exercise all six outward faces twice using the [shell validator](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_shell_faces.py)
on 12 development configurations and 12 new ones from seed 683971.
The latter vary each dimension from 10 to 40 mm, thickness from
0.5 to 2 mm, X rotation within ±70° and Z rotation within ±90°.
Run them only after committing a candidate. For each cohort require
36/36 builds using a scoped name, a point with a normal, or a
possibly non-unit normal alone. Require a unique oriented planar
support when using just a normal. Check ambiguity, invalid vectors,
missing faces and scoped-name failures separately. Preserve existing
valid point and name references.

Compare mesh volume and four dimension derivatives with the
outer box minus the offset cavity. Require relative errors below
1e-6. Require one valid STEP solid before and after editing, with
relative volume error below 1e-6 and centroid error below 1e-5 mm.
Require position and normal motion errors below 1e-6 against fresh
and frozen central differences at 1e-5 and 5e-6 mm. On scoped
names require [192 signed edits](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/probe_shell_replay.py)
per cohort with stable signatures and both index arrays. Require
valid meshes, position errors below 1e-7 mm and corner velocity
and normal errors below 1e-7. Record seed probes and fallbacks
separately. Target zero of both for analytical propagation.
Keep the drilled shell, closed shell and feature screen in the
regression set. Report the third curved-roof bore independently.

### Analytical open shells with moving planes

Keep both [open box cohorts](#open-box-shells) as regression checks.
Require zero local probes and zero full fallbacks for stable planar box
selections with the four dimensions active. Recheck the same thresholds
at probe sizes 1e-4, 1e-6 and 1e-8. Separately exercise rotations about
X and Z in degrees and XYZ translation in mm as five active variables
alongside the four dimensions. Use scoped names for the pose tests.
A fixed world normal is unsuitable for selecting a rotating face.

Use the 12 development boxes, then 12 new configurations with Python
`random.Random(952613)` after a candidate commit. Draw the same six
uniform values per case as [the original generator](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_shell_faces.py)
followed by three independent coordinates uniform in [−20, 20] mm.
Cycle all six faces twice. Require all nine position and split-normal
derivatives, forward where available and reverse, to agree with
independently transformed box corners and normals and both fresh and
frozen differences to 1e-6 absolute at the two prior step sizes.
Require stable layouts, outward normals, the prior STEP and volume
gates, and no probes or full fallbacks. Include at least one unsupported
or ambiguous case to check the limits of analytical propagation.
Compare median reverse and velocity times at the same settings as the
[open shell study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/open-shell.md). Target lower median reverse
time for all three selectors. Investigate any capture slowdown above 10%.

### Optimizing losses that depend on mesh indices

Keep the [strict fresh motion gate](#fresh-tessellation-and-local-motion)
open. An independent solver target is to prevent a loss using mesh
indices from consuming an incompatible trial during a continuous fit.
Keep the current optimization defaults. With the optional mesh layout
check, require the same program instance, tessellation settings,
B-rep signature, vertex and normal counts, both triangle index arrays
and per-triangle face ownership. Compare those fields directly without
hashing or copying the arrays into Python. A layout match does not
authorize reusing a handle at another parameter vector or establish
material station identity.

Run [one Adam step](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/scripts/validate_mesh_guard.py) for every
one of the 115 observed changes with and without the guard. Repeat
on 384 proposals generated from seeds 804625 and 804626, held until
the implementation commit. Use a single indexed vertex coordinate,
vary one parameter at a time and require zero changed index arrays
seen by the guarded loss, exact agreement with the direct buffer
comparison and stable final layouts. Require every unchanged proposal
to pass at full length, and every shortened or rejected step to
account for the bisections. Report rejection and useful progress
separately. Cover rollback of auxiliary tensors, disabled loss
checking, segment changes, equivalent programs, autograd and
cached trials. Recheck the existing CPU suites.
