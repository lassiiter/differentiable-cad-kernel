# Kernel validation

See the [development targets](../history/kernel-targets.md) and [latest checkpoint](../history/kernel-continuation.md).

## Current assessment

The best evidence so far is for editable mechanical parts with
holes, planar faces and selected curved features. The kernel can
differentiate a dimension, refit it from measurements and export
the edited solid in these tested families. The [independent
evaluation](../history/kernel-targets.md#independent-evaluation) still
lacks a broad comparison with production kernels.

The [architecture review](architecture-acceptance.md) verified recorded
Rust derivatives for fixed-axis through-cuts and all-edge box fillets.
The [slot inertia study](plate-inertia.md) checks the continuous
tensor and its rates on 208 symmetric programs. Python inertia
gradients now use [recorded slot faces](slot-history.md) on supported
cuts. The [opt-in shared reverse pass](inertia-reverse.md) handles
weighted inertia losses on XY profiles. Both methods passed the
[96 reserved programs](inertia-confirmation.md). All [48 transverse slot exits](slot-notch.md)
now build and differentiate in the two tested orders. All [40 edits near a split on
a circular end](slot-junction.md) also pass. On [96 wider edits](slot-replay.md),
72 preserve sampling correspondence, eight change triangles and 16 change
topology. Checking the 32 recovered edits costs about as much as a fresh
capture. [Releasing intermediate solids and temporary samples](slot-replay-memory.md)
reduced ordinary replay peak heap by 49% for positions and 43% for
normals. The 40 physical near-contact refusals remain separate.

All [64 regular straight and circular exits](slot-mixed.md) now
build and differentiate. All [32 exact line and arc junctions](slot-support.md)
support continuous rates and refuse mesh gradients through the cut.
At [384 nearby offsets](slot-strips.md), 320 now pass the derivative
checks. At the two smallest negative offsets, 32 fail to build
and 32 build without certified motion. The [translated closure check](slot-closure.md)
now rejects 28 unpaired boundaries. All [438 STEP imports](slot-step.md)
from 146 retained solids now pass validity and volume. [Full precision on open trims](slot-frame.md)
reduced off-diagonal inertia misses from 27 to 20 programs.
[Reusing the wall circle](slot-stations.md) removed 76 cap mismatches.
The [STEP reader](slot-placement.md) now preserves standalone
poses. Flat imports refuse known nonidentity poses. [Aligning cap frames](slot-cap-frames.md)
reduced physical inverse inertia misses from 20 to 15. Direct
measurement at the world pose still misses on 57 of 78 finished cuts.
[Explicit wall curves](slot-trim-closure.md) recovered none of the 15.
The [short arc fix](slot-short-arcs.md) restored 58 circular edges
and reduced the largest sampled gap across adjacent faces to
9.57 × 10⁻⁹. The inertia misses remain. [Resolving the sweep](slot-volume.md)
recovered eight of 50 cuts that built only locally. There are now
154 builds and 462 valid STEP imports. The eight additions miss the
inertia target. The [split arc correction](slot-meridian.md)
reduced angular velocity failures from 108 to zero in 240 captures.
[Weighted inertia](slot-stock.md) now returns gradients for all
164 eligible placements, including 60 translated stock cases. The
[centroidal frame](slot-centroid.md) resolves the four signed
disagreements with the Jacobian. Eight signed errors remain against
quadrature when moving both operands before cutting. [Shared stations](slot-tilted-mesh.md)
recover eight previously refused cases, giving 172 transpose passes
and 20 construction failures. In a separate test all 384 tilted
meshes close. [Angular station recovery](slot-tilted-spin.md)
resolved all 82 velocity misses and passed 48 new oblique checks.
[Perpendicular-cap flatness and scaled fan ties](slot-tilted-layout.md)
stabilize all 192 placed fresh edits, all 48 oblique cases and 144
independent arbitrary-axis confirmations, and match local and placed
layouts on all 192 pairs. [Componentwise roundoff bounds](slot-distant-construction.md)
recover all 20 previously failing operand-first distant cuts in the 192
inertia controls (192/192), recover well-clear `10⁸ mm` cases 52 and 64
(156/337) while preserving zero-gap/unresolved refusals, and pass 48/48
unseen distant cuts (including 32 3D-tilted placements) after restoring
tilted split-arc generator meridian matching. [Centered section
integration](slot-operand-inertia.md) eliminates operand-first and
pre-rotation `10⁷–10⁸`-radius centroidal inertia cancellation across all 192
controls (`5.43 × 10⁻¹⁴` transpose, `2.23 × 10⁻¹³` vs exact program,
`4.54 × 10⁻¹³` vs quadrature), 48 unseen `common = ±10⁷, ±10⁸` 15-parameter
tilted variants (`9.15 × 10⁻¹³`, exact `0.0` on common/vertical/final shifts),
48 `seed 160` 3D-tilted cuts (`0.0` parity) and 24 `seed 161`
`Translate -> Rotate/RotateAxis` cuts and prisms (`8.03 × 10⁻¹²`), while
preserving `Expr::eval` semantics and world-frame meshes/STEP. [Certified
drilled-plate inertia](drilled-plate-inertia.md) extends continuous centroidal
inertia and native `Dual<f64>` Jacobians (zero probes, zero fallbacks) to all
six certified drilled and vertically rounded plate families (through bores,
blind/stepped cavities, vertical corner rounds, bore rim finishes, exterior
edge blends and eight-segment perimeter cap chains) across 18 feature-matrix
cases (`≤ 6.40 × 10⁻¹²` OCCT, 18/18 `gradcheck`), 18 distant `10⁸ mm` cases
(`8.64 × 10⁻¹⁶` val / `4.55 × 10⁻¹³` Jac) and 48 unseen `seed 162` 3D-posed
multi-feature plates (`≤ 8.19 × 10⁻¹²` OCCT, `0.00` resolution/inference
parity). [Shared reverse drilled-plate inertia](drilled-inertia-reverse.md)
extends O(1) `plate_inertia_pullback` / `shared_reverse=True` to all six
certified drilled-plate families, arbitrary 3D `Rotate`/`RotateAxis` poses,
coupled smooth expressions and `10⁸ mm` centering (`≤ 8.63 × 10⁻¹⁵` transpose
across 132 plates including 48 unseen `seed 163`, `17.9×` first / `403.6×`
repeat speedup at `P = 128`, `0 B` heap delta). [Distant tilted drilled-plate
mesh closure and motion](drilled-distant-mesh.md) eliminates all `442–934` open
edges, `127` flipped torus winding edges, `n = 128` torus `n_v` jumps and
post-origin `Cylinder ∩ Cone` `O(scale² · ε)` angular velocity blowup across
126 distant `10⁶–10⁸ mm` captures (`54` multi-resolution, `24` covering all 12
families, `48` unseen `seed 164`) with `0` open/bad-winding edges, `≤ 7.52 ×
10⁻¹⁰` volume error, `≤ 8.9 × 10⁻⁸` vertex and `≤ 3.06 × 10⁻⁷` split-normal
pullback error, `0` probes/fallbacks, and `0 B` A5 heap delta. [Tilted cylinders](cylinder-orientation.md)
now retain positive signed volume across 436 imports. Five world-space
measurements still miss the relative volume target. See the
[IDR compatibility checks](../history/kernel-continuation.md#idr-integration)
for the two new synthetic downstream cases.

| Area | Demonstrated | Main gap |
| --- | --- | --- |
| Solid modeling | [Mounting plates](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/mounting-rims.md), [crossing bores](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/drill-crossings.md) and [editable bicubic blocks](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bicubic-block.md) | General curved intersections, joined freeform patches and long mixed feature histories |
| Differentiation | [Analytical polygon motion](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/prism-motion.md) and [continuous moments for blind and stepped holes](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/stepped-cavities.md) | Local numerical probes, wrong tangential motion near trims and [unstable indexing](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/bore-switches.md) |
| Editing and export | [16 noiseless fits and 32 STEP reimports](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/stepped-cavities.md#recovering-size-depth-and-position) with known pose and stem | Noisy or ambiguous observations, topology changes and persistent feature identity |
| Cost | [CPU timings](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/stepped-cavities.md#cost-and-regressions) for capture and first derivatives | Large models, many parameters and matched external workloads. GPU integration checks remain open. |

The [slot study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-incidence.md) fixes the radius velocity
on all 41 original angles. [Native wall derivatives](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/arc-seeding.md)
remove the two local probes on each of the 16 development
programs. [Shared cylindrical edges](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/arc-phase.md) now follow
the rotating arc. [Tangent cut rails](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-replay.md) preserve
all 80 slot rotation slopes. [Stable cap indexing](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cap-indexing.md)
restores the remaining 75 derivative pairs. The [slot reserve](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cap-indexing.md#reserved-slot-programs)
passes all 160 pairs and 160 STEP imports. [Wall clearance](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-clearance.md)
now passes all 16 gradients. Eight cases require double precision
or a different display frame to preserve the narrow gap.
The [half-disk study](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/half-disk.md)
now preserves accurate STEP trims even near the edge of the
stock. [Stock edge velocities](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cap-motion.md) now follow the
cut as it moves. [Narrow positive gaps](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/wall-clearance.md)
pass in the half-disk sweep. [Shallow side cuts](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/wall-crossings.md)
now close in both windings on six original cases. Their
intersection points move correctly. [Paired chords](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/mesh-slopes.md)
now preserve volume gradient signs on all 90 original mesh
probes. [Short strips](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/short-strip-slopes.md) now pass all
184 extended cases.
[Continuous volume and first moments](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/trimmed-moments.md)
now recover the solid derivatives for the closed cuts.
[Cap splitting](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/stock-trim.md) closes the remaining seven
original openings. A broader sweep exposes nine more open
meshes near the end of the chord. [Short line crossings](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/partial-gaps.md)
fix those nine. [Chord endpoint contact](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/chord-endpoint.md)
restores all 46 exact wall contacts across two sweeps.
[Planar corners](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/chord-motion.md) now keep both ends moving
together on 46 previously incorrect cases. [Corner
incidence](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/corner-incidence.md) recovers another 46 native
derivatives. [Three-point welds](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/weld-corners.md) restore
40 more on an expanded sweep. [Cap replay](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cap-replay.md)
restored all 544 unedited captures. [Moving cylindrical
fans](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/cylinder-fans.md) correct 158 whole-mesh derivative
failures. [Circular STEP
trims](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/short-rims.md), [paired openings](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/lower-arcs.md)
and [cuts across sketch junctions](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/arc-partitions.md)
now pass both export paths and unedited replay for all
654 development cuts. [Direct chord intersections](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/chord-wall.md)
recover the last 22 smooth motion failures. All 488 endpoint
checks and all 288 whole-mesh checks now pass. [Shallow openings](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/shallow-openings.md)
restore all 188 supported moment Jacobians. [Thin stock](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/thin-stock.md)
now survives all 80 inward edits in double precision. The [single-precision
checks](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/mesh-precision.md) preserve 98 usable meshes and flag 44
collapses. The [fixed local frame](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/local-mesh.md) now preserves
all 286 enclosed cuts in the expanded study. The caller must
choose the origin and axes. Frozen replay can still refuse
edits near a sketch junction. [Shallow junctions](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/junction-crossings.md)
now preserve both endpoints in all 30 mirrored cuts. [Short retained arcs](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/retained-junctions.md)
now build too. [STEP transfer](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/step-transfer.md) preserves six circular
edges in all 232 single-junction cases. [Short trim export](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/step-notches.md)
restores all 36 shifted vertices and keeps eight circles on
all 88 opposing pairs in the tested reader. [Depth-dependent sampling](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/depth-slopes.md)
recovers all 56 translation misses. All 900 tested openings
meet the 1% slope gate in both directions. [Circular
intersections](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/intersection-volumes.md) also pass for the tested
placements with an intact closing edge. [Clipping the straight
edge](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/chord-intersections.md) now passes on the transverse cases.
[Exact endpoint contacts](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/arc-contact.md) close on all 168 placements.
Mesh derivatives at the event are ambiguous. [Fine edits](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/clip-clearance.md)
now pass on 1,120 meshes. Checked STEP refuses 96 transfers
below the reader's resolution. [Continuous moments](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/clip-moments.md)
now support circular segment intersections at and near isolated
contact. [Slot and tapered
profiles](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-moments.md) now support distinct arc centers.
Volume and centroid leave two parameter directions unresolved
on symmetric slots. Adding [continuous inertia](inertia-confirmation.md)
raises the local rank to four on the tested slots.

See the [full historical study index](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/kernel-status.md) for earlier protocols and measurements.
