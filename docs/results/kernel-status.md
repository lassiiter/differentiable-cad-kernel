# Kernel validation

See the [development targets](../kernel-targets.md) and [latest checkpoint](kernel-continuation.md).

## Current assessment

The best evidence so far is for editable mechanical parts with
holes, planar faces and selected curved features. The kernel can
differentiate a dimension, refit it from measurements and export
the edited solid in these tested families. The [independent
evaluation](../kernel-targets.md#independent-evaluation) still
lacks a broad comparison with production kernels.

| Area | Demonstrated | Main gap |
| --- | --- | --- |
| Solid modeling | [Mounting plates](mounting-rims.md), [crossing bores](drill-crossings.md) and [editable bicubic blocks](bicubic-block.md) | General curved intersections, joined freeform patches and long mixed feature histories |
| Differentiation | [Analytical polygon motion](prism-motion.md) and [continuous moments for blind and stepped holes](stepped-cavities.md) | Local numerical probes, wrong tangential motion near trims and [unstable indexing](bore-switches.md) |
| Editing and export | [16 noiseless fits and 32 STEP reimports](stepped-cavities.md#recovering-size-depth-and-position) with known pose and stem | Noisy or ambiguous observations, topology changes and persistent feature identity |
| Cost | [CPU timings](stepped-cavities.md#cost-and-regressions) for capture and first derivatives | Large models, many parameters and matched external workloads. GPU integration checks remain open. |

The [slot study](slot-incidence.md) fixes the radius velocity
on all 41 original angles. [Native wall derivatives](arc-seeding.md)
remove the two local probes on each of the 16 development
programs. [Shared cylindrical edges](arc-phase.md) now follow
the rotating arc. [Tangent cut rails](slot-replay.md) preserve
all 80 slot rotation slopes. [Stable cap indexing](cap-indexing.md)
restores the remaining 75 derivative pairs. The [slot reserve](cap-indexing.md#reserved-slot-programs)
passes all 160 pairs and 160 STEP imports. [Wall clearance](slot-clearance.md)
now passes all 16 gradients. Eight cases require double precision
or a different display frame to preserve the narrow gap.
The [half-disk study](half-disk.md)
now preserves accurate STEP trims even near the edge of the
stock. [Stock edge velocities](cap-motion.md) now follow the
cut as it moves. [Narrow positive gaps](wall-clearance.md)
pass in the half-disk sweep. [Shallow side cuts](wall-crossings.md)
now close in both windings on six original cases. Their
intersection points move correctly. [Paired chords](mesh-slopes.md)
now preserve volume gradient signs on all 90 original mesh
probes. [Short strips](short-strip-slopes.md) now pass all
184 extended cases.
[Continuous volume and first moments](trimmed-moments.md)
now recover the solid derivatives for the closed cuts.
[Cap splitting](stock-trim.md) closes the remaining seven
original openings. A broader sweep exposes nine more open
meshes near the end of the chord. [Short line crossings](partial-gaps.md)
fix those nine. [Chord endpoint contact](chord-endpoint.md)
restores all 46 exact wall contacts across two sweeps.
[Planar corners](chord-motion.md) now keep both ends moving
together on 46 previously incorrect cases. [Corner
incidence](corner-incidence.md) recovers another 46 native
derivatives. [Three-point welds](weld-corners.md) restore
40 more on an expanded sweep. [Cap replay](cap-replay.md)
restored all 544 unedited captures. [Moving cylindrical
fans](cylinder-fans.md) correct 158 whole-mesh derivative
failures. [Circular STEP
trims](short-rims.md), [paired openings](lower-arcs.md)
and [cuts across sketch junctions](arc-partitions.md)
now pass both export paths and unedited replay for all
654 development cuts. [Direct chord intersections](chord-wall.md)
recover the last 22 smooth motion failures. All 488 endpoint
checks and all 288 whole-mesh checks now pass. [Shallow openings](shallow-openings.md)
restore all 188 supported moment Jacobians. [Thin stock](thin-stock.md)
now survives all 80 inward edits in double precision. The [single-precision
checks](mesh-precision.md) preserve 98 usable meshes and flag 44
collapses. The [fixed local frame](local-mesh.md) now preserves
all 286 enclosed cuts in the expanded study. The caller must
choose the origin and axes. Frozen replay can still refuse
edits near a sketch junction. [Shallow junctions](junction-crossings.md)
now preserve both endpoints in all 30 mirrored cuts. [Short retained arcs](retained-junctions.md)
now build too. [STEP transfer](step-transfer.md) preserves six circular
edges in all 232 single-junction cases. [Short trim export](step-notches.md)
restores all 36 shifted vertices and keeps eight circles on
all 88 opposing pairs in the tested reader. [Depth-dependent sampling](depth-slopes.md)
recovers all 56 translation misses. All 900 tested openings
meet the 1% slope gate in both directions. [Circular
intersections](intersection-volumes.md) also pass for the tested
placements with an intact closing edge. [Clipping the straight
edge](chord-intersections.md) now passes on the transverse cases.
[Exact endpoint contacts](arc-contact.md) close on all 168 placements.
Mesh derivatives at the event are ambiguous. [Fine edits](clip-clearance.md)
now pass on 1,120 meshes. Checked STEP refuses 96 transfers
below the reader's resolution. [Continuous moments](clip-moments.md)
now support circular segment intersections at and near isolated
contact. [Slot and tapered
profiles](slot-moments.md) now support distinct arc centers.
Volume and centroid leave two parameter directions unresolved
on symmetric slots. Continuous inertia derivatives remain open.

## Results by study

These entries run from newest to oldest. Each result describes
its own revision. Later changes can resolve earlier failures.

### Plate features and finishes

- [Slot mass properties](slot-moments.md) pass all 304 profiles and paired STEP checks. Eight larger side-wall penetrations still fail. The mesh inertia Jacobian misses the continuous 10⁻⁸ threshold on all 208 symmetric slots at both resolutions.

- [Continuous intersection moments](clip-moments.md) pass 1,288 radius and position Jacobians plus 96 tilted eight-parameter programs. All 144 noiseless fits starting at contact recover both dimensions and reimport as valid STEP solids. The mesh still rejects ambiguous vertex motion.

- [Fine edits near contact](clip-clearance.md) close all 26 open meshes and recover 176 flattened arcs on the larger grid. All 560 bounded endpoint probes pass after 48 sampling retries. At the original scale 1,024 of 1,120 direct and retained pairs transfer.

- [Endpoint contacts](arc-contact.md) restore all 28 original contacts and pass 168 direct and retained STEP pairs. The endpoint velocity changes across contact. All 336 nearby edits pass both slope gates, while six open meshes in a finer sweep still return gradients.

- [Shortened chords](chord-intersections.md) recover all 60 original placements and pass the expanded 156 profiles and 108 clearance cases. The default OCCT rebuild omits 40 clipping faces at original scale. The separate exact-contact grid remains open.

- [Clipped circular profiles](intersection-volumes.md) restore all five intersection volumes. All 86 semicircles and 118 offset chords meet the derivative targets at the tested resolutions. A wall crossing the closing edge still causes 24 open meshes that allow backward and six volume misses in a separate 60-case study.

- [Short STEP trims](step-notches.md) pass all 232 single openings and 176 imports of paired openings. Five separate intersection volume checks still miss.

- [Near-wall slots](slot-clearance.md) restore eight gradients and pass 160 derivative pairs. All 48 prior clearance edits keep the plan. Separate STEP controls still show 36 shifted vertex cases and 18 paired cuts losing two circles.
- [Planar cap indexing](cap-indexing.md) passes all 160 slot pose pairs, 96 two-variable pairs and 240 rounded rectangle pairs. The extra rotation screen retains 36 connectivity changes at the angular threshold.
- [Slot rotation and replay](slot-replay.md) resolve 12 measured derivative errors, 13 rotation biases and four near-transition refusals. At that revision all 75 remaining slot failures changed cap triangles. Eight narrower clearances then refused gradients.
- [Deeper openings](depth-slopes.md) pass both mesh slope checks in 480 fixed-split and 420 variable-split cases. At that revision slot indexing changed on 75 of 160 derivative pairs.
- [Short cylinder strips](short-strip-slopes.md) recover all 38 shallow translation misses. All 80 additional placements pass. Deeper cuts retain up to 11.92% translation error.
- [Mesh volume gradients](mesh-slopes.md) meet the 1% target for radius and translation on all 90 original requests. All 146 longer-arc cases in a second study pass. All 38 short-arc cases miss translation.
- [STEP transfer](step-transfer.md) recovers six circles on all 96 original reimports. All 90 mesh probes close, but only 18 meet the translation slope target.
- [Retained junctions](retained-junctions.md) restore 48 cuts and pass all 288 resolved position and normal derivative checks per mode. All 96 STEP reimports are valid but each loses one circular edge type.
- [Shallow junctions](junction-crossings.md) recover 62 failed cuts and pass all 124 STEP imports. A boundary sweep recovers another 24 cuts and isolates 24 short retained arcs that still fail.
- [Local meshes](local-mesh.md) preserve all 414 float32 results with double inputs. All 1,242 gradient transports agree with independent rotations. Forty of 3,660 edited replays refuse.
- [Mesh precision](mesh-precision.md) detects 170 unsafe float32 conversions and keeps all 560 usable results across 366 parts and two input types.
- [Thin stock](thin-stock.md) restores closed meshes on 29 edits and passes 640 whole-mesh derivative checks. Thirty mirrored junction cuts still refuse construction.
- [Shallow openings](shallow-openings.md) restore 21 clearance cases and eight randomized cuts. Fourteen open meshes in a separate inward edit study have valid STEP exports.
- [Chord crossings](chord-wall.md) keep all 560 whole-mesh parameter columns stable in 70 placements. Reuse still rejects true changes at the end of the chord.
- [Arc partitions](arc-partitions.md) restore three captures and all 57 missing one-sided edits. All 104 smooth cuts in the new study keep layout on 1,248 edits.
- [Split sketch arcs](lower-arcs.md) keep both endpoints for 56 cuts and pass 448 whole-mesh parameter checks. The 182 available full moment Jacobians agree with high-precision derivatives.
- [Short STEP rims](short-rims.md) recover 52 circular trims in 86 tests per path, including 28 hidden by the volume tolerance. Nine of 24 lower-arc cases still refuse capture and three lose an endpoint.
- [Cylindrical fans](cylinder-fans.md) raise whole-mesh passes from 119 to 277 out of 288. All 640 unedited captures replay. Twenty STEP imports miss the volume threshold on each path.
- [Cap replay](cap-replay.md) restores eight unedited captures. 449/488 smooth cuts pass endpoint checks. Whole-mesh motion agrees on 67/192 in the two newest groups.
- [Boundary welds](weld-corners.md) recover 40 native derivatives. 349/392 smooth cuts pass full motion checks. Four STEP volume misses and eight unedited replay refusals remain.
- [Corner incidence](corner-incidence.md) passes full motion checks on 255/296 smooth cuts. All 70 exact contacts retain the continuous volume slopes. Twelve STEP volume misses remain across the two newest studies.
- [Corner motion](chord-motion.md) passes 173/200 smooth cuts. Fourteen fail construction and 13 refuse velocity. A new 72-cut study finds four STEP volume misses.
- [Chord endpoints](chord-endpoint.md) restore 37 cuts, including 14 inverted solids. All 175 full Jacobians pass. At nonzero offsets 28/48 original cuts pass the complete motion check.
- [Partial gaps](partial-gaps.md) raise additional overlap coverage to 71/84 with all six tangencies refused. The new transition study passes geometry on 39/54 and continuous derivatives on 34/54.
- [Stock trim closure](stock-trim.md) reaches 98/98 original through cuts and 62/84 additional overlaps. All 160 native Jacobians pass a high-precision comparison. Mesh volume bias and partial gaps remain.
- [Trimmed plate moments](trimmed-moments.md) pass 91 eight-parameter programs and 182 STEP imports. Seven valid solids still fail to build. Six of 112 finest finite differences miss the derivative threshold.
- [Wall crossings](wall-crossings.md) restore 6 shallow openings and 18 additional variants. A further 7 openings explicitly refuse an open boundary. Mesh volume bias and 5 intersection export errors remain.
- [Native line and arc derivatives](arc-seeding.md) preserve all measured slot motion. All 160 STEP reimports pass. Fourteen of 80 nominal and edited meshes show angular volume bias.
- [Wall clearance](wall-clearance.md) restores the remaining 12 refused base probes. Half-disk motion now passes 188/246 pairs. Only 5 of 14 separate contact and crossing cases have valid meshes.
- [Sliding cap vertices](cap-motion.md) restore 48 derivative pairs, bringing the half-disk total to 176/246. Only 4/41 programs meet the combined motion and mesh volume criteria.
- [Half-disk endpoints](half-disk.md) restore 38 STEP imports, bringing the total to 82/82. Motion passes 128/246 pairs. Reversed sketches can leave extra moving vertices on the stock.
- [Shared arc motion](arc-phase.md) passes 85 of 160 pairs and all 24 tilted tests. Three additional half-disk cuts expose a pre-existing STEP volume error on both export paths.
- The [slot incidence repair](slot-incidence.md) restores the eight missed through-cut pairs. The four-variable study passes 75 of 160 pairs. Four probes close to a sampling transition still refuse a topology change.
- The [stepped cavity study](stepped-cavities.md) restores continuous moments in 16 counterbores. Blind and stepped holes pass 376 builds, 752 STEP imports, 768 derivative pairs and 16 noiseless fits. In a separate [slot pilot](stepped-cavities.md#lines-and-arcs), 44 of 96 motion pairs pass. A nearby straight wall incorrectly constrains samples on the curved end.
- The [mounting pattern study](mounting-rims.md) restores all 24 refused plates and passes 936 STEP checks, 648 derivative pairs and all 36 full moment Jacobians. At that revision the counterbore screen passed 128 mesh motion checks but lacked continuous moments in all 16 cases.
- The [physical arc study](arc-clearance.md) fixes the three wrong-volume exports. All 70 unfinished programs and 980 derivative pairs pass. A separate test with expanded lips needs recapture in 44 of 252 pairs. At that revision finishing three or more holes failed.
- The [rounded corner study](corner-trims.md) restores six clear placements and passes 648 builds and 1,008 derivative pairs. At that revision, in a separate [chord screen](corner-trims.md#physical-corner-clearance), three STEP solids pass validity but lose 8.56 mm³.
- The [three-hole pattern study](pattern-rims.md) passes 540 builds and 840 derivative pairs. At that revision a regular mounting pattern exposed two further gaps, splitting near rounded corners and a two-finish limit.
- The [mixed plate study](plate-finishes.md) restores the 12 refused histories and four missing mass evaluations. All 336 builds and 576 derivative pairs pass. That revision refused all 12 three-hole controls.
- The [stock rotation study](stock-rotation.md) restores 193 rejected cuts and corrects 26 wrong meshes. All 1,056 development builds, 48 reserved rotation pairs and 864 corresponding STEP checks pass. Its [mixed plate screen](stock-rotation.md#combining-plate-finishes) supplied the round 91 baseline.
- The [inclined tip study](inclined-tips.md) passes all 384 station pairs, 64 reserved pairs and 192 margin decisions. The signature rejects two previously missed stale replays. At that revision rotating the stock seam caused 35 pair refusals.
- The [blind sampling study](blind-sampling.md) keeps all 48 original depth and lateral edits aligned with an opt-in grid. All 304 planned pairs pass. At that revision one of 24 larger inclined lateral edits required recapture.
- The [rounded cap study](drilled-chain.md) passes 336 builds, 672 STEP imports and 576 derivative pairs. The rigid yaw repair covers both sharp and rounded stock. Combined exterior and bore treatments remain open.
- The [drilled exterior study](drilled-edges.md) replaces faceted edge blends with single analytic strips on sharp stock. All 48 histories passed. The next study addresses its two rounded-stock refusals.
- The [paired finish study](paired-finishes.md) passes 576 builds and 896 directional checks across 64 histories. Two independent holes can each have one rim chamfer or fillet. Exterior edges after drilling remain limited.
- The [continuous plate study](plate-moments.md) recovers all 16 synthetic parts at both sampling settings, including 64 valid fit and edit imports. It assumes known stock, hole positions, pose and treatment.
- The [two-hole order study](bore-orders.md) passes 168 builds and 192 derivative pairs with one finish. A three-dimension recovery probe exposes mesh bias in the fitted parameters.
- The [single-bore finish study](bore-finishing.md) passes all 120 builds and 144 derivative pairs including the reserved cases. At that revision two-hole operation orders had eight refusals and two finish slope misses.
- The [bore rim study](bore-rims.md) removes eight silent wrong-edge finishes. All 16 bore finishes explicitly refused at that revision. Analytic construction and native derivatives remain open.

### Helices and drilling

- The [helix layout study](helix-layout.md) passes 240 signed edits, all 40 nonzero volume slopes, and 84 operation survey checks. At that revision finishing a circular rim after drilling produced four wrong solids and four refusals.
- The [helix clearance study](helix-clearance.md) rejects 14 intersecting tubes and retains ten clean STEP solids. The cap layouts and seven continuous slopes still miss their targets.
- The [station study](drill-stations.md) restores all eight changing layouts, passes all 183 default angular slopes and passes both 512-direction samples. The [helix screen](drill-stations.md#helical-sweeps-can-intersect-themselves) identifies eight self-intersecting STEP solids that passed ordinary validity checks.
- The [angled drill study](drill-angles.md) restores 16 overlapping orders and passes 138 STEP imports. All 960 development directions pass. At that revision eight of 512 independent checks encountered a fresh mesh switch at the default height resolution.
- The [crossing study](drill-crossings.md) passes 38 regular perpendicular orders, 114 STEP imports and 1,064 direction checks. Four contacts and 16 nonperpendicular overlaps refused at that revision.
- The [multi-band study](drill-frames.md) passes all 128 separated drilling histories at both settings and all 672 four-hole motion checks. At that revision six regular crossing orders refused.
- The [drill order study](drill-order.md) recovers the twelve incorrect STEP exports. At that revision all 64 angled histories passed, 64 parallel histories refused and only 64/336 motion probes passed.
- The [paired drilling study](parallel-drills.md) restores eight parallel histories and verifies 4,704 directions and 280 STEP imports. At that revision longer histories had twelve inaccurate exports and 64 refusals out of 128.
- The [shallow stock study](shallow-motion.md) passes 96 radius derivatives, recovers 23 refused edits and passes 250 STEP imports and 2,200 directional checks. Sampling changes still require a rebuild. A [two-drill screen](shallow-motion.md#two-separated-drills) found eight refused parallel histories while all 16 angled pairs passed static checks.
- The [blind floor clearance study](blind-clearance.md) restored 32 refused interiors. All 72 positive cases pass. Contacts and clipped disks receive explicit refusals. The 88 posed inputs pass 880 STEP imports and 7,744 directional checks. At that revision nine of 96 radius slopes exceed 1% error and all 16 pairs across a sampling threshold change layout.
- The [blind drill study](blind-drill.md) restores all 24 refused inclined cuts. All 520 posed STEP imports, 4,576 derivative checks and 9,152 signed edits pass. At that revision the separate [depth sweep](blind-drill.md#depth-limits) finds 32 clear floors refused near the wall and two off-support perpendicular STEP exports at exact contact.
- The [finite clearance study](finite-drill.md) restores 16 complete through-cuts and closes 24 open meshes near stock ends. All 280 STEP imports and 2,464 derivative checks pass. At that revision the [blind drill baseline](finite-drill.md#blind-drill-baseline) found 24 refused inclined cuts and 24 failing perpendicular floor-motion checks.
- The [inclined drill study](inclined-drill.md) restores all 24 refused tilted cuts. All 338 fixed and moving STEP imports and 2,232 derivative checks pass. At that revision a separate [finite clearance screen](inclined-drill.md#finite-clearance) found 16 valid through-cuts refused at 0.05 mm clearance.
- The [diagonal study](cross-diagonals.md) restores the layout on 96/96 signed edits, passes all 12 extrapolations and keeps both seam samples moving under spin without moving other nodes in 32/32 cases. All 384 placements pass the mesh slope and thickness limits. At that revision the next screen found 24 inclined cuts that SolidGrad refused and OCCT built.
- The [thin-wall edit study](cross-correspondence.md) matches all 960 original signed edits and 64 scaled edits. Both 128-case placement screens pass. At that revision, 48 of 96 edits across a diagonal choice changed triangle indices despite retaining the B-rep signature.
- The [thin-wall study](cross-wall.md) restores all four refused transverse drills and passes 180/180 STEP routes in the sweep. At that revision, 40 of 960 signed edits changed layout or signature. All 120 smaller-step extrapolated checks pass.
- The [cap alignment study](cross-layout.md) stabilizes all 16 previously failing radius stencils. All 360 expanded STEP imports and 96 motion checks pass. At that revision four thin-wall configurations still refused construction.
- The [cross-drill motion study](cross-motion.md) passes all 88 comparable radius stencils and 512 combined gradient checks. At that revision sixteen stencils at exact cap alignment still changed layout or failed construction.
- The [cross-drill study](cross-drill.md) fixes the four original STEP trim failures. All 90 accepted imports pass. At that revision four thin-wall cases refused construction and 88 comparable radius probes showed incorrect motion along the trim.

### Joined openings

- The [continuous volume study](joined-volume.md) passes 17,464 native derivative checks and four calibrated radius fits on the optional joined path. The [perpendicular drilling screen](joined-volume.md#perpendicular-drilling-screen) found four ordinary STEP exports with straight trims up to 0.000978 mm off their cylindrical supports.
- The [optional joined capture API](joined-api.md) accepts all 128 placement variants, up from 16, with 3,136 matching gradient columns and 128 valid fitted STEP imports. Ordinary exact dispatch is unchanged.
- The [reserved joined-bore study](joined-reserved.md) passes all 128 height fits, 256 STEP imports and 3,776 independent gradient checks across 32 new pairs. Coarse meshes still miss 32 stock radius slopes. Ordinary near-contact differences and public admission remain open.
- The [integrated joined-bore study](joined-integrated.md) recovers height in 464 development fits. The 928 original and fitted states pass STEP and OCCT mass checks. Ordinary near-contact differences and coarse volume slopes still miss their targets. The subsequent reserved run is reported above.
- The [optimizer study](joined-solver.md) recovers 96 controlled targets from known rim correspondences. Each best fit exports valid STEP. Combined held-out evaluation and public admission remain open.
- The [PyTorch study](joined-torch.md) matches all 928 mesh and gradient states on CPU and reimports 232 edited STEP exports. The extension is opt-in.
- The [SolidGrad graph study](joined-program.md) matches all 10,904 parameter fields and passes 1,856 mixed central checks. This earlier study used the Rust binding directly.
- The [owned capture study](joined-capture.md) matches 13,688 directional fields and passes 232 STEP imports from edited handles after dropping the parent. The feature remains opt-in. This earlier study used the typed Rust builder.
- The [native stock study](joined-stock.md) passes all 3,480 stock directions and 1,740 fine volume slopes on the opt-in mesh. The 116 coarse radius slope misses persist. That study used a borrowed plan.
- The [joined stock screen](joined-stock-screen.md) passes 232 edited STEP imports and all 1,740 fine mesh volume slope predictions. Coarse fillet slopes on fully rounded boxes miss the 1% gate. That study predicts stock rates in Python.
- The [joined placement study](joined-placement.md) passes 10,208 directional checks over eleven inputs. All 928 states match fresh vertices. Five edited layouts still change per resolution. Stock edits and public solver integration remain open.
- The [joined opening gradient study](joined-gradients.md) passes all 5,568 placed mesh derivative checks on six tool inputs. Ordinary differences still miss 968 of 2,784 probes per state and resolution. That experiment held stock and pose fixed.
- The [guarded replay study](joined-replay.md) preserves material indices on all 5,568 edits and rejects 122 inversions. Fresh phase switches and near-contact difference errors remain visible. The plan is experimental and has no public solver path.
- The [joined cap study](joined-caps.md) retains connectivity on 4,224 signed edits with 176 valid STEP imports. A separate phase test still changes 104 layouts. Ordinary differences miss 968 of 2,112 checks near contact. Public exact coverage remains unchanged.
- The [joined opening experiment](joined-bores.md) passes 112 overlapping STEP cuts in both orders and 672 local derivative checks. Fresh builds still change cap connectivity on 272 of 2,688 signed edits. Exact mode continues to refuse these overlaps.

### Bore spacing and edge treatments

- The [parallel bore study](bore-web.md) protects exact-mode capture and STEP from inconsistent cuts on verified stock. All 56 separated pairs pass STEP placement and the fine volume slope gate. All 112 native gradient checks and 5,264 signed edits pass. Four contacts and 56 overlaps are refused. A [sampling experiment](bore-web.md#sampling-a-joined-opening) identifies a promising station rule for connected openings.
- The [blend contact study](blend-contact.md) protects against straight chords at two unsupported crossings. All 20 clear drills passed STEP and 1,440 signed edits. Exact mode refused two contacts and 34 crossings. That build exposed [invalid solids where two parallel bores meet](blend-contact.md#web-between-two-bores).
- The [paired drill study](two-drilled-rounds.md) passes 132 STEP imports, 132 native gradients and 6,336 signed edits after two independent bores. On that build two near-contact cuts into a cylindrical fillet on wider stock import with straight chords missing the bore by up to 0.001 mm.
- The [rounded stock drilling study](drilled-rounds.md) restores cap layout and angular motion after one through-cut. All 96 STEP imports, 96 native gradients and 3,456 signed edits passed. With two holes, 31 of 144 edits still change layout and four exceed the position threshold.
- The [selective fillet repair](box-blends.md#selective-box-fillets-with-native-motion) replaces sampled corner chains on supported boxes with tangent cylinders. All 150 STEP imports, 150 native gradient calls, 5,400 signed edits and 85 refusal cases passed. That build's [drilling screen](box-blends.md#drilling-after-rounding) passes nine STEP reimports with eight layout changes, four angular replay failures and a remaining slope error on the smallest whole-box radius.
- The [whole-box fillet repair](box-blends.md#whole-box-fillets-with-native-motion) passes 152 STEP imports, 152 native gradient calls, 5,472 signed edits and 104 refusal cases. All 76 fine settings meet the 1% volume and slope gate. The separate [selective fillet screen](box-blends.md#selective-fillet-baseline) exposes six derivative setup failures and 12 unsafe radii accepted on capture and export.
- The [all-edge chamfer repair](box-blends.md#all-edge-box-chamfers-with-native-motion) rejects both rotated limit cases and recovers all four large cuts. All 200 native gradients, 200 STEP imports and 7,200 signed edits passed. The [whole-box fillet study](box-blends.md#whole-box-fillet-refinement) separates the mesh derivative from continuous approximation error.
- The [selective chamfer repair](box-blends.md#selective-chamfers-with-native-derivatives) uses one plane per bevel. All 150 STEP imports, 150 native gradient calls, 5,400 signed edits and 25 refusal cases passed. A [separate all-edge screen](box-blends.md#all-edge-chamfer-baseline) found four valid cuts refused and two unsafe rotated cuts accepted.
- The [planar base repair](array-base.md) restores correspondence in all 42 previously failing edits and passes 13,696 signed edits with rounded orientation checks. In the [selective chamfer baseline](box-blends.md#three-axis-selective-chamfer-baseline), five limit cases exported invalid solids and two extended beyond the stock.
- The [shared roof divider study](array-dividers.md) recovers all 66 missing captures. All 144 STEP imports passed. Two additional six-bore histories changed a diagonal on the base at both resolutions.
- The [box edge screen](box-blends.md) found excess planar faces on selective chamfers, three failing numerical probe builds and one large-cut rejection.
- The [array spacing repair](array-spacing.md) restores pairing and orientation on all 80 ordinary meshes. All 1,728 signed edits on supported captures pass. The remaining gap is frozen capture on 44 of those settings and 22 more in a six-bore screen.
- The [bore array study](bore-arrays.md) supports 32 well-spaced programs with 4 to 12 cutters. All 64 STEP imports and both resolutions passed. A separate spacing test exposes 22 unsupported captures, eight ordinary meshes with non-manifold seams or other pairing failures and two inverted base triangles.
- The [staggered roof study](staggered-roofs.md) restores all 20 refused captures. Across three samples, 128 captures, 1,152 signed edits and 1,344 derivative checks passed. One earlier spacing case has higher mesh slope errors. A [hole array screen](staggered-roofs/arrays.json) stops at the fourth tool in all eight longer histories.
- The [three-bore base repair](three-bore-base.md) preserves layout for 3,984 edits. A separate staggered roof test has 20 frozen capture refusals despite valid STEP and ordinary meshes.

### Extrusions, shells and mesh stability

- The [sliding vertex study](prism-stations.md) restores motion along nearly straight sketch walls. All 147 cases and 600 cap checks passed. That build retained ten flat-base index changes on a separate three-bore stock.
- The [planar extrusion study](prism-motion.md) passes 72 programs at three probe sizes without numerical seeding. That build lost sliding motion on 48 of 72 profiles with nearly collinear edges.
- The [polygon cap repair](polygon-caps.md) passes 2,064 signed edits and 2,760 ordinary mesh checks. That checkpoint used numerical probes for extrusion. Two historical comparisons changed by one derivative rounding step and one triangle subdivision respectively.
- The [narrow-web study](narrow-web.md) passes all 960 earlier edits and a 1,872-edit sweep. Ten of 384 independent edits change flat-base indices. Roof volume slope discretization errors increased. The [polygon extrusion screen](polygon-extrusion-baseline.md) found open mesh edges on two of 24 solids despite 48 valid STEP imports.
- The [moving-divider study](moving-divider.md) resolves all eight earlier coordinate discrepancies. All 112 derivative comparisons passed. An additional confirmation exposes 11 diagonal changes in 384 edits. The optional layout check protected all 11 one-step optimizer proposals.
- The [three-bore study](three-bores.md) adds a third through cut on bicubic stock. All 66 ordered cases passed. At 0.00002 mm clearance, eight of 192 extra edits across the spacing screen changed fresh grid coordinates despite matching indices.
- The [moving shell study](shell-planes.md) verifies analytical offsets for unmerged planar walls. All 24 poses passed at three probe sizes. The separate full-rebuild control still misses nine corner velocities at the smallest step.
- The [open shell study](open-shell.md) passes all 72 face-selection and motion cases, 384 signed layout checks and 144 STEP imports. That revision used four local probe steps per box.
- The [indexed-loss study](bore-switches.md) adds an optional layout check to TrustRegionAdam. It caught all 115 known and 12 independent index changes before evaluating the trial loss. All nine alternative mesh costs regressed earlier cases.
- The [triangle quality study](bore-costs.md) passes all 180 radius cases. On 16 new stocks all 1,664 signed edits retained valid meshes, but 40 changed fresh indices. The [feature screen](bore-costs.md#development-screen-for-the-next-modeling-task) identifies open-shell selection and motion failures.
- The [single-bore study](bore-rows.md) preserves requested wall rows through zero lift. All 168 layout checks, 336 replay directions and 28 STEP imports passed.
- The [clearance-aware diagonal study](bore-diagonals.md) resolves all four previous recaptures. In a new confirmation, 30/32 ordered cases passed. The other two changed fresh indices on edits across a cost boundary.
- The [rim correspondence study](bore-correspondence.md) fixes all six local motion cases at 0.001 mm clearance and records the previous failures at smaller gaps.
- The [diagonal study](diagonal-bores.md) resolves all eight disjoint bore refusals and records the earlier motion failures.
- The [two-bore study](two-bores.md) supports independent radii and centers when a stock axis separates the holes.

### Trimmed surfaces, lofts and revolutions

- The [mixed opening study](mixed-openings.md) adds a disk and a square in either order.
- The [paired square study](paired-squares.md) verifies two ordered through cuts, native motion and 76 STEP imports.
- The [rotated mesh study](rotated-mesh.md) fixes the ordinary f32 failures on 56 published cases and passes 64 independent cases. Direct casts of differentiable outputs still need separate checks.
- The [opening replay study](opening-replay.md) resolves four frozen mesh inversions near contact and documents [ordinary f32 failures](opening-replay.md#ordinary-meshes) on rotated parts.
- The [clearance study](roof-clearance.md) verifies local derivatives and edited STEP on narrow through cuts.
- The [steep roof study](steep-cuts.md) verifies shared outer edges on trimmed graphs.
- The [sliding normal study](sliding-normals.md) compares a direct reverse pass with forward derivatives and fresh geometry on moving trims.
- The [through-cut study](roof-cuts.md) checks derivatives, moving normals, rotations and edited STEP on roofs with square and circular openings.
- The [bicubic block study](bicubic-block.md) verifies editable freeform roofs, edge sampling, pose stability and STEP. It also records a through-cut derivative failure.
- The [loft motion study](loft-motion.md) checks analytical derivatives, edited STEP and the cost of changing multiple parameters.
- The [loft safety study](loft-sections.md) verifies rejection of collapsed sections and records the original derivative failures.
- The [spline scale audit](spline-scales.md) checks the parameter scale fix, native derivatives and edited bicubic STEP solids.
- The [coaxial bore study](coaxial-difference.md) checks inward walls, complementary volumes and fitted STEP edits.
- The [coaxial cylinder study](coaxial-torus.md) checks curved trims and radius recovery from measured volume.
- The [subtraction study](torus-difference.md) adds complementary cuts, near-tangent limits and a comparison of mesh derivatives with analytical velocities.
- The [axial torus evaluation](axial-torus.md) covers construction, moving rims, STEP and held-out checks.
- The [plane and torus evaluation](torus-planes.md) tracks wrong solids, explicit refusals and supported operations separately.

**[Shallow cone recheck](shallow-cones.md) passes all ten programs**, including the four failures below. The original comparison and its recorded outputs remain available for regression analysis.

## Baseline at `b84d0d14`

| CPU check | Result | Evidence |
| --- | --- | --- |
| Python tests | 28 passed, 5 CUDA tests skipped | [Test suite](../../tests) |
| Revolved solids and controls | 30/30 mesh and STEP cases passed, including all 21 full revolutions | [Recheck data](revolved-b84d0d14.json) · [Original failure](revolved-solids.md) |
| Cup derivatives | 42/42 parameter rows passed across three scales and both internal and external pose | [Reproducer](../../scripts/validate_revolved_solids.py) |
| Moving revolutions | Analytical projections passed on all ten programs. Four exceeded the finite difference tolerance. | [Round 264](occt_inner/fixtures/turn264.md) · [CPU recheck](turn-chart-b84d0d14.json) |

The first geometry comparison checks STEP reimport as one valid solid, volume and centroid. It also checks mesh mass properties. It cannot certify arbitrary surfaces or prove that a fitted model matches a photograph. For a new part, reimport both the fitted and edited exports and check feature placement as well as validity.

## Reproduce on Linux

Use the [CPU setup](../../README.md#cpu-quick-start) from the repository root. The recorded run used Python 3.12.14, CPU PyTorch 2.16.0 and CadQuery 2.8.0. Each JSON records the extension hash. Write new results under `target/` to preserve the committed experiments.

```bash
mkdir -p target/review
python scripts/validate_revolved_solids.py target/review/revolved.json
PYTHONPATH=validation/occt_inner RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 python - <<'PY'
from pathlib import Path
import shutil
import turn_chart

out = Path("target/review")
shutil.copyfile(turn_chart.OUT / "turn_rates264.json", out / "turn_rates264.json")
turn_chart.OUT = out
print("All chart checks passed:", turn_chart.run("264"))
PY
```

The first script should exit successfully. The chart prints `False` at `b84d0d14` and `True` after the shallow cone fix. Inspect the per-case results in `target/review/turn_chart264.json` to distinguish threshold failures from exceptions.
