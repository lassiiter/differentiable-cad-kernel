# Kernel development checkpoint

Resume on `codex/kernel-development`. Check both remote branches, the
local diff and installed extension before editing. Read
[KERNEL_GOAL.md](../../KERNEL_GOAL.md), [AGENTS.md](../../AGENTS.md),
the [v1.136 matrix](../kernel-targets.md) and the latest results. The owner
has authorized pushing each verified checkpoint to both
`codex/kernel-development` and `main`. Preserve intervening commits and
verify that both remote branches point to the same checkpoint.

## Latest checkpoint

[Round 136](slot-moments.md) uses `9f5c3d1cd` for the kernel and
`b74ee8448` for replay. See the [manifest](slot-moments/manifest.json)
and [commands](slot-moments.md#reproduction). Run
`PYTHONPATH=tests python scripts/validate_slot_moments.py docs/results/slot-moments`.
All 304 programs pass first moments and paired STEP. Preserve
the 28 clearance successes and 28 construction errors. Side-wall
crossings remain open. Rust passed 1,230 with four ignored.
Python passed 1,103 with 18 skipped. The optional run passed
113. GPU and production kernel parity remain unverified.

The [adOCCT comparison](adocct.md) at `122a57748` confirmed all 400
dcad first-moment and gradient cases. adOCCT matched 200/208 continuous
inertia cases and built all eight wall-crossing solids. Four of those
crossings passed the volume gradient check. Preserve both construction
orders when repeating the comparison. The benchmark is optional.

## Next milestone

1. [Continuous centroidal inertia](../kernel-targets.md#continuous-centroidal-inertia).
   Extract [inertia136.py](slot-moments/inertia136.py.gz),
   `sections.py.gz` and `contact.py.gz` from [Round 134](clip-clearance.md)
   plus [original](slot-moments/after/original.json.gz) and
   [confirmation](slot-moments/after/confirmation.json.gz) JSON files
   to one directory. Run
   `PYTHONPATH=tests:scripts python path/to/inertia136.py path/to/inertia136.json`.
   The 208 formulas use centered second moments, xx, yy, zz,
   xy, xz and yz inertia components. Compare all rates. Extend
   the [section flux](../../crates/dcad-core/src/seed/plate/trimmed.rs)
   with position products in the moving midplane. Start with
   the slot families. Preserve existing plate and simulation
   interfaces. Track costs separately. Reserve seed 137218 until
   the method is fixed.
2. The blind rotation result is limited to a single complete
   cylinder with ample cap clearance. Preserve the previous
   invalid inputs, partition boundaries, angular variation and
   early failed trial. More general trims, cost of dense grids,
   deeper histories and noisy recovery remain open.
3. Keep the optional joined measurements and mesh slopes
   separate. The initial and reserved cohorts are regression
   data. Coarse slope bias, ordinary near-contact misses and
   the 32 fresh mesh switches remain open.
4. Track explicit material correspondence for more general
   surfaces and Boolean features. The line prism flag relies
   on intact plane order and origin motion. Do not infer it
   from locally flat faces alone.
5. [Fresh mesh stability](../kernel-targets.md#fresh-tessellation-and-local-motion)
   remains open. All nine cost alternatives moved switches to
   earlier stocks. The solver guard protects the loss and leaves
   geometry unchanged. Retain the two strict failures on stock 7,
   the wider screens and the 180 passing radius cases. Prefer an
   explicit material correspondence strategy over more cost tuning.
   Keep seed 375219 for a new tessellation candidate. The [layout
   tests](../../tests/test_mesh_layout.py) currently use the actual
   stock 7 flip to exercise rollback. Preserve that coverage when
   changing the tessellator.
6. Deeper histories, general curved Boolean
   operations, multi-step recovery, thin axial gaps and external
   parity remain open. CUDA and nvdiffrast are needed for the GPU
   checks.

## Earlier results

- [Round 135](clip-moments.md) integrates all 1,288 previous
  intersection cases, 96 tilted programs and 144 noiseless fits.
  Preserve ambiguous vertex motion refusal at endpoint contact
  and the earlier 188 cut Jacobians.

- [Round 134](clip-clearance.md) closes all 1,120 fine edits.
  Keep 560 bounded endpoint checks, 156 large translations and
  1,024 passing STEP pairs. The other 96 refuse short edges.

- [Round 133](arc-contact.md) restores all 168 exact contacts and
  validates 336 nearby edits. Preserve the two-sided vertex
  motion diagnostic and frozen plan checks.
- [Round 132](chord-intersections.md) restores 60 transverse
  placements. Preserve the 156 expanded and edited profiles,
  108 clearance cases, 1,872 small edits and 156 invalid reuses.
- [Round 131](intersection-volumes.md) restores 86 semicircles and
  118 offset chords. Preserve the 258 station checks, 1,032 bounded
  edits and ten large-step refusals.
- [Round 130](step-notches.md) restores all 232 single openings
  and all 88 pairs in the default reader. Preserve both export
  paths and all original control records.
- [Round 129](slot-clearance.md) restores 16 gap gradients.
  Keep 160 pairs, 32 STEP imports, 48 clearance edits and 132
  contact controls. Eight f32 conversions require higher precision
  or a local frame.
- [Round 128](cap-indexing.md) restores all 496 development pairs.
  The 16 slots from seed 973417 passed 160 pairs and 160 STEP
  imports and now serve as regression data. The extra angular
  screen retains 36 changes of cap indexing.

- [Round 127](slot-replay.md) restores all 12 measured slot
  derivative errors and 13 angular biases. Preserve 64 one-sided
  probes per mode, 80 edited solids, 160 STEP imports and the
  900 depth and 96 transition records.

- [Round 126](depth-slopes.md) restores all 56 translation
  misses on the deeper openings and locates 14 mismatched slot
  endpoints.

- [Round 116](chord-wall.md) restores 22 smooth endpoint
  comparisons and all 288 whole meshes.

- [Round 115](arc-partitions.md) restores the last three
  captures and 57 one-sided edits at sketch junctions.

- [Round 110](weld-corners.md) recovered 40 native derivatives
  and 16 STEP volume checks by preserving planar corners.

- [Round 109](corner-incidence.md) restored 46 derivatives
  by excluding nonincident cylinders at planar corners.

- [Round 108](chord-motion.md) recovered 46 mesh rates
  by keeping the true corner over an edge subdivision.

- [Round 107](chord-endpoint.md) fixed 37 exact contacts.
  Both STEP paths now have positive volume on all 46.

- [Round 106](partial-gaps.md) restored nine open meshes.
  71/84 overlaps pass and all six exact tangencies refuse.

- [Round 105](stock-trim.md) restored seven openings for
  98 continuous cuts. A larger sweep passed 62/84 overlaps.

- [Round 104](trimmed-moments.md) added continuous moments
  and first derivatives for 91 through cuts with one chord.

- [Round 103](wall-crossings.md) restored 11 of 12
  crossing cuts and 42 of 48 nearby cuts. Mesh volume
  derivatives still miss the shallowest crossings.

- [Round 102](wall-clearance.md) restored gradients on all
  14 near-wall placements with positive clearance. The
  half-disk study reached 188 of 246 passing motion pairs.

- [Round 101](cap-motion.md) corrected all 60 moving stock
  vertices. Half-disk motion improved from 128 to 176 of 246.

- [Round 100](half-disk.md) restored the exact diameter
  endpoints on split half disks. All 82 STEP checks passed.

- [Round 99](arc-phase.md) restored angular motion of shared
  cylindrical edges. All 85 stable slot pairs and 24 tilted cases
  pass. The half-disk STEP failures led to Round 100.

- [Round 98](arc-seeding.md) replaced two local probes in each
  of 16 slot programs. All 160 edited STEP imports pass.

- [Round 97](slot-incidence.md) restored through-slot radial motion
  across 41 angles and 42 finer probes. Four of 40 very close
  probes still encounter a topology change. Recheck the
  [timings](slot-incidence.md#cost-and-tests) after further changes.

- [Round 96](stepped-cavities.md) restored 16 counterbore
  moment requests. Blind and stepped holes passed 376 builds,
  752 STEP imports, 768 pairs and 16 noiseless fits. Keep seeds
  963481 and 963527 for regression.

- [Round 95](mounting-rims.md) verified 48 regular mounting
  patterns, 468 builds with three finishes, 936 STEP imports
  and 648 derivative pairs. Keep seed 953241 for regression.

- [Round 94](arc-clearance.md) fixed three wrong-volume STEP files.
  All 70 untreated programs and 980 derivative pairs pass. Of
  252 checks with expanded openings, 44 still require a fresh
  capture at tight clearance. Preserve the sensitivity study,
  48 replay checks and seed 943103 as regression data.

- [Round 93](corner-trims.md) preserved bounded corner trims
  on 72 programs with one or four openings. Keep the 47 placement
  cases and real contact screen. Seed 932119 is regression data.
- [Round 92](pattern-rims.md) restored one treatment after three
  cuts. The 540 builds, 1,080 STEP imports, 840 derivative pairs
  and 528 clearance and selection checks passed. Preserve the
  earlier mass and yaw failures. Seed 923021 is regression data.
- [Round 91](plate-finishes.md) restored mixed rim and exterior
  treatments on a single-hole plate. Both orders passed 336 builds,
  672 STEP imports and 576 derivative pairs. Of 48 edits near a
  corner, 16 replayed and 32 needed recapture. Seed 913007 is
  now regression data.

- [Round 90](stock-rotation.md) restored blind drilling under stock
  rotation. All 1,056 builds and 864 STEP imports passed. Seeds
  903113 and 903117 are now regression data.

- [Round 89](inclined-tips.md), protocol `cb7706ac`, initial
  partition `80336d44`, rotation study `14e8b3ae`, signature
  repair `b620e08b`, checker `b06bf0bb`. The blind cut now
  uses initial cylinder dimensions for small lateral edits.
  The canonical stock junctions also participate in the signature
  after two missed replays with unchanged loop counts. All
  192 margin decisions, 384 tip pairs, 304 earlier pairs and 64
  reserved comparisons pass. The new seed 893009 is regression
  data. Rust passed 1196 with four ignored. Python passed 583
  in the idle rerun after a mug timing miss, with 13 optional
  joined checks and five GPU checks skipped.
  See [commands](inclined-tips.md#reproduction) and
  [manifest](inclined-tips/manifest.json).

- [Round 88](blind-sampling.md), protocol at `0b4b4223`, first
  candidate `6bfa6ad1`, final native `5331177e`, tests and
  checker `d6ad1183`. The explicit `stock.blind_drill(tool)`
  retains layout, position and split-normal replay for all 304
  planned local pairs, 96 size tests and 84 STEP checks.
  Ordinary subtraction remains adaptive. Both seeds 882527 and
  882611 are regression data. The additional inclined screen
  passes 71/72 pairs. [Commands](blind-sampling.md#reproduction)
  and [manifest](blind-sampling/manifest.json) include 1196 Rust
  passes, four ignored, 576 Python passes and 18 skips. The final
  focused run passed 34 tests including an extra disjoint cutter.

- [Round 87](drilled-chain.md), protocol `27da7e55`, native
  `f2de5be8`, angular motion `723346e2`, checks `a6277f56`.
  Finishing one straight edge of a vertically rounded drilled
  plate follows the closed cap perimeter. All 48 histories passed
  336 builds, 672 STEP imports, 576 derivative pairs and 140
  boundary decisions. Seed 872431 is regression data. Eight
  additional yaw programs pass after preserving the bore phases.
  [Commands](drilled-chain.md#reproduction) and
  [manifest](drilled-chain/manifest.json) include the CPU tests.
  Rust passed 1196 with four ignored. Python passed 569 with
  13 optional joined checks and five GPU checks skipped.

- [Round 86](drilled-edges.md), protocol `6ac64346`, native
  `85d28eee`, driver `dc5fb52e`, timing `43fdc705`. Exterior
  cap edges on sharp plates now use one exact strip. All 48
  histories passed 240 builds, 480 STEP imports, 480 directional
  pairs and 112 web decisions. Seed 862193 is regression data.
  [Commands](drilled-edges.md#reproduction) and
  [manifest](drilled-edges/manifest.json) record 1196 Rust passes
  and four ignored. Python passed 563 after an initial timing
  miss on patterned bars. Five GPU and 13 optional joined
  checks remain skipped.

- [Round 85](paired-finishes.md), protocol `25b0d099`, native
  `ed9f934c`, moving selectors `4927ad75`. All 64 paired histories
  passed 576 builds, 1152 STEP imports, 896 derivative checks and
  168 web checks. Moving the pick with the radius reproduced all
  224 reserved probes. Seed 851963 is now regression data.
  [Commands](paired-finishes.md#reproduce) and
  [manifest](paired-finishes/manifest.json) include CPU results.
  Rust passed 1195 with four ignored. Python passed 557 with 18
  skips including five GPU and 13 optional joined checks.

- [Round 84](plate-moments.md), protocol `6c480d8e`, native
  `7aeb429b`, driver `2a88cc75`, timing `db8344f5`. Continuous
  volume and first moments recovered all three dimensions on
  16 plates at both resolutions. All 64 STEP reimports and 256
  directional probes passed. Seed 841073 is now regression
  data. [Commands](plate-moments.md#reproduction) and
  [manifest](plate-moments/manifest.json) include the CPU checks.
  Rust passed 1195 with four ignored and Python passed 552
  with 18 skipped. GPU and optional joined checks remain open.

- [Round 83](bore-orders.md), native `3ffd79ea`, protocol
  `3fee8dbd`, driver `324cf856`. All 24 histories of two
  independent through holes and one finish passed including
  168 builds, 336 STEP imports and 192 directional checks.
  Keep seed 836927 as regression data. The synthetic recovery
  study misses intended volume even when the mesh objective
  converges. [Commands](bore-orders.md#reproduction) and
  [manifest](bore-orders/manifest.json) include the CPU checks.

- [Round 82](bore-finishing.md), native `cd9cf765`, driver
  `57c971bb`. A single intact through bore now supports
  analytic chamfers and fillets on either cap. All 120
  builds, 240 STEP imports, 144 derivative pairs and 32
  density checks passed. Use seeds 811303 and 821097 as
  regressions. [Commands](bore-finishing.md#reproduction)
  and [manifest](bore-finishing/manifest.json) include the
  failed prototypes, limitations and CPU checks.
- [Round 81](bore-rims.md), native `e4046bd5`, protocol
  `62e36048`. The shared nearest-edge calculation removes
  eight wrong operations. All 16 bore finishes refuse.
  Exterior blends after drilling remain faceted on sharp
  stock and refuse on rounded stock. See the
  [reproduction](bore-rims.md#reproduction) and
  [manifest](bore-rims/manifest.json). Rust passed 1,194
  with four ignored, Python 516 with 18 optional skips.
- [Round 80](helix-layout.md), native `dc5a54b2`, survey
  `ac63051a`. The 240 edits and 120 helix derivative pairs
  pass, as do the 28 operation examples and 56 variations.
  Keep seeds 801483 and 807024 as regression data. The denser
  helix raises forward and reverse cost by 27% and 25%.
  See [commands](helix-layout.md#checks-and-reproduction)
  and [manifest](helix-layout/manifest.json).
- [Round 79](helix-clearance.md), native `9d8ca4b0`, protocol
  `84ab74e7`. All 14 unsafe sweeps refuse capture and export.
  All ten clear STEP imports pass OCCT self-intersection and
  volume checks. Keep seed 791483 as regression data. See
  [reproduction](helix-clearance.md#reproduction) and the
  [manifest](helix-clearance/manifest.json).
- [Round 78](drill-stations.md), native `feb4994c`, protocol
  `b77f8623`. Stable station pairing restores 8/8 switched
  edits, passes all 183 two-row angle derivatives and preserves
  all 84 layouts across the original boundary. The previous
  and new draws each pass 512/512 motion checks. Keep seeds
  772091 and 781307 as regression data. See [reproduction](drill-stations.md#reproduction)
  and the [suite manifest](drill-stations/suites.json).
- [Round 77](drill-angles.md), native `de838990`, protocol
  `74b58bd2`. All 16 regular oblique refusals recovered. The
  default two rows pass 138 STEP imports, 960/960 original
  and 504/512 independent motion checks. Keep seed 772091
  as regression data. See [reproduction](drill-angles.md#reproduction)
  and the [suite manifest](drill-angles/suites.json).
- [Round 76](drill-crossings.md), native `3101e2ed`, protocol
  `64ccc9fd`. The two perpendicular through holes pass all
  38 regular orders, 114 STEP imports and 1,064 motion checks.
  Seed 762164 is now regression data. See the
  [commands](drill-crossings.md#reproduction) and
  [suite manifest](drill-crossings/suites.json).
- [Round 75](drill-frames.md), native `867bc6ca`, protocol
  `b5444cc2`. All 128 separated drilling orders and all 672
  four-hole motion checks pass, including the independent
  sample. All 112 original paired captures match. Keep
  seed 752164 as regression data. See the [commands](drill-frames.md#reproduction)
  and [suite manifest](drill-frames/suites.json).
- [Round 74](drill-order.md), native `ff6d1e49`, repaired
  twelve incorrect exports, passing all 34 phase checks
  and 24 randomized orders. Keep seed 741253 as regression
  data. Retain the earlier 292 signed layout changes.

- [Round 73](parallel-drills.md), native code `b4f90d3d`,
  recovered eight parallel histories. The two-drill checks
  passed 112 captures, 4,704 directions, 9,408 edits and
  280 STEP imports. Seeds 731942 and 737425 are public.

- [Round 72](shallow-motion.md), code `822f5628`, passed
  96 radius slopes, recovered 23 refused edits and verified
  250 STEP imports, 2,200 directions and 4,400 edits. Retain
  seed 721946 and the eight parallel refusals as history.

- [Round 71](blind-clearance.md), code `fc31f33b`, restored
  32 clear floors, rejected 48 contacts and clips and passed
  880 STEP imports and 7,744 directional checks. Seed 719023
  is regression data.
- [Round 70](blind-drill.md), code `4ce9ab0d`, restored 24
  inclined blind cuts and passed 520 posed STEP imports and
  4,576 directional checks. Seed 705341 is regression data.
- [Round 69](finite-drill.md), code `26ab305a`, restored
  16 finite through-cuts and closed 24 open meshes. All 280
  STEP imports and 2,464 derivative checks passed. Seeds
  678259 and 684903 are regression data.
- [Round 68](inclined-drill.md), code `998b1edb`, restored
  24 inclined cuts and 13 near-perpendicular exports,
  passed 338 STEP imports and 2,232 derivative checks.
  Seeds 420681 and 965037 are regression data.
- [Round 67](cross-diagonals.md), code `57c93780`, stabilized
  all 96 graded strip edits, retained seam motion and passed
  three 128-placement checks. The inclined baseline refused
  24 cuts.

- [Round 66](cross-correspondence.md), code `9c095a2d`,
  restored all 960 wall edits and 64 scaled edits. Half
  of 96 additional edits still switched diagonals.

- [Round 65](cross-wall.md), code `f26f882f`, restored the four
  refused through-drills and eight scaled STEP imports. All 180
  positive-wall imports passed but 40 signed edits changed
  triangle indices or B-rep signature.
- [Round 64](cross-layout.md), code `b3a94578`, stabilized the
  16 aligned radius stencils and restored two refused edits.
- [Round 63](cross-motion.md), code `51eb0139`, restored motion
  of 88 comparable radius stencils and passed 512 combined
  gradient checks including 384 previously reserved.
- [Round 62](cross-drill.md), code `933f9e7f`, fixed four
  transverse STEP failures. All 90 accepted imports passed.
- [Round 61](joined-volume.md), code `b434e382`, added continuous
  volume and its native gradient to the optional joined handle.
  All 17,464 directional checks passed.
- [Round 60](joined-api.md), code `b9ba0bbc`, admitted
  all 128 placement variants and matched 3,136 columns.
- [Round 59](joined-reserved.md), frozen candidate `439b926d`,
  passed 128 height fits and 3,776 native direction checks.
- [Round 58](joined-integrated.md), driver `ad945580`, passed
  464 development height fits and 928 STEP imports.
- [Round 57](joined-solver.md), solver `aaf27426`, recovered
  96 targets on retained handles and exported valid STEP.
- [Round 56](joined-torch.md), code `b83d8833`, matched
  all 928 PyTorch mesh and gradient states and 232 STEP imports.
- [Round 55](joined-program.md), code `9b5056f1`, matched
  all 10,904 program fields and 1,856 directional checks.
- [Round 54](joined-capture.md), kernel `eb39d084`, verified
  immutable trial handles, 13,688 native fields and 232 STEP
  imports after dropping the parent.
- [Round 53](joined-stock.md), kernel `c35df062`, passed
  3,480 native stock directions and 1,740 fine volume slopes
  on the borrowed mesh.
- [Round 52](joined-stock-screen.md), kernel `cfe290cb`,
  recorded 3,828 compatible edits and 116 changes to the
  subdivision count per resolution. Independent fresh mesh
  differences confirmed the coarse fillet bias.
- [Round 51](joined-placement.md), kernel `cfe290cb`, passed
  10,208 tool and pose directions and matched fresh vertex
  positions at all 928 states. Five fresh layouts per resolution
  changed after editing a drill radius.
- [Round 50](joined-gradients.md), kernel `910f4c66`, passed all
  5,568 tool directions. Ordinary differences missed 968 of 2,784
  probes per state and resolution near contact.
- [Round 49](joined-replay.md), kernel `1b20a8c4`, retained
  5,568 indexed edits and refused all 122 known inversions.
  Rounding residuals exceeded the slope target on 2,112 pairs.

- [Round 48](joined-caps.md), kernel `35da674f`, preserved
  layout on 4,224 signed edits. A separate angle test still
  changed 104 layouts, all recoverable with retained indices.

- [Round 47](joined-bores.md), experimental kernel `06b27b0b`,
  reader `972e0cb5`, passed 112 STEP imports and 672 local
  derivative directions. Cap connectivity changed on 272
  signed edits. Only 32 programs passed the combined gate.

- [Round 46](bore-web.md), kernel `1b5c82af`, protected
  56 separate bore pairs through 5,264 signed edits and
  112 native volume gradient checks. It refused four
  tangencies and 56 unresolved overlaps before capture and STEP.
- [Round 45](blend-contact.md), kernel `315cb3ae`, protected
  exact mode from two straight trim chords, corrected native
  velocities on nearby rims and passed 1,440 signed edits.
  Tangencies and crossings into a side blend remain unsupported.

- [Round 44](two-drilled-rounds.md), verified kernel `d06b3e95`,
  passed 132 STEP imports, 132 native gradients and 6,336 signed
  edits for two separate bores in rounded stock. The wider stock
  exposed two invalid trims where a bore entered a side blend.

- [Round 43](drilled-rounds.md), candidate `ead54831`, frame
  repair `bfe17df5`, baseline `7579faf0`. All 96 STEP imports,
  96 native gradient calls, 3,456 signed edits and 48 fine slope
  checks passed with one clear hole in rounded stock. Of 48
  coarse meshes 16 missed 1%. Seed 814327 is regression data.
  See [commands](drilled-rounds.md#reproduction) and
  [suites](drilled-rounds/suites.json).

- [Round 42](box-blends.md#selective-box-fillets-with-native-motion),
  kernel `42116adc`, candidate `07c7cdb9`, baseline `8e0f0960`.
  All 150 imports, 150 gradient calls, 5,400 signed edits and 85
  refusal cases passed. All 75 fine slopes passed and all 75 coarse
  settings missed 1%. Seed 731965 is regression data. See
  [commands](box-blends.md#round-42-reproduction) and
  [suites](box-blends/select-suites.json).

- [Round 41](box-blends.md#whole-box-fillets-with-native-motion),
  kernel `e6f96101`, frames `307e7935`, baseline `b72d5b89`.
  All 152 imports, 152 native gradients, 5,472 signed edits and
  104 refusal cases passed. Seed 256901 is regression data.
  See [suites](box-blends/round-suites.json).

- [Round 40](box-blends.md#all-edge-box-chamfers-with-native-motion),
  kernel `6cf6ef4e`, local guard `88f23378`, protocol `209c2a26`.
  Both chamfer entry points passed 200 imports, 200 native
  gradients, 7,200 edits and 152 refusal cases. Seed 429743
  is regression data. See [suites](box-blends/all-suites.json).

- [Round 39](box-blends.md#selective-chamfers-with-native-derivatives),
  kernel `4f62dfe5`, protocol `0ebd1e8c`. All 150 STEP imports,
  150 native gradients, 5,400 edits and 25 controls passed.
  Fixing the cap fan resolved 130 index changes. Seed 593821
  is now regression data. See [results](box-blends/suites.json).

- [Round 38](array-base.md), kernel `471177a2`, protocol
  `4315043b`. All 42 reproducers, 13,696 signed edits,
  208 STEP imports, 272 overlap controls and 3,072 well-spaced
  edits passed. Seeds 681229 and 827403 are regression data.
  The six-bore 24-segment capture and reverse timings increased
  by 7.5% and 12.2%. See the [archive](array-base/).

- [Round 37](array-dividers.md), kernel `56b7eb2b`, protocol
  `1b6cd7ff`, baseline `adc8d927`. Independent pairs on a shared
  line now capture on all 112 original settings, up from 46.
  All 144 STEP imports and 176 overlap controls passed. Of 9,088
  signed edits, 30 switched diagonals and two cycled a triangle.
  All failures were in seed 285107. See the [archive](array-dividers/).

- [Round 36](array-spacing.md), merged kernel `f7902ed9`, candidate
  `06cd092b`, protocol `07a819bc`, baseline `dd02e0a7`. Ordinary
  array meshes passed 80/80, up from 62/80. All 1,728 local
  edits passed on the 36 available captures. Seed 716493 is
  regression data. See [results and costs](array-spacing.md#cost).
- [Round 35](bore-arrays.md), kernel `dd02e0a7` against
  `7e13bc27`, protocol `77038530`, first candidate `9b6ed52c` and
  rotation test `f8784e4d`. The roof Boolean now accepts longer
  histories and the derivative rule propagates all previous circular
  supports. All 32 well-spaced arrays passed, with 64 STEP imports
  and no numerical seeding. Seed 628341 is now regression data.
  The largest scaled volume derivative error at 48 segments was
  0.001124. Rust passed 1,156 tests with four ignored. Python passed
  266 with five CUDA and nvdiffrast skips.
  See [commands and limitations](bore-arrays.md#reproduction)
  and [raw results](bore-arrays/). Audit committed data with
  `python scripts/check_bore_arrays.py docs/results/bore-arrays`.
- [Round 34](staggered-roofs.md), kernel `b0df4c34` against
  `d9e377d2`, first candidate `2371a05f`, protocols `310528a1`
  and `fe72491a`. A moving row and a diagonal patch can now share
  one rim. Matching strips by material order also stops the two
  edit failures exposed after the first candidate. Seeds
  517249 and 870413 are now regression data. All 128 captures,
  64 STEP cases, 76 angular boundaries, 1,152 signed edits and
  1,344 derivative checks passed. Some mesh slope errors increased.
  Keep the 3,984 earlier edits, guard checks and footprint audits.
  Rust passed 1,156 tests with four ignored. Python passed 256
  with five CUDA and nvdiffrast skips.
  See [reproduction](staggered-roofs.md#reproduction) and
  [raw evidence](staggered-roofs/). Audit with
  `python scripts/check_staggered_roofs.py docs/results/staggered-roofs`.
- [Round 33](three-bore-base.md), kernel `90ed55e0` against
  `7e3d0a20`, tests `7fcfddd9` and `5d872690`, first candidate
  `d7fd40fa` and second protocol `e643eeae`. Fixed opposing
  quarter stations stabilize the sampled planar base. The nearest
  station alternative introduced 74 switches across 76 angular
  bisectors. The final version restored all prior layout passes
  and left two pre-existing roof refusals. All 3,984 signed edits,
  112 derivative probes and 72 optimizer trials passed. All 384
  footprints retained identical positions and non-base geometry.
  Seeds 839167 and 638021 are now regression samples. Rust passed 1,156 tests
  with 4 ignored. Python passed 239 with five CUDA and nvdiffrast
  skips.
  See [commands and environment](three-bore-base.md#reproduction)
  and [raw evidence](three-bore-base/). Check committed results
  with `python scripts/check_three_bore_base.py docs/results/three-bore-base`.
- [Round 32](prism-stations.md), kernel `78659129` against
  `a32443f1`, first fix `0862329d`, tests `e2a9b361` and
  `92cc71b3`. Direct line extrusions now retain plane origin
  motion to locate nearly collinear vertices. The small holed
  cap path excludes diagonals that create slivers at f32 precision.
  All 147 sliding cases and 972 signed edits passed, up from 36
  passing cases. Both endpoints passed independent loads. All
  600 cap checks, 3,096 prior edits, 144 STEP imports and 3,816
  ordinary mesh checks passed. Seeds 683729 and 462113 are now
  regressions. Rust passed 1,156 with four ignored. Python passed
  236 with five CUDA and nvdiffrast skips. See the [commands](prism-stations.md#reproduction)
  and [reports](prism-stations/). To check saved evidence run
  `python scripts/check_prism_stations.py docs/results/prism-stations`.
- [Round 31](prism-motion.md), kernel `a446a7f6` against `1716dbfb`,
  protocol `a838e762`. The verified line extrusion path differentiates
  normalized frames, polygon loops, caps and walls. All 72 programs
  passed three settings without probes. At 1e-8 the maximum absolute
  volume gradient error fell from 1.68e-5 to 4.55e-13. All 3,096
  signed edits, 144 STEP imports and 3,816 ordinary mesh checks
  passed. Seed 134259 is now regression data. Arcs still use local
  probes. Two prior historical differences remain unchanged.
  See the [commands](prism-motion.md#regressions-and-reproduction)
  and [reports](prism-motion/). Rust passed 1,155 tests with four
  ignored. Python passed 232 with five CUDA and nvdiffrast skips.
- [Round 30](polygon-caps.md), kernel `b47a1c7c` against `b29cdeb8`,
  native protocol `7d232295`, chain repair `2c4044b0` and directed
  front `aa3f862b`. All 2,064 signed extrusion edits retain closed
  meshes and stable indices, up from 1,214. All 2,760 ordinary mesh
  checks and 96 STEP imports passed. Seed 921463 is now regression
  data. The small-cap path handles up to 64 stations. All six web
  reports and 17/19 earlier opening reports match. Two historical
  equality checks fail on a one-step rounding difference and an
  extra centroid subdivision. Keep these [controls](polygon-caps.md#regression-checks)
  visible. Rust passed 1,155 tests with four ignored and Python
  passed 227 with five GPU skips. See the [commands](polygon-caps.md#reproduce)
  and [reports](polygon-caps/).

- [Round 29](narrow-web.md), kernel `0055fe39` against `09e5272e`,
  protocol `21b011bd`, first candidate `6114aba6`. Ordered pairs of
  rim stations replace the center of a thin divider. Match fractional
  progress on the surrounding strips. All 960 earlier edits, 1,872
  sweep edits and 112 derivative comparisons passed. All 44 optimizer
  proposals at the prior switches took full steps. Seed 295817
  improved from 372/384 to 374/384. Ten base switches remain on
  stock 15, all caught by the layout guard. This seed is now
  regression data. The worst mesh volume slope errors against the
  solid increased about 11–12%. See [commands](narrow-web.md#reproduce)
  and [reports](narrow-web/). The 66 ordered
  three-bore tests and 19 earlier reports passed. Rust passed
  1,152 tests with four ignored. Python passed 221 with five GPU
  skips.

- [Round 28](moving-divider.md), kernel `c0d61045` against `cf8a7aab`,
  protocol `e4ba38f6`, confirmation protocol `328b94e2`. A squeezed
  three-bore separator follows the midpoint of opposing rim stations.
  All 192 original edits, 112 motion checks and 384 edits of seed
  418753 passed after two repair trials. The additional seed 760231
  improved from 346/384 to 373/384, including 32 gains, six persistent
  failures and five regressions. All 11 failures change connectivity
  despite aligned vertices. The optional layout check protected all
  11 one-step proposals. Both seeds have been used.
  The 66 three-bore cases and 19 historical opening reports passed.
  Rust passed 1,152 tests with four ignored. Python passed 217 with
  five CUDA skips.
  See [commands](moving-divider.md#reproduce) and [reports](moving-divider/).
- [Round 27](three-bores.md), kernel `dd35b50a` against `520ea4e5`,
  protocol `b74c2dde`. A third separate through bore on a bicubic
  block now passes 18/18 ordered development cases, up from 0/18.
  The first candidate `602d7ba2` and final revision passed all 48
  orders from seed 871423. Treat it as regression data from now on.
  All 132 edited and original STEP checks and the corresponding direct
  OCCT reference cases passed. No local probes or fallback parameters
  were needed for the 16 motion directions. All eight extra static
  spacing cases passed after fixing the grid. Eight of 192 tight
  edits still move a fresh divider despite stable indices.
  Rust passed 1,152 tests with four ignored. Python passed 212 with
  five CUDA skips. The 71 historical reports include one intentional
  change to the single-bore face count in the native diagnostic.
  See [commands](three-bores.md#reproduce) and [reports](three-bores/).

- [Round 26](shell-planes.md), implementation `6813f061` against
  `923bc532`. Retained open shells with verified planar walls propagate
  offsets without local probes. The 72 selector cases, 384 signed layout
  checks and 24 moving poses passed at each of three probe sizes.
  The non-retained control is deliberately independent. Its full-rebuild
  differences exceed the 1e-7 velocity threshold on 9/24 boxes at
  1e-8 mm before and after. Do not silently replace that control with
  retained seeding. Both seed 683971 and seed 952613 are now regression
  data. Median reverse speed improved 5.25–5.81× on the rotated box.
  Rust passed 1,152 tests with four ignored. Python passed 202 with
  five GPU skips. See [commands](shell-planes.md#reproduce) and [raw results](shell-planes/).

- [Round 23](bore-costs.md), protocol `1db3299d`, kernel `07587a11`.
  The cost of bridging unequal circular openings now accounts for
  projected triangle shape. All 180 radius cases passed, up from 72.
  The worst fresh volume derivative error fell from 11.33% to 0.13%.
  All 3,640 published edits aligned. Of 1,664 new edits, all were
  valid but 40 changed indices on stock 7 of seed 627841. The previous
  kernel aligned all 1,664. The strict motion target remains open.
  All 204 STEP checks and 71 earlier reports passed. Rust passed
  1,149 tests with four ignored. Python passed 188 with five CUDA
  skips. See [commands](bore-costs.md#reproduce) and [data](bore-costs/).
- [Round 22](bore-rows.md), kernel `a7707845`, protocol `ccf53215`.
  The single-bore wall retains the requested number of rows through
  zero lift. Development improved from 8/24 to 24/24. Seed 842639
  passed 144/144, with 28/28 STEP imports across both groups.
  All 84 native mesh checks passed without local probes or fallback.
  The [49 historical rechecks](bore-rows/regressions.json) include
  14 updated reports. The [comparison](../../scripts/check_bore_row_history.py)
  verifies each intended change against the previous evidence.
  Rust passed 1,149 tests with four ignored. Python passed 184 with
  five CUDA skips. See [commands](bore-rows.md#reproduce) and [raw reports](bore-rows/).
- [Round 1](torus-planes.md), code `f8baa8bb`, stopped silent wrong solids
  on 36 unresolved plane crossings and preserved 18 controls.
- [Round 2](axial-torus.md), code `cbb43772`, added intersection of a ring
  torus and a box with one reachable perpendicular face.
- [Round 3](torus-difference.md), kernel `8bdcfd5f`, added torus minus box
  and an indexed grid. Both operations passed 20 development and 48
  reserved evaluations each. The 40 stress cases included 16 refusals.
  Keep the coarse derivative failures and the refined analytical results.
- [Round 4](coaxial-torus.md), kernel `c2563504`, validation `43228da4`,
  derivative optimization `9ffe7b14`,
  adds coaxial cylinder intersection in both orders. All 20 development
  and 48 reserved evaluations passed. The radial stress set had 24 passes
  and 16 explicit refusals. Volume-based radius recovery succeeded on
  12/12 reserved shapes using two grids and 0/12 with one. See the
  [commands](coaxial-torus.md#reproduce) and [evidence](coaxial-torus/).
  Treat published inputs as seen. Run GPU inverse tests when CUDA and
  nvdiffrast are available. General parity remains open.
- [Round 5](coaxial-difference.md), kernel `61fe86e8`, validation
  `e456b65c`, added torus minus a coaxial cylinder. Passed 20/20
  development and 48/48 reserved evaluations, with 24 passes and
  16 explicit refusals on the radial stress set. Two-grid radius
  recovery passed 12/12 reserved cases. The single-grid method passed
  0/12. All 15 earlier reports matched. Rust passed 1,126 tests with
  four ignored. Python passed 110 with five CUDA skips. See
  [commands](coaxial-difference.md#reproduce) and
  [evidence](coaxial-difference/).
- [Round 6](spline-scales.md), kernel `383c7b0b`, validation
  `31e418e3`. Fixed spline basis evaluation, normals, sensitivities
  and scaled STEP exchange. Passed 42/42 development and 192/192
  reserved probes, all eight edited and original transfers and 32/32
  reserved solids through both STEP paths. The [20 rechecks](spline-scales/regressions.json)
  matched. Rust passed 1,131 tests with four ignored. Python passed
  110 with five CUDA skips. [Reproduction commands](spline-scales.md#reproduce).
  General surface trimming, singular frames and the public Python
  freeform API remain open.
- [Round 7](loft-sections.md), kernel `d703a72a`. Eliminated all six
  silent collapsed lofts and passed the off-center development tests.
  Preserved 24/24 regular reserved inputs and refused 24/24 collapsed
  ones before building or exporting a solid. Fixed pairing at large
  translations. Rust passed 1,136 tests with four ignored. Python
  passed 113 with five CUDA skips. All [25 rechecks](loft-sections/regressions.json)
  matched. [Reproduction commands](loft-sections.md#reproduce).
- [Round 8](loft-motion.md), kernel `916ab007`, validation `e39a3e23`
  and `85663681`. Stable line-profile lofts use analytical surface
  motion. Smooth gradients improved from 27/36 to 36/36 with zero
  probes, preserving three surface transitions and nine construction
  refusals. All 8 development and 24 reserved shapes passed, including
  edited STEP, velocities and split normals. Rust passed 1,138 tests
  with four ignored. Python passed 118 with five skips. All 25 prior
  reports and 75 section checks retained their expected outcomes.
  See the [commands](loft-motion.md#reproduce)
  and [regression record](loft-motion/regressions.json). Treat published
  cases as seen. CUDA and nvdiffrast tests remain outstanding.
- [Round 9](bicubic-block.md), kernel `9dc19818`. Added public
  `Model.bicubic_block`, analytical control-net velocities, shared
  boundary samples and stable side triangulation. Passed 6/6 development,
  16/16 regression and 16/16 new confirmation cases with both original
  and edited STEP. Preserve the initial 11/16 result and intermediate
  0/6 pose correspondence result. See [commands](bicubic-block.md#reproduce)
  and [regressions](bicubic-block/regressions.json). All 31 rechecks
  matched, 1,139 Rust and 129 Python tests passed. Four Rust tests were
  ignored and five Python tests require CUDA and nvdiffrast. The STEP
  timing increase in one batch remains unresolved. Treat all published
  cases as regression inputs.
- [Round 10](roof-cuts.md), kernel `6275a6d6`, validation `56309cc4`.
  Added support provenance and fixed square normal motion and circular
  rim rotation. Passed all 12 clearance calls without probes, 4/4
  development and 16/16 reserved cuts and all 40 STEP imports. All
  [35 reports](roof-cuts/regressions.json) matched. Rust passed 1,140
  with four ignored. Python passed 137 with five CUDA and nvdiffrast
  skips. See [commands](roof-cuts.md#reproduce). Wider-range stress
  found outer boundary disagreements on 10 of 32 cuts.
- [Round 11](sliding-normals.md), kernel `b19a6ea9`, protocol `ca9768c4`.
  The analytical normal pullback now transposes the projection once
  per corner. Combined reverse times improved by 12.0–54.5× against
  `6275a6d6` across the four measured workloads. All 20 regression
  and 16 new confirmation shapes passed. All [36 reports](sliding-normals/regressions.json)
  matched, including the wider-range failures. Rust passed 1,141 with
  four ignored. Python passed 137 with five CUDA skips. Treat all
  published shapes as regression cases.
- [Round 12](steep-cuts.md), kernel `91a4257c`, protocol `06dbfbff`.
  Outside edges of marked trimmed graph faces now share samples with
  planar sides. Passed 32/32 regression cuts (previously 22), 32/32
  new independent cuts and all 36 earlier moderate cuts, including
  200 STEP imports. All [35 reports](steep-cuts/regressions.json)
  matched. Rust passed 1,142 with four ignored. Python passed 139
  with five CUDA skips. Square capture at 24 segments cost 17% more
  in the repeat. The wider [lateral sweep](steep-cuts.md#narrow-gaps)
  passed 3/12 on both revisions. Keep all failures and the increased
  fallback gradient errors visible. See [commands](steep-cuts.md#reproduce).
- [Round 13](roof-clearance.md), kernel `0e84701e`, protocol `62bc6153`
  and confirmation seed commit `6eebe6eb`. Lateral cuts improved from
  3/22 to 22/22 with two required refusals. Fixed sample ordering after
  27/32 on the first reserved run, then passed 32/32 regression and
  32/32 confirmation cuts including the 1% derivative gate. All 172
  STEP imports and [42 rechecks](roof-clearance/regressions.json)
  passed. Rust passed 1,143 with four ignored. Python passed 141 with
  five CUDA skips. See [commands](roof-clearance.md#reproduce).
- [Round 14](opening-replay.md), kernel `554a1360`, protocol `f5e5291b`.
  Resolved four frozen replay failures on 12 mm stock. All 256
  independent directions matched. The width sweep produced 16 safe
  refusals and 24 differences from fresh sampling. The ordinary f32
  probe exposed 34/56 failures. All [49 rechecks](opening-replay/regressions.json)
  matched. Rust passed 1,143 with four ignored. Python passed 145
  with five GPU skips. See [commands](opening-replay.md#reproduce).
- [Round 15](rotated-mesh.md), kernel `97003ed4`, protocol `47222ad2`.
  Ordinary f32 assembly passed 56/56 published and 64/64 independent
  cases. Nonpositive projected areas fell from 3,894 to zero across
  1,096,018 roof triangles. Extreme aspect ratios and direct casts
  remain concerns. All [49 reports](rotated-mesh/regressions.json)
  matched. Rust passed 1,144 with four ignored. Python passed 145
  with five GPU skips. See [commands](rotated-mesh.md#reproduce).
- [Round 16](paired-squares.md), kernel `8eedd1ef`, protocol `7829c2b3`.
  Passed all 38 ordered square pairs and 76 STEP imports. All captures
  used native motion without probes. At 0.00002 mm the ordinary meshes
  have incorrect triangle normals. The differentiable path refuses the
  unresolved gap. Rust passed 1,145 with four ignored. Python passed
  148 with five GPU skips on the idle rerun. See
  [commands](paired-squares.md#reproduce).
- [Round 17](mixed-openings.md), kernel `1f4bfdcd`, protocol `c0777d39`.
  Mixed square and disk pairs passed 12 development and 64 independent
  cases. All 152 STEP imports passed. Both native mesh assemblers agree.
  Single-bore meshes can change indices under small lift edits. Rust
  passed 1,146 with four ignored on rerun. Python passed 152 with five
  GPU skips. See [commands](mixed-openings.md#reproduce).
- [Round 18](two-bores.md), kernel `d20eb550`, protocol `6af2e4c0`.
  Axis-separated bores passed 6 development and 32 independent cases
  in both orders with 76 STEP imports and native seeding. The angle
  study refused 8/42. Rust passed 1,147 with four ignored. Python
  passed 156 with five GPU skips. See [commands](two-bores.md#reproduce).
- [Round 19](diagonal-bores.md), kernel `2bac525d`, earlier candidate
  `78a190f7`. Passed all 42 angle cases, 38 ordered motion tests
  and 76 STEP imports. Static stress improved from 23/40 to 40/40,
  with 32/32 additional independent orders. Only 2/6 extra narrow
  motion checks passed. Rust passed 1,148 with four ignored. Python
  passed 168 with five GPU skips. See [commands](diagonal-bores.md#reproduce).
- [Round 20](bore-correspondence.md), kernel `1aaa96c9`, protocol
  `30f9fac9`. Verified station ownership, fixed 312/312 local edits,
  passed 30/32 independent ordered cases and identified four
  orientation refusals. Rust passed 1,148 with four ignored. Python
  passed 175 with five GPU skips. See [commands](bore-correspondence.md#reproduce).
- [Round 21](bore-diagonals.md), kernel `3bc53da0`, protocol
  `4c8400c2`. Resolved four orientation refusals and two rotation
  switches. All 1,976 signed edits on published cases and 140 STEP
  imports passed. Confirmation seed 934817 passed 30/32 ordered
  cases, with four changed layouts on stock 4. Rust passed 1,148 with
  four ignored. Python passed 181 with five GPU skips. See
  [commands](bore-diagonals.md#reproduce).

Muse session 1 (bilinear SSI exact-mode gate) is tracked separately
in draft PR #1 on `muse/kernel-dev`; it is not part of this branch.

## Muse session 2 (2026-12-19): plane-cone exact-mode gate

Branch: `muse/kernel-plane-cone-ssi`, its own draft PR into main
(each improvement gets a new PR; session 1's bilinear SSI gate is
separate in draft PR #1 on `muse/kernel-dev` and is not included
here). Based on main `3e027804`
(Codex rounds through 35; codex branch tip equals main). The session-1
pointer to frozen-replay as next milestone is stale: round 14
(opening-replay) resolved the four frozen replay failures, round 15
closed the rotated f32 class, and seed 971362 was consumed as the
reserved confirmation set and is now regression data. The current
Codex milestone (four-bore spacing/rim identity, frozen.rs) is left
to that loop.

Chosen milestone: close the plane-cone exact-mode bypass, the same
silent-approximation class as session 1. `plane_cone` dispatched with
no mode check: oblique and axis-parallel planes took a fixed
64-ruling marching sampler in exact mode too (no sag bound, open
ellipse seam, narrow hyperbola branches can fall between rulings and
return `Empty` for a real crossing), while plane-torus exact mode
refuses. The pipeline's adaptive `axial_cone_section` rescue only
replaces the sampled curve for axial planes against constant-height
cone bands, and only after SSI returns a sampled curve.

Acceptance criteria, frozen before implementation: exact SSI refuses
sampled plane-cone branches (oblique and axis-parallel) with
`SsiError::Uncertified` in both operand orders; analytic branches
(apex rulings, perpendicular circle/point/empty) unchanged in exact
mode; best-effort still samples; the pipeline axial-band rescue still
serves supported axial cone-band cuts in exact mode (rescue applied
on the refusal path, not only after a sampled curve); regression
tests at SSI unit level and pipeline level; existing suites pass with
no tolerance loosening; CUDA/nvdiffrast checks remain outstanding
(CPU-only session).

Outcome: implemented and verified on base `3e027804`, independent of
PR #1. Exact SSI refuses sampled plane-cone branches
(`SsiError::Uncertified`, both operand orders); analytic apex/circle
branches unchanged; best-effort still samples; axial cone-band cuts
stay exact via the pipeline rescue on the refusal path. Evidence:
[plane-cone-ssi.md](plane-cone-ssi.md). Verification (CPU-only,
extension rebuilt, SHA-256 prefix `07183b67a7f3d977`): Rust
`cargo test --locked` 1,160 passed / 0 failed / 4 ignored; Python
`pytest -q -rs tests` 266 passed / 5 skipped (CUDA/nvdiffrast).
Next concrete action: review/merge decision on this session's draft
PR; general certified conic-section SSI remains open.
