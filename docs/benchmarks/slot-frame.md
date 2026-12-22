# A6 · Inertia of translated slot cuts

At `ecd83056`, seven more of the 146 closed solids meet the 10⁻⁸
mass-property target after STEP exchange. All 119 earlier passes
remain within tolerance. **20 programs still miss**, including
66 and 336. All [438 imports](https://github.com/lassiiter/solidgrad-benchmarks/blob/144b528a0f759bcba9e084c5e09b2115db42bbea/results/architecture/a6-frame-ecd83056/summary.json)
are valid single solids with one shell. Of 337 attempted programs,
191 still fail explicitly at construction.

## Where precision was lost

The previous writer printed 16 significant digits. On these cuts
5,235 of 8,404 vertices changed in at least one coordinate when
parsed as binary64. The largest change was 4.47 × 10⁻⁸ mm.
The [writer](https://github.com/lassiiter/solidgrad/blob/ecd830563adf78198749958264bb0e34f0fe2e94/crates/solidgrad-step/src/writer.rs)
now prints 17 significant digits for 3D points on plane and cylinder
solids with at least one cylindrical face, paired outer trims and
no cylindrical inner loops or same-loop twins. All 8,404 vertices
survived parsing exactly. Every imported vertex had a coincident
native vertex, a one-way nearest-neighbor check. That leaves curve
radii, surface consistency and the original world-space construction
as possible sources of error.

| Measurement | Previous | Current |
| --- | ---: | ---: |
| Programs outside the property budget | 27 | 20 |
| Largest scaled component error | 3.37 × 10⁻⁵ | 2.63 × 10⁻⁶ |
| Program 66, scale 0.001 at 100,000 mm | 3.37 × 10⁻⁵ | 4.44 × 10⁻⁷ |
| Program 336, unit scale at 10⁸ mm | 4.15 × 10⁻⁶ | 1.80 × 10⁻⁶ |
| Programs missing xy, xz, yz respectively | 20, 27, 21 | 14, 18, 20 |
| Bytes across 146 direct files | 3,749,100 | 3,791,835 |

The [exchange check](https://github.com/lassiiter/solidgrad-benchmarks/blob/144b528a0f759bcba9e084c5e09b2115db42bbea/results/architecture/a6-frame-ecd83056/screen.py) measures the real file at
its specified placement. Translate the imported solid back, divide
volume, first moments and centroidal inertia by scale to powers 3, 4
and 5 respectively, then divide each absolute difference by
max(1, |reference|). Compare direct export and captures at 48 and
128 segments. Results match across all three paths. No volume,
first moment or diagonal inertia entry missed. The largest scaled
bounds and volume errors were 2.40 × 10⁻¹⁰ and 2.87 × 10⁻¹⁰.
The [48 nearby placements](https://github.com/lassiiter/solidgrad-benchmarks/blob/144b528a0f759bcba9e084c5e09b2115db42bbea/results/architecture/a6-frame-ecd83056/neighborhood.py) include both
orders of moving and cutting, opposite offsets and a reversed
vertical. The same 16 failed to build and 16 of 32 built cases
missed the property budget. Worst error fell from 3.37 × 10⁻⁵
to 1.86 × 10⁻⁶.

The [shared-circle follow-up](slot-stations.md) traces the remaining
errors before and after the final translation.

## What the controls tell us

The [native cap check](https://github.com/lassiiter/solidgrad-benchmarks/blob/144b528a0f759bcba9e084c5e09b2115db42bbea/results/architecture/a6-frame-ecd83056/section.py) integrates each end
independently by Green's theorem, using trimmed lines and arcs
on their adjacent cylinders. Short radial segments close measured
endpoint gaps. Extrude each cap analytically to compare with the
[section reference](slot-closure.md). The four independent OCCT
disagreements among 51 controls remain open. This diagnostic assumes
straight extrusion and cannot certify the full solid when the ends
disagree.

- Across 146 solids, 16 versus 32 quadrature points changed the
  result by at most 2.61 × 10⁻¹¹. Fifteen cap models missed the
  component target, peaking at 1.45 × 10⁻⁷. The two ends disagreed
  above tolerance on programs 330, 334 and 336.
- In normalized units the largest radial gap was 1.36 × 10⁻⁸
  and the largest lateral offset on an edge spanning more than
  half the depth was 3.55 × 10⁻⁷. The latter can include sloping
  edges. Maximum native cap plane residual was 1.78 × 10⁻¹⁵.
  In the [reader comparison](https://github.com/lassiiter/solidgrad-benchmarks/blob/144b528a0f759bcba9e084c5e09b2115db42bbea/results/architecture/a6-frame-ecd83056/stages.py), the maximum distance between
  imported cylinder axes and the nearest native arc centers fell
  from 4.37 × 10⁻¹¹ mm to zero. Maximum radius difference remained
  6.16 × 10⁻¹² mm. This excludes extrusion surfaces.
- On the [27 original misses](https://github.com/lassiiter/solidgrad-benchmarks/blob/144b528a0f759bcba9e084c5e09b2115db42bbea/results/architecture/a6-frame-ecd83056/diag.jsonl.gz), shifting
  decimal coordinates before reading recovered three. Matching cap
  circles to wall supports recovered two. Combining them recovered
  five. Reconstructing at the origin passed 26 and failed to build
  program 46. A root placement preserved all 26 local property
  vectors when stripped from the imported instances, but only five
  passed after physically translating the imported shapes back.
  These diagnostics count for no additional world-space passes.

## Signed volume guard

The [orientation follow-up](cylinder-orientation.md) fixes the
inversion below without changing precision.

A [broader precision trial](https://github.com/lassiiter/solidgrad-benchmarks/blob/144b528a0f759bcba9e084c5e09b2115db42bbea/results/architecture/a6-frame-ecd83056/global.patch.gz)
also changed periodic seam handling. On [40 tilted cylinders](https://github.com/lassiiter/solidgrad-benchmarks/blob/144b528a0f759bcba9e084c5e09b2115db42bbea/results/architecture/a6-frame-ecd83056/signed.py)
it introduced two negative signed volumes after undoing the pose,
at 31° with translations of (x, −2x, 3x) before rotation and x
equal to 10⁸ or 10⁹ mm. OpenCASCADE accepted all 40 as valid.
The scoped change retains all earlier measurements, including an
existing inversion at 73° and x equal to 10⁸ mm. Resolve this
[orientation failure](../history/kernel-targets.md#tilted-cylinder-orientation)
before broadening the precision change.

## Regression checks and cost

The [169 short-face cases](slot-step.md) retained two construction
failures and 167 valid solids within the area, angle and edge limits.
The [regression comparison](https://github.com/lassiiter/solidgrad-benchmarks/blob/144b528a0f759bcba9e084c5e09b2115db42bbea/results/architecture/a6-frame-ecd83056/regression.json) found only
floating-point changes to STEP measurements in 943 of 2,344 rows.
The largest absolute change was 5.24 × 10⁻¹⁰. All 96 confirmation
cases passed their original checks. All 832 development outcomes
matched after excluding timings.

On 13 captures at 48 segments, the median of per-case export
medians was 219.9 and 216.0 µs before, 223.5 and 217.4 µs after.
The median file grew from 25,274 to 25,547 bytes. Each round
timed 31 exports after five warmups, in old, new, new, old order.
The [A5 budgets](https://github.com/lassiiter/solidgrad-benchmarks/blob/144b528a0f759bcba9e084c5e09b2115db42bbea/results/architecture/a6-frame-ecd83056/budgets.json) and
[wider replay budgets](https://github.com/lassiiter/solidgrad-benchmarks/blob/144b528a0f759bcba9e084c5e09b2115db42bbea/results/architecture/a6-frame-ecd83056/replay-cost.json)
passed both timing rounds and all heap checks.

See the [replay instructions, versions, hashes and test counts](https://github.com/lassiiter/solidgrad-benchmarks/blob/144b528a0f759bcba9e084c5e09b2115db42bbea/results/architecture/a6-frame-ecd83056/manifest.json)
and [local IDR checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/144b528a0f759bcba9e084c5e09b2115db42bbea/results/architecture/a6-frame-ecd83056/idr.json). These synthetic development
results do not establish general STEP fidelity or held-out accuracy.
