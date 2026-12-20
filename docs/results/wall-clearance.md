# Differentiating a cylindrical rim close to a stock wall

Round 102 restores radius and angle gradients on half-disk
cuts with a small positive clearance. The [development
matrix](../kernel-targets.md#winding-and-close-approaches)
keeps the original thresholds and 41 programs. The new
tests cover both sides of the boundary. Seven open meshes
on the crossing side still produce wrong volume derivatives.

## Which surfaces constrain the vertex

In the [original trace](wall-clearance/tracePre.log.gz), the
cylinder passes through x = 11.99995 mm. The side plane of
the block at x = 12 mm is within the solver's 0.0001 mm
incidence search. It contributes a conflicting row even though
a change of radius can move the rim freely. Narrowing that
search globally risks missing real intersections on sampled
faces.

The [solver](../../crates/vcad-kernel-diff/src/seam.rs) now
tests a candidate plane against cylinders already constraining
the vertex. Project the vertex onto the cylinder axis to get
a center C. At that station the maximum projection of the
circular section on any unit normal n is bounded by radius r.
For axis a, the center can move at most ε |a · n| along n in
an axial interval of radius ε, the local search tolerance.

Exclude a nonadjacent plane through O only when
|(C − O) · n| exceeds r + ε |a · n| plus a numerical margin.
Require the original point to lie on the cylinder within the
same margin, the larger of 10⁻⁹ mm and 128 machine epsilons
times the largest coordinate magnitude or radius. This bound
uses the entire circular section and ignores arc trimming.
It can retain ambiguous candidates. It never removes an
adjacent constraint. The [new trace](wall-clearance/tracePost.log.gz)
keeps the contact and crossing rows and drops the spurious
stock wall on both caps. No change to geometry or fallback
policy was required.

## Positive clearance

| Test | Before | After |
| --- | ---: | ---: |
| [Endpoint gradients at seven gaps](wall-clearance/after/clearance.json.gz) | 4/14 | 14/14 |
| Direct and retained STEP at seven gaps | 28/28 | 28/28 |
| [Size and pose variants](wall-clearance/after/scale.json.gz) | 4/48 | 48/48 |
| Station motion pairs on those variants | 16/192 | 192/192 |
| [Original motion pairs](wall-clearance/after/motion.json.gz) | 176/246 | 188/246 |
| All six motion pairs on a program | 25/41 | 27/41 |
| [Original STEP imports](wall-clearance/after/disk.json.gz) | 82/82 | 82/82 |
| Programs also meeting volume and slope criteria | 4/41 | 4/41 |

The first two rows use 0.0005, 0.00015, 0.0001, 0.00008,
0.00005, 0.00002 and 0.00001 mm with each winding. Check
STEP against both the [analytical trim and mass properties](half-disk.md#geometry)
and OCCT construction. Peak diameter endpoint position error
is below 1.52 × 10⁻¹⁴ mm and speed error below 8.55 × 10⁻¹⁵.
The groups overlap and should be read separately.

The [additional sweep](wall-clearance/scale.py.gz) uses seed
102743. Each stock scale (0.5, 1 and 3) has eight combinations
of translation, rotation and gap and both windings. Observed
gaps span 6.39 × 10⁻⁶ to 1.27 × 10⁻⁴ mm. At the rightmost
point x = cx + r both derivatives must equal one. Check
forward velocity, reverse gradient and differences at steps
10⁻⁶ and 5 × 10⁻⁷ mm. Require matching layouts and signatures
and locate the point geometrically on each fresh build.
All new checks pass. Peak native error is 4.45 × 10⁻¹⁶ or
less, and fresh and frozen errors stay below 2.53 × 10⁻⁹.
No local probes or full numerical fallbacks were recorded.

The 12 restored pairs on the original screen have worst error
6.90 × 10⁻¹⁰ or less. All prior passes survive, with the same
48 [sampling changes](half-disk.md#motion-study) and ten index
changes. The two new programs both miss the zero angular
volume slope. This brings the count from 31 of 39 to 33 of 41
with the previous peak 0.0010141 mm³/degree. The [slot checks](wall-clearance/verifyGap.log.gz)
retain all 160 edited imports, 85/160 pose pairs and 41 radius
cases. Four of 40 very close edits still change topology.

## Contact and crossing

The [contact screen](wall-clearance/after/contact.json.gz)
is unchanged from [before](wall-clearance/before/contact.json.gz).
Each row uses the same 1.7 mm cutter rotated −21° in both
windings. A negative gap means the opening crosses the wall.
At zero the solid pinches. Both cases refuse the derivative.
One produces an open mesh and the other reports a Boolean
fallback in exact mode.

For a negative gap g set d = r + g, the center-to-wall
distance. The segment outside the stock has area
r² acos(d/r) − d √(r² − d²). This formula applies because
the entire segment lies on the curved side of the diameter
in this sweep. Add ten times that area to the volume of a
block with a full half-disk removed. The validator uses that
adjusted target and an independently constructed OCCT solid.
The raw probe's original `target` and relative `error` fields
assume positive clearance and are inapplicable here.

At fixed center the derivative of remaining volume with
respect to radius is −10r (π − 2 acos(d/r)). Require a
closed oriented mesh and a slope within 1%. Check both STEP
imports for one valid solid, relative volume error below
10⁻⁶ and centroid error below 10⁻⁵ mm.

| Gap in mm | Valid meshes | STEP checks | Slopes within 1% |
| --- | ---: | ---: | ---: |
| 0 | 0/2 | 0/4 | singular |
| −0.00001, −0.00005, −0.0001 | 0/6 | 0/12 | 0/6 |
| −0.001, −0.01 | 4/4 | 8/8 | 4/4 |
| −0.1 | 1/2 | 2/4 | 1/2 |

All seven open crossing meshes return a gradient. For
−0.00001 mm the radius slope is +23,260 mm² instead of
−53.29 mm². Export rejects the shell with four unmatched
edge incidences. The −0.1 mm miss occurs only with reversed
winding. Inspect these cases before using gradients through a
wall crossing. The [permanent tests](../../tests/test_rim_clearance.py)
cover the two small positive gaps and the successful −0.01 mm
crossing. At the crossing check x fixed and the derivative
of y = cy + √(r² − d²) against both native directions,
reverse evaluation and frozen differences. The four
positive cases [failed before](wall-clearance/baseGap.log.gz).

## CPU cost and tests

The [first comparison](wall-clearance/costGap.log.gz) uses six
near-wall programs with gradients on both builds. Warm each
once and shuffle eight rounds. Each median in milliseconds
covers 48 calls. Peak RSS includes Python, Torch and CadQuery.

| Stage | Before | After | After repeat | Before repeat |
| --- | ---: | ---: | ---: | ---: |
| Capture | 8.498 | 8.191 | 9.697 | 9.242 |
| Replay | 7.658 | 7.491 | 8.945 | 8.549 |
| Backward | 1.689 | 1.567 | 2.118 | 1.703 |
| Peak MiB | 707.6 | 706.7 | 707.2 | 707.3 |

The median backward time dropped 7% then rose 24%. The slot
controls also changed direction between the [first](wall-clearance/timeGap.log.gz)
and [second](wall-clearance/repeatGap.log.gz) runs. To reduce
sensitivity to load, [alternate processes](wall-clearance/paired.py.gz)
one call at a time on the same program, reversing order on
each round. Warm up once and shuffle 16 rounds with seed
102947. Require matching volume slopes and accurate replay.

| Median of after/before ratios | Pairs per call | Capture | Replay | Backward |
| --- | ---: | ---: | ---: | ---: |
| Near wall | 96 | 0.959 | 1.002 | 0.986 |
| Slot cut | 128 | 0.971 | 1.010 | 1.000 |

The larger backward slowdown did not repeat in the
[paired study](wall-clearance/pairedGap.log.gz). Tails vary
substantially. Near-wall capture p95 was 29.8 ms before and
15.8 ms after. These measurements are insufficient to claim
a speed improvement.

[Rust](wall-clearance/rustGap.log.gz) passed 1,205 tests with
four ignored and the existing unreachable pattern warning.
The [OCCT void fixture](wall-clearance/voidGap.log.gz) passed
separately. [Python](wall-clearance/suiteGap.log.gz) passed
679 with 18 skipped. The [optional build](wall-clearance/joinedGap.log.gz)
passed 24 joined tests. Five GPU tests remain unverified.

## Reproduction

Use `4f6e5e6c8` and `b98a2e3ed` for the two builds and the
latter revision for drivers and tests. See the [manifest](wall-clearance/manifest.json)
for version and extension hashes. Some measurements precede
the source commit. Reuse the [previous final data](cap-motion.md#reproduction)
as the baseline except for contact, scale and both timing
runs. Follow the same release commands with `t=target/round102`.
Use the current archive for `cost.py` and the trace files.
Skip the previous validators on new results. Run the two
new screens in each stage with its own native extension.

```bash
d=docs/results/wall-clearance
u="$t/$stage"
for file in contact.py scale.py cost.py paired.py trace.rs trace.sh
do
    gzip -cd "$d/$file.gz" > "$t/$file"
done
PYTHONPATH=scripts python "$t/contact.py" "$u/contact.json"
PYTHONPATH=tests:scripts python "$t/scale.py" "$u/scale.json"
bash "$t/trace.sh" "$t"
PYTHONPATH=scripts python "$t/cost.py" --run "$u/cost.json"
```

Repeat timing in reverse order using `u="$t/repeat/$stage"`.
For paired timing place the two built `dcad` package directories
under `"$t/before"` and `"$t/after"` beside their cost records
and run `python "$t/paired.py" "$t"`.
Use `root="$t"` on new data or `root="$d"` for the archive.

```bash
python scripts/validate_wall_clearance.py "$root"
PYTHONPATH=scripts python "$t/cost.py" "$root"
```
