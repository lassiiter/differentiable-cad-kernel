# A6 · Where the slot opens the side wall

At [955e49f1](https://github.com/lassiiter/solidgrad/commit/955e49f15f0bf4b7ffc6ad10037e15ac6a8b93c1)
all 48 transverse exits failed exact construction. Each had the two
expected intersection positions. In every case the selected cap and
side faces already disagreed on the surviving perimeter **before
sewing**. The immediate repair target is the common trimmed contour.
The [subsequent repair](slot-notch.md) passes these 48 exits with the validity checks in place.

[Measurements](https://github.com/lassiiter/solidgrad-benchmarks/blob/30b48b6c582f2e7506724498478fdff6f27a1d66/results/architecture/a6-wall-955e49f1/summary.json) ·
[Trace and inputs](https://github.com/lassiiter/solidgrad-benchmarks/tree/30b48b6c582f2e7506724498478fdff6f27a1d66/results/architecture/a6-wall-955e49f1) ·
[Reproduction and hashes](https://github.com/lassiiter/solidgrad-benchmarks/blob/30b48b6c582f2e7506724498478fdff6f27a1d66/results/architecture/a6-wall-955e49f1/manifest.json)

## Two cuts that distinguish the failures

Use the [slot fixture](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/fixtures/slot_inertia.json)
with radius 1 mm, span 6 mm, angle 0° and x shift 6.1 mm
(`wall-13`). The tool extends from z = −1 to 11 through a 20 × 15 × 10 mm
box. Its right semicircle is centered at (19.1, 7.5) in the section.
On x = 20 the opening runs from y = 7.0641101 to 7.9358899 mm.

1. The [enclosed builder](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/arc_opening/tangent.rs)
   measures −0.1 mm clearance and declines the profile. The single-chord
   builder requires one straight edge. This slot has two.
2. The [general splitter](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/pipeline.rs)
   finds both vertical intersections. It also sends the lines y = 6.5
   and 8.5 across the full cap width. The actual straight rails run
   only from x = 13.1 to 19.1. The selected cap pieces leave the entire
   2 mm interval between those lines open at x = 20. The selected side
   wall loses just 0.8717798 mm. Each cap therefore lacks 1.1282202 mm
   of boundary. Sewing preserves that discrepancy.
3. Change only the shift to 6.0001 mm (`wall-12`). The side retains
   even the strip between y = 7.4858582 and 7.5141418. Two wall pieces
   and a cylinder now share each generator. The [validity checks](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-booleans/src/validate.rs)
   reject this nonmanifold edge. The earlier case fails on exposed stock.

## Denominators

The [two orders](construction-order.md) place the tool or its sketch.
The original 128 results matched the published file byte for byte.
New edits rotate by ±5° and ±25° and adjust x shift to maintain
the chosen penetration or clearance. Counts include whole and split
arcs. The rotated controls use radius 1 and span 6.

| Inputs | Accepted | Uncertified | Open | Nonmanifold | Mesh fallback rejected |
| --- | ---: | ---: | ---: | ---: | ---: |
| Original, 128 | 72 | 40 | 8 | 8 | 0 |
| Rotated, 48 | 16 | 0 | 16 | 12 | 4 |

All 24 deeper exits had two uses per generator. All 24 shallower
exits had three in the sewn B-rep, including four that subsequently
fell back to a mesh. The incident tool faces identify the right
two generator coordinates in all cases. Four rotated sketch inputs
produce four distinct floating-point stock coordinates clustered
around the same two positions. Use source intervals and incidence
to identify fragments. Comparing float keys alone is unsafe.

## Reference for the repair

The [analytical control](https://github.com/lassiiter/solidgrad-benchmarks/blob/30b48b6c582f2e7506724498478fdff6f27a1d66/results/architecture/a6-wall-955e49f1/control.py)
adds the part of the tool outside the stock back to the enclosed
formula. For distance d from the end center to the wall and radius r,
the half-width b is √((r − d)(r + d)). The added area is
r² atan2(b, d) − db. Recenter the tensor after adding the segment.
The [second calculation](https://github.com/lassiiter/solidgrad-benchmarks/blob/30b48b6c582f2e7506724498478fdff6f27a1d66/results/architecture/a6-wall-955e49f1/flux.py)
integrates normal velocity along the retained lines and arcs, using
32 Gauss points per interval. It also differentiates the two wall and
circle constraints for endpoint motion.

- Grouping by physical dimensions gives 12 distinct exits and eight
  clearances away from contact. All 20 independent OCCT builds and
  their 20 external STEP reimports had one valid solid, correct bounds
  and the expected number of opening edges. Maximum scaled error on
  volume, first moments and inertia was 1.46 × 10⁻¹⁰ at 10⁻¹⁴
  integration tolerance. SolidGrad could not export the refused cuts.
- Maximum scaled disagreement on the 10 × 4 analytical Jacobian was
  8.99 × 10⁻¹³. Endpoint derivatives agreed within 5.08 × 10⁻¹⁴.
  The denominator is max(1, absolute reference) per entry. These
  checks establish the reference. Native derivatives remain open.

## Baseline cost and regression protection

On one CPU worker, the median recorded build took 83.5 µs for the
72 accepted original controls and 18.35 ms to reject the 16 original
crossings. Corresponding median peaks above the starting Rust heap
were 72,152 and 516,916 bytes. For the 32 rotated crossing failures,
median time was 16.47 ms and median peak was 505,107 bytes. Each
program used 11 timed samples after warmup and one separate heap
observation. These are different geometries and outcomes. Compare
the same inputs after repair.

The [contact regressions](../../tests/geometry/test_slot_moments.py)
check both orders at 0° and 25°, including a support maximum between
stations. They keep unresolved contact separate from transverse exits
and verify that refused edits leave the original gradients usable.
Run the archived audit with NumPy from the benchmark repository.

```bash
a=results/architecture/a6-wall-955e49f1
python -B "$a/audit.py" | diff -u "$a/summary.json" -
```
