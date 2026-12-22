# A6 · Centroidal inertia before final translation

At `16f6e5b1`, **all 164 eligible gradients pass** both the mixed signed
and six individual load comparisons against the explicit Jacobian.
The [192 controls](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/reverse.jsonl.gz) retain 20 build failures
and eight mesh closure refusals. The change improves accuracy when
placing the finished solid. Errors from moving the operands before
cutting remain open.

## Where the angular difference came from

A final translation cancels in every coordinate measured relative
to the centroid. On a 0.001 mm slot at 100,000 mm, rounding occurs
when moving each point. Subtracting the placed centroid or plane
origin afterwards cannot restore the lost digits.

The [lever arm comparison](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/arms.rs) uses the native contour
and rotation node at eight profiles, each local, moved before cutting
and moved afterwards. On a straight wall the forward method applied
the angular velocity to a point relative to its placed plane origin.
The reverse pass used the original endpoints weighted by the recorded
trim fractions. On a circle the normal speed depends on center
velocity, and the in-plane spin about that center contributes zero.

On [71 after placement](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/arms.jsonl.gz) one end of the first
straight wall moved at 0.0523508432298 versus 0.0523508430708 radii
per degree. Integrate the velocity difference times the centered
inertia load on each wall using two Gauss points. The integrand is
cubic. The two contributions were +1.22430 × 10⁻⁷ and −8.70832 × 10⁻⁹.
Their sum predicts the observed unscaled signed derivative difference
of 1.13722 × 10⁻⁷ in radius units. Across 24 comparisons the maximum
absolute residual was 3.40 × 10⁻¹⁴.

Transposing the rounded velocity would preserve the inaccurate
placed tensor. Instead the [capture](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/diff.rs)
walks back through final translations and keeps rotations and both
operands in their evaluated frames. The [forward derivative](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/seed.rs)
validates the full program and reads the surface motion at that earlier
node. The [reverse graph](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/src/program/inertia.rs)
binds to the same section and still visits the final shift nodes.
[Shared parameters](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/slot_history.rs)
retain their shape contributions. Inference stores just the six
values before releasing the intermediate solid. The placed mesh
must still pass closure. The mesh, first moments and exports retain
their world positions.

## Independent comparisons

Repeat the [stock study](slot-stock.md) with identical dimensions,
weights and normalization. These are [counts of captures](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/summary.json)
with at least one error at or above 10⁻⁸.

| Measurement | Before, 164 | After, 164 | Peak after final translation, 88 |
| --- | ---: | ---: | ---: |
| Signed reverse vs Jacobian | 4 | 0 | 1.80 × 10⁻¹⁴ |
| Six reverse components vs Jacobian | 4 | 0 | 8.22 × 10⁻¹⁵ |
| Signed reverse vs quadrature | 14 | 8 | 1.03 × 10⁻¹³ |
| Six reverse components vs quadrature | 18 | 10 | 1.06 × 10⁻¹³ |
| Jacobian vs quadrature | 20 | 10 | 1.11 × 10⁻¹³ |

The other 76 eligible cases have identical [measurements](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/study.jsonl.gz)
to the parent. They include all remaining misses. Peak signed
transpose error was 7.94 × 10⁻⁹, peak signed error against independent
quadrature 8.54 × 10⁻⁸. The 24 randomized slots also passed all six
quadrature comparisons within 8.81 × 10⁻¹³.

On the 88 finished cuts, all 352 fresh central edits at each step
built. At 10⁻⁴, 30 pairs changed layout, with no changes at 10⁻⁵.
Peak signed differences were 1.32 × 10⁻⁷ and 1.88 × 10⁻⁶. The
operand-first cases still lost four and 12 edits to build failures
and reached 0.00321 and 0.0405 respectively.

## Additional tilted parts

[Seed 156](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/shift.py) shifts 24 tilted through cuts and their
24 uncut prisms by signed offsets of 10⁷ to 10⁸ mm along one or three
axes. A second translation reuses angle and radius inputs. Compare
each with its local part and check the inference capture separately.

The [prior build](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/shift-old.jsonl.gz) returned ten sets of
measurements, refused 26 during section evaluation and rejected 12
open meshes. The [new build](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/shift-new.jsonl.gz) returned
36 sets, each identical to its local tensor, Jacobian and weighted
gradients. The same 12 meshes were rejected. The two builds produced
identical placed mesh hashes on all 48.

[Mesh checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/mesh.jsonl.gz) found 44 changes to triangle,
attribute or face arrays between local and distant placements. All
48 local meshes paired each edge with a reverse use. On 12 translated
cuts, 670 edges had only one use, ranging from eight to 98 per cut.
Even the largest sampled surface residual was just 1.87 × 10⁻⁸ mm.
Distance to the surface cannot certify connectivity. The [next study](slot-tilted-mesh.md)
traces these edges and verifies closure at both resolutions.

## Verification and cost

[Alternating builds](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/costs.jsonl.gz) on the 88 placed cuts
gave median paired runtime ratios of 1.006 for capture, 0.982 for
first reverse, 0.996 for cached reverse and 0.972 for the explicit
Jacobian. Inference capture alone cost 1.011 times the parent,
or 0.997 including the first value query. Eleven measurements
per build followed four warmups. Each cached measurement averaged
20 calls.

[Allocator counts](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/memory.jsonl.gz) matched all 164 previous
measurements. Median peak additional bytes were 9,232 for first
reverse and 1,064 for cached reverse. Inference now integrates the
translated section during capture even if inertia is never requested.

[Release and replay](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/manifest.json) passed 1,313 Rust tests
with five ignored and five extra trace passes. Python passed 1,253
with 18 optional skips. The 240 angular checks, 337 build outcomes,
462 STEP imports, 48 neighbors and 48 additional tools matched.
Both local IDR programs, A5 and replay budgets passed.

All [832 development measurements](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/measure-dev.jsonl.gz)
passed the original 10⁻⁸ thresholds. 416 changed numerically. Peak
error was 1.20 × 10⁻¹². Of [2,344 regression records](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/regression.json),
2,248 outside the confirmation set matched byte for byte. All
[96 confirmations](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/confirmation.jsonl.gz) passed their
original audit. Compared with the immediate [parent](https://github.com/lassiiter/solidgrad-benchmarks/blob/7cda0b76f69aeb7923ec7b57405861d0c7b64bcc/results/architecture/a6-centroid-16f6e5b1/parent-confirmation.jsonl.gz),
48 showed changes to tensor entries, derivatives or fresh values
of at most 3.64 × 10⁻¹² in absolute units. The regression file
also compares against the initial archive, where 95 records differ
including earlier STEP changes. At step 10⁻⁵, 35 fresh differences
still exceeded 10⁻⁶ on each build. All passed at 10⁻³ and 10⁻⁴. These are
development checks. Independent final evaluation remains open.
