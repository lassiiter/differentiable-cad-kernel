# dcad and reverse-mode adOCCT on shared CAD cases

Both kernels produced the right volume and first moments on all 400
[slot](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/slot-moments.md) and [clipped-arc](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/clip-moments.md) cases.
dcad also passed every derivative check. adOCCT's coverage was stronger
for continuous inertia and solid construction at a side wall. These are
dcad development fixtures, so this study cannot rank general CAD kernels.

## Accuracy

Counts require the values and their derivatives to pass together. The
threshold is the existing maximum component error
`abs(actual-reference) / max(1, abs(reference)) < 1e-8`. Each core test
compares volume, three first moments, the full Jacobian and a weighted
reverse pass with the same analytical targets in both implementations.
The side-wall test compares volume and its four partial derivatives.

| Workload | Cases | dcad | adOCCT, place sketch first | adOCCT, place tool after extrusion |
| --- | ---: | ---: | ---: | ---: |
| Straight and tapered slot prisms | 152 | 152 | 148 | 76 |
| Through cuts | 152 | 152 | 148 | 148 |
| Clipped circular segments | 96 | 96 | 96 | 96 |
| **Volume and first moments** | **400** | **400** | **392** | **320** |
| Centroidal inertia on existing slots | 208 | 0 | 200 | 152 |
| Positive wall clearance controls | 8 | 8 | 8 | 8 |
| Slot crossing a side wall | 8 | 0 | 4 | 4 |
| Additional near-contact cases | 48 | 28 | 40 | 40 |

All 400 core cases yielded one valid solid in both workflows. dcad checks
use STEP from the retained handle reimported with CadQuery/OCP. adOCCT
uses native BRepCheck and solid count. This does not establish adOCCT STEP
fidelity. The inertia rows reuse 208 of the slot designs and compare six
centroidal tensor entries at unit density, their Jacobian and a summed
reverse pass. Do not add these counts as independent designs.

### Where correct solids had wrong gradients

In the primary run the eight failures were the zero-angle cases
`original-{0,1,4,5,8,9,12,13}`. Two returned nonfinite derivatives and six
returned finite, incorrect derivatives. For example, rotating a symmetric
slot about its center cannot change its first moment in Y. In `original-5`,
adOCCT reported 6.283185 mm⁴/degree. A fresh central difference of adOCCT
gave 2.27e-9, dcad gave −3.33e-16 by differentiation, and the exact answer
is zero. For the 16 core cases checked by fresh differences, the maximum
scaled discrepancy between adOCCT differences and the analytical Jacobian
was 5.46e-7.

The primary port positions the planar sketch before extrusion. A second
run applies the same rotation and translation to the extruded tool,
following the dcad operation order. All 400 values still passed. That
version produced 76 nonfinite prism gradients and four incorrect finite
cut gradients. The order dependence is reproducible in this configuration.
The underlying cause has not been isolated. Neither result substitutes
finite differences for a missing derivative.

### Where dcad needs work

1. **Continuous inertia.** adOCCT matched all 208 tensor values and 200
   Jacobians in the primary run. The same eight zero-angle designs failed
   as above. dcad's simulation path integrates triangles. Increasing circle
   segments from 48 to 128 reduced its median scaled Jacobian error from
   2.62e-3 to 5.17e-4. All 208 still missed the continuous target. On four
   checked meshes, the maximum discrepancy between the 128-segment gradient
   and fresh mesh differences was 1.46e-6. Implement continuous second
   moments and test against these formulas, keeping the mesh path separate.
2. **Side-wall cuts.** dcad raised construction errors on all eight
   crossings. adOCCT built eight valid solids with correct volumes.
   The four 0.1 mm penetrations passed the gradient check. The four
   0.0001 mm penetrations missed it by scaled errors of 3.11e-8 to
   3.84e-7. The analytical reference removes the circular cap outside the
   stock. All 28 dcad refusals across the 64 wall cases are explicit.
   For the smallest gaps, aggregate volume and validity alone cannot
   establish whether the intended topology survived the kernel tolerance.

### Shallow cones

Both passed all six [tilt configurations](../../tests/differentiation/test_shallow_cones.py)
on 189 matched lateral samples per shape. Maximum velocity errors were
3.19e-10 for dcad and 4.32e-14 for adOCCT, below the test's 1e-6 limit.
The [adapter](../../validation/adocct/cones.py) compares positions,
normals, velocities, normal rates and reverse gradients of coordinate
means. adOCCT uses an exact cone face. dcad uses mesh corners and
frozen replay for normal rates. The original dcad tests also check caps
and mesh replay. These were not ported to adOCCT.

## Single-CPU timing

Each case has an untimed check, one warmup and five timed fresh evaluations.
Take the median per case, then the median and 95th percentile across the
392 pairs with valid solids and passing derivatives. Times include geometry
construction or capture, moment evaluation and one weighted reverse pass.
They exclude model compilation, subprocess I/O, validity checks, STEP and
extra reverse sweeps for the full Jacobian.

| Shared passes | Pairs | dcad median / p95 (ms) | adOCCT median / p95 (ms) |
| --- | ---: | ---: | ---: |
| Prisms | 148 | 0.91 / 1.35 | 19.08 / 27.81 |
| Through cuts | 148 | 1.04 / 1.32 | 76.27 / 106.43 |
| Clipped segments | 96 | 0.86 / 1.22 | 47.53 / 59.86 |
| **Combined** | **392** | **0.93 / 1.34** | **47.53 / 88.87** |

The dcad path uses a compiled model, a fresh 48-segment capture, specialized
continuous section integrals and PyTorch. The adOCCT port uses C++,
a fresh CoDiPack tape, general B-rep operations and adaptive volume
integration at 1e-14, following the earlier inertia accuracy study.
The ratio of medians describes those choices. It does not isolate AD
overhead or predict performance at other integration settings. Both ran
on logical CPU 0, alternating order by case. Some independent diagnostic
runs used other CPUs on the same shared host.

## Reproduction and evidence

Use the [build, run and replay instructions](../../validation/adocct/README.md).
The [build script](../../validation/adocct/build.sh) pins all source revisions.
The main numerical results were reproduced in a second adOCCT process
with timing disabled. The two existing fixture validators passed, as did
38 focused dcad tests and all three upstream adOCCT reverse B-spline tests.

- [Paired run with times](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/adocct/run.jsonl.gz), [alternate placement](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/adocct/after.jsonl.gz),
  [36 fresh-difference checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/adocct/fresh.jsonl.gz) and [cone errors](https://github.com/lassiiter/solidgrad-benchmarks/blob/83223eb9fbb6e97648541fead7c3dcf3992f5554/historical/0ddbd2714/docs/results/adocct/cones.jsonl.gz).
- dcad `122a577486c30cacb18015bbec52ab26334c64d6`, release
  `python/dcad/_dcad.abi3.so` SHA-256
  `7f2e98659d91d2dfc90a576d4c5d8ead38b20ef89eae25a71886d880d18d38be`.
- [adOCCT 7.9.0](https://github.com/mladenbanovic/adOCCT/tree/34f1a770e32b71a4a36a82eee69b89b072203fbc)
  with CoDiPack 3.1.3 in reverse mode. GCC 14.2, C++17, release
  `-O2`, no TBB. Built TKPrim, TKBO and their dependencies in 16m09s
  with four workers. GCC reported possible uninitialized values and an
  array-bounds warning in spherical seam repair. No upstream patches were applied.
- AMD EPYC 9V74, Linux x86-64, four CPU equivalents and 16 GiB RAM.
  Python 3.12.14, PyTorch 2.16.0+cpu, NumPy 2.5.5, CadQuery 2.8.0,
  cadquery-ocp 7.9.3.1.1 and pytest 9.2.0. No GPU was needed.
