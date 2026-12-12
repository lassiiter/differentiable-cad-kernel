# OCCT round trips with mixed cavities

[Seven independent STEP files](void_exchange88.json) survived OCCT export, native import and re-export, and OCCT reimport. Each returned as one valid solid with its original shell count. The maximum relative volume difference was 3.30e−14. The largest sampled two-way boundary distance was 5.97e−15 mm.

The [previous kernel](void_exchange87.json) selected the periodic writer only when every boundary was a single periodic face. A planar exterior forced spherical and toroidal cavities through the ordinary edge writer. Their seams generated degenerate straight edges. The fix selects periodic loops separately for each one-face shell. The ordinary passes skip edges and loops that already have a periodic representation.

| OCCT source | Shells | Earlier zero-length vectors | Earlier validity | New zero-length vectors | New validity |
|---|---:|---:|---|---:|---|
| Box with two spherical voids | 3 | 2 | Invalid | 0 | Valid |
| Box with two spherical voids and a toroidal void | 4 | 4 | Invalid | 0 | Valid |

The other five fixtures retained identical SHA-256 values for their native STEP outputs in these two runs. They cover hollow boxes, spheres, tori, cylinders and a perforated block. The [reader tests](../../../../crates/vcad-kernel-step/src/reader.rs) also count cavity faces in import progress and require a sphere inside a cube to emit one vertex loop and only twelve ordinary edge curves.

## Reproduction and limits

The [first six inputs](../../../../validation/occt_inner/void_reference.py) come from the [cavity import round](voids.md). The [seventh fixture](../../../../validation/occt_inner/mixed_void.py) subtracts two 6 mm radius balls and a torus of radii 11 and 3 mm from a 64 × 42 × 28 mm block. The [reference volume](mixed_void87.json) is 71,500.26096011659 mm³. The [Rust driver](../../../../validation/occt_inner/void_exchange.rs) exports each file twice and checks byte equality. The [OCCT checker](../../../../validation/occt_inner/void_exchange.py) measures volumes, areas, centroids, covariances and sampled boundary distances. Sampling does not bound the continuous Hausdorff distance.

The [commands](exchange_commands88.json) record both Rust library hashes, Python environments and build steps. The [verifier](../../../../validation/occt_inner/exchange_report.py) checks the emitted file digests and regression evidence. The [report](exchange_report88.json) covers 98 STEP tests, the two explicit cavity tests, the 27-operation survey and all 54 derivative stencils across [nine closed offsets](offset_shells88.json). The full workspace run and 28 Python tests in the prior round apply to its revision. The follow-up changed only the STEP reader and writer in the kernel.
