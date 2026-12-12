# Signed distance queries on frozen meshes

The new Rust [FrozenQuery](../../../../crates/vcad-kernel-tessellate/src/query/frozen.rs) builds a bounding volume hierarchy from double-precision offsets relative to a mesh vertex. It takes world coordinates and keeps the mapping from the spatial index to the original frozen triangle indices. Rebuild the query whenever the mesh changes. The existing single-precision display path remains available.

## Native point classification

The [native probe](../../../../validation/occt_inner/far_query.rs) imports the 40 distant round parts from the [fourth-generation comparison](far_cylinders.md). Each of 138 stations is tested at three densities. The coordinates are around (10⁹, −2 × 10⁹, 3 × 10⁹) mm.

- The ordinary display tessellation produced no queryable triangles in all 120 trials. An unavailable result is recorded separately from a wrong classification.
- Casting the frozen positions directly to f32 lost all 3,360 material labels per density, for both winding and parity. Subtracting the world placement before that cast gave zero disagreements.
- With the new API, winding, parity and signed-distance sign each agreed with all 16,560 analytic labels. OCCT confirmed the same labels on the independently constructed local controls. Raw OCCT disagreements at large coordinates [remain documented](far_witness183.json).

The [JSON measurements](far_query184.json) store the signed distances and barycentric reconstruction errors. In each row the nine error counts cover display winding and parity, world f32 winding and parity, local f32 winding and parity, then native f64 winding, parity and sign. The first two count missing results as errors.

| Requested segments | Largest distance error vs OCCT on recovered and translated inputs (mm) | Largest on rounded OCCT exports (mm) |
|---:|---:|---:|
| 96 | 3.78e−4 | 6.79e−4 |
| 192 | 1.69e−4 | 4.70e−4 |
| 384 | 4.30e−5 | 3.44e−4 |

These are distances to triangles. The comparison uses exact OCCT faces in the local frame at the recorded recovered dimensions. The tessellation and source rounding both contribute to the differences.

## Derivatives

Let q be the query, p its closest point and d the signed distance, negative inside. With a unique smooth nearest feature and nonzero distance, the query derivative is (q − p)/d. The derivative for each active vertex is the negative query derivative times its barycentric weight. The [BVH](../../../../crates/vcad-kernel-tessellate/src/clearance.rs) returns the winning triangle and weights from the actual projection. At a tie the result describes one branch. At zero distance no derivative is returned. A consistently oriented, closed mesh is required for the signed interpretation. Interior faces of overlapping shells are still candidates for the minimum.

The [box probe](../../../../validation/occt_inner/query_grad.rs) tests five face, edge and corner locations at three offsets including the origin. It compares against independent analytical distances and fresh queries after changing each coordinate or rebuilding each dimension at central steps 1/1024 and 1/2048 mm. The [90 point and 90 dimension derivatives](query_grad184.json) each agreed within 2.26e−7 absolute. The probe also checks contact and a point equidistant from opposite walls. The Rust unit tests separately perturb individual active vertices and reject malformed triangles.

The release workspace passed 1,088 Rust tests with four ignored. See the [summary](query_summary184.json) and [PowerShell commands](query_commands184.json).
