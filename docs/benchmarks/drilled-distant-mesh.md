# A6 · Distant tilted drilled-plate mesh closure and motion

On `neon/solidgrad-goal` (branched from `69e208af`), distant (`10⁶–10⁸ mm`)
3D-tilted drilled and vertically rounded plates now produce watertight,
outward-oriented frozen meshes with exact vertex/triangle parity and accurate
vertex and split-normal derivatives — without loosening spatial weld tolerances
or adding near-origin heap overhead.

Previously, all 18 distant `10⁸ mm` tilted plates from `v1.162` Part 2 and all
10 non-stepped drilled-plate families exhibited `442–934` open mesh edges,
`+278–416` spurious axial sliver triangles on bore cylinders, `127`
flipped-winding edges (`+27 mm³` signed volume error) on bore fillet tori,
collapsed quarter-arc chords (`-13 mm³` volume error) on `drilled_chain`
plates, an `n = 128` torus `n_v` count jump (`+210` vertices), a 1-slot seam
rotation on `Translate -> Rotate` bore rings, `O(scale² · ε)` (`1.99 × 10⁻³
mm/deg`) angular velocity blowup on post-origin coaxial `Cylinder ∩ Cone` bore
chamfer rims, and 25-bit `dadd` cancellation in torus split-normal
differentiation.

Across **54 / 54** multi-resolution `10⁸ mm` captures (`18` plates × `n ∈ {24,
48, 128}`), **24 / 24** captures covering all **12** drilled-plate families
(`trailing_1e8` and `post_euler_1e8`), and **48 / 48** unseen randomized
`seed 164` distant (`10⁶–10⁸ mm`) 3D-tilted multi-feature plates (**126 / 126**
distant captures total plus a `0.024 mm` tight-ligament control):

- **0** open edges and **0** flipped-winding edges across every capture (100%
  exact vertex, triangle and split-corner count parity with origin controls).
- Signed mesh volume matches origin within **`7.52 × 10⁻¹⁰`** relative
  (**`3.84 × 10⁻¹⁰`** on the 54-capture Part 1 sweep).
- Centered vertex ordering agrees with origin within **`5.6 × 10⁻⁷ mm`**
  (**`2.45 × 10⁻⁷ mm`** on Part 1, **`1.25 × 10⁻⁷ mm`** on `seed 164`).
- Analytical vertex and split-normal pullbacks run with **0** local probes and
  **0** full fallbacks across all 126 captures, agreeing with origin controls
  within **`8.9 × 10⁻⁸`** (vertex) and **`3.06 × 10⁻⁷`** (split-normal), and
  with independent origin frozen central differences (`h = 10⁻⁵`) within
  **`8.9 × 10⁻⁸`** (vertex) and **`1.6 × 10⁻⁷`** (normal).
- Post-origin `Translate(10⁸) -> Rotate / RotateAxis` bore chamfer angular
  velocity error dropped 1,000,000× from `1.985 × 10⁻³` to **`1.942 × 10⁻⁹
  mm/deg`** (`1.5 × 10⁻¹⁵` relative), and normal pullback error dropped from
  `3.15 × 10⁻²` to **`3.03 × 10⁻⁷`**.

## What changed

- **Binary64 ULP-aware local geometric predicates (near-origin identical):**
  - [solidgrad-primitives/src/lib.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-primitives/src/lib.rs)
    (`drilled_quarter`) and
    [edge_samples.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-tessellate/src/edge_samples.rs)
    (`bore_corner`, `edge_interior_samples`): scale `1e-8` / `1e-9` quarter-arc
    orthogonality checks by `16 ε · |center|` (tightly capped at `1e-5`),
    preventing `drilled_chain` corner arcs from collapsing to chords at `10⁸ mm`.
  - [frozen.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-tessellate/src/frozen.rs)
    (`split_torus_frames`, `BandFrame::ray`, `band_limits`,
    `FaceFrame::joint_axis`) and
    [rim.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-tessellate/src/rim.rs): scale `1e-8` /
    `1e-7` world-coordinate checks by `16 ε · |center|` (capped at `1e-5`).
- **Distant-safe tessellation, binary64 winding, and exact boundary pinning:**
  - [solidgrad-tessellate/src/lib.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-tessellate/src/lib.rs):
    - `torus_grid_indices` and `align_winding_to_normals_precise`: evaluate
      triangle winding from binary64 positions instead of `f32` `mesh.vertices`
      (which quantizes to `8–16 mm` at `10⁸ mm`), eliminating all `127`
      flipped-winding edges on bore fillet tori.
    - `cylindrical_face_grid`: scale `u_tol`, `v_tol`, and `u_normalized` seam
      snapping by binary64 ULP (with wrap-around angular deduplication),
      eliminating all `+278–416` spurious bore sliver triangles and preserving
      exact seam vertex ordering under `Translate -> Rotate`. When
      `64 ε · world ≥ 10⁻¹⁰`, pin uniquely matched boundary/split grid nodes
      back to their originating `verts` point with zero extra heap allocations.
    - `toroidal_face_grid` (`drilled_chain`): pin boundary grid nodes to
      `loop_points` when `64 ε · world ≥ 10⁻¹⁰`.
    - `perpendicular_planar_caps`: recognize coaxial `Cone`/`Torus`,
      tangent-meridian `Torus`, and tangent `Sphere` constant-`v` caps using
      translation-invariant directions/radii; scale `.ceil()` slacks in
      `cylindrical_face_grid`, `toroidal_face_grid`, and
      `tessellate_small_spherical_cap` plus `tessellate_cone_sector_two_chain`'s
      paired-station check by binary64 ULP, fixing the `n = 128` torus `n_v`
      jump.
- **Generalized topological twin-station matching (zero weld loosening):**
  - [frozen.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-tessellate/src/frozen.rs)
    (`capture_plan_inner`): activate half-edge twin station matching
    (`stations` / `pending_rim`) before `invert_uv` + `surface.evaluate(uv)`
    whenever `exact_grid && 64 ε · face_world ≥ vertex_tol` (zero bytes
    allocated at near-origin coordinates), and record station points for
    `capture_rim_samples` so distant rounded corners retain exact `RimSample`
    recipes without relaxing `vertex_tol` (`1e-8` / `1e-10`).
- **Distant differentiation conditioning:**
  - [normals.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-diff/src/normals.rs): compute torus
    tube offset in the local frame `dsub(d, dscale(tube_dir, big_r))` instead
    of adding `tube_dir * R` onto a `10⁸ mm` world center before subtracting `x`.
  - [seam.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-diff/src/seam.rs) (`carry_rows`): for a
    cylindrical carrier meeting only perpendicular planes or parallel-axis
    cylinders/cones/tori, use the exact circumferential tangent
    `axis × (x - center)` so `direction · axis = 0` to machine precision,
    eliminating the `O(scale² · ε)` axial gauge-velocity leak on coaxial
    `Cylinder ∩ Cone` bore chamfers.
- **Permanent regressions:**
  - [distant_drilled_mesh.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/distant_drilled_mesh.rs)
    (3 Rust tests covering 7 distant families × 2 poses, `n = 128` bore fillet,
    post-origin Euler & `RotateAxis` bore chamfer rigid motion, genuinely open
    5-face box control, and `10⁸ mm` topology-change replay refusal).
  - [test_distant_drilled_mesh.py](../../tests/geometry/test_distant_drilled_mesh.py)
    (18 Python tests covering 8 families × 2 distant poses, `n = 128` bore
    fillet, and post-origin bore chamfer active rotation + topology refusal).

## Measurements

All measurements ran on Windows CPU (`rustc 1.97.1`, `cargo 1.97.1`, Python
`3.12.11`, `torch 2.16.0+cpu`, `numpy 2.5.5`, `cadquery 2.8.0`,
`cadquery-ocp 7.9.3.1.1`) using rebuilt `_solidgrad.pyd` SHA-256
`18252070cbf80fa0722206b1d906d5ded553c18b6eab2f56443476c011fa1121`.
Raw local outputs are retained under ignored `target/review/v1.164/`
(publication to `solidgrad-benchmarks` pending).

| Cohort | Captures | Open / bad-wind | Worst vol err | Worst centered pos | Worst vertex pb | Worst normal pb |
| --- | ---: | --- | ---: | ---: | ---: | ---: |
| `v1.162` Part 2 (18 plates × `n = 24, 48, 128`) | 54 | `0 / 0` | `3.84 × 10⁻¹⁰` | `2.45 × 10⁻⁷ mm` | `3.96 × 10⁻⁸` (`3.48 × 10⁻⁸` centered all) | `3.03 × 10⁻⁷` |
| All 12 drilled-plate families (`trailing_1e8`, `post_euler_1e8`) | 24 | `0 / 0` | `≤ 3.84 × 10⁻¹⁰` | `5.6 × 10⁻⁷ mm` | `8.9 × 10⁻⁸` (`8.9 × 10⁻⁸` vs orig FD) | `1.6 × 10⁻⁷` (`1.6 × 10⁻⁷` vs orig FD) |
| Unseen `seed 164` (`10⁶–10⁸ mm`, 6 families, 3 pose modes) | 48 | `0 / 0` | `7.52 × 10⁻¹⁰` | `1.25 × 10⁻⁷ mm` | `2.21 × 10⁻⁸` | `3.06 × 10⁻⁷` |
| Controls (`0.024 mm` tight ligament, `10⁸ mm` open box & topo refusal) | 3 | `0 / 0` (`4` on open box) | — | `2.50 × 10⁻⁷ mm` | Refused as required | — |

- **Regressions and cost (`RAYON_NUM_THREADS=1`).** All **79 / 79** A5 timing
  phases passed `cand ≤ 1.25 × base + 0.05 ms` (`worst budget fraction =
  0.842`, `params64_depth64.build: 9.584 -> 10.134 ms`), and all native Rust
  heap checks (**159** live + **126** peak metrics) passed with **0-byte
  delta** (`[0, 0] B`, `work_diff = 0`). `test_architecture.py` passed 5/5.
  Rust passed **1,328** default tests with 5 ignored (+3 regressions in
  [distant_drilled_mesh.rs](https://github.com/lassiiter/solidgrad/blob/c3bba4ec2/crates/solidgrad-core/tests/distant_drilled_mesh.rs)),
  **6 / 6** `architecture-trace` tests across all 5 trace targets, and 2/2 void
  STEP tests (7 round trips). Python `pytest` passed **1,285** with 18 skips
  (+18 regressions in
  [test_distant_drilled_mesh.py](../../tests/geometry/test_distant_drilled_mesh.py);
  two timing-sensitive tests in `test_gradcheck.py` exceeded wall-clock bounds
  under transient CPU contention during the full sweep and passed cleanly
  `2/2` on rerun). OCCT revolved solids passed 30/30 solids and 42/42 rates;
  `audit_ops.py` passed 19/19; local IDR (`IDR-RBOX-001`, `IDR-SLOT-001`)
  passed (`sha256: 18252070...`; IDR checkpoint reviewed: no pending kernel
  defect). Prior A6 `v1.159` layout stability (`192 + 192`), `v1.161` distant
  slot inertia, and `v1.163` drilled-plate shared reverse (`eval_v163.py`) all
  held.

## Limitations

- Stock `TriangleMesh` (`f32`) vertex coordinates still quantize to `8–16 mm` at
  `10⁸ mm` by IEEE-754 single-precision limits; binary64 triangle winding is
  now preserved during tessellation, and exact `f64` geometry lives in
  `Capture::positions` / `vertices_f64_bytes()`.
- At `10⁸ mm`, world-coordinate vertex storage inherently carries `~2–6 ×
  10⁻⁸ mm` ULP noise, which sets the `~10⁻⁸–3 × 10⁻⁷` floor on small-radius
  (`0.65–1.2 mm`) curved-surface vertex and split-normal sensitivities.
- Continuous centroidal inertia and O(1) shared reverse currently cover trimmed
  slots and all six certified drilled-plate families; revolved solids, frusta,
  and tubes remain next (`v1.165`).
