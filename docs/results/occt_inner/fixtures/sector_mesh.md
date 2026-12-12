# Angular mesh resolution on partial revolutions

After the [analytic STEP repair](sectors.md), the [baseline](sector_resolution62.json) returned 772 vertices at every requested resolution. Only the request for 192 intervals matched the intended mesh. The derivative agreed with finite differences of that same mesh even at the wrong resolution. Comparing against the requested polygon exposed a maximum absolute volume-derivative discrepancy of 5.946 across the five parameter columns.

## Independent comparison

[Build 63](sector_resolution63.json) samples the angular fraction using the signed angle from the initial point to an interior point at one quarter of the sweep. This identifies the sweep even on reversed cone axes and reflex angles. The interior point supplies incident faces for the differential solve, while the sample contributes its own angular fraction. Canonical references to those points also transport frozen samples. All strips use the same interval count. The CAD model stays fixed.

A reversed annular profile (radii 12 and 7 mm, height 14 mm) is revolved through 348° and rotated 31° about (1, −2, 3). For N intervals and sweep θ in radians, the inscribed mesh volume is (12² − 7²) × 14 × N × sin(θ/N) / 2. The comparison differentiates this expression for radii, height, sweep and pose. Fresh rebuilds and frozen evaluations use central steps 1e−5 and 5e−6 in mm or degrees.

| Requested | Vertices | Relative volume error vs OCCT |
|---:|---:|---:|
| 32 | 132 | 0.00599349 |
| 79 | 320 | 0.00098487 |
| 128 | 516 | 0.00037523 |
| 192 | 772 | 0.00016678 |
| 256 | 1,028 | 0.00009381 |
| 384 | 1,540 | 0.00004170 |
| 512 | 2,052 | 0.00002345 |
| 768 | 2,052 | 0.00002345 |

All meshes passed the directed-edge and triangle count checks. Explicit resolution saturates at 512. Maximum absolute errors were 1.37e−12 mm³ against the inscribed volume, 2.09e−7 against its derivative and 2.57e−7 against fresh or frozen derivatives. All 16 STEP writes across both builds passed OCCT checks and shared one digest. Coarse meshes now have larger geometric error than the prior fixed 192 grid. Use higher counts for accurate integration.

## Field and regression checks

At [79](sector_sparse63.json) and [257](sector_fields63.json) intervals, the two ten-case grids matched 10,172 positions and 20,496 position/normal pairs with the analytic fields. Maximum absolute projected gradient errors were below 2.26e−9 for positions and 8.55e−11 for normals across analytic, fresh and frozen central stencils. The Rust test checks per-node angular velocities and weighted reverse gradients at 79, 192, 512 and 768 requested intervals each for 0.1°, 90°, 180°, 227.5° and 359.999°.

The [regular cases](sectors63.json) use 128 intervals for mesh properties and 192 for derivative comparisons. All 25 passed, along with [12 limiting angles](sector_limits63.json) and [both recovery starts plus OCCT controls](sector_fit63.json). The maximum recovered dimension error stayed under 0.000376 mm. The 192-interval probes coincide with the CAD rim stations. The other counts explicitly test interpolation. Height subdivisions remain a separate issue at this revision.

[Commands](sector_mesh_commands63.json) include both CPU builds and the exact PowerShell runs. The new extension SHA-256 is `9e3a2bf4b464c3248592e6f2dc19e7d7c435ddc25901378cc5b62ca6117e5096`. The [summary](sector_mesh_summary63.json) checks package identity, sample counts, motion test and regression results. The survey passed 27 operations. Cargo release reported 1,010 passes, four ignored and zero failures. The three Python suites passed 28 tests.
