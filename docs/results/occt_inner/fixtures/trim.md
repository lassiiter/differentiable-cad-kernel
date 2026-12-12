# Preserving shared spline edges in STEP

Seven of eight source solids failed the round-trip checks at `bcea7011`. All eight passed after the change, including after three consecutive exports and after a separate 23 degree Z rotation followed by a (3, -7, 4) mm translation. Across the 24 comparisons the largest sampled edge distance was 4.45e-15 mm or less. The largest absolute volume change from the imported reference was 3.51e-8 mm³ or less.

The [OCCT generator](../../../../validation/occt_inner/trim_roof.py) starts from a bicubic roof of height 8 + 32u(1-u)v(1-v) on a 12 by 10 mm base. OpenCASCADE makes the cuts before the kernel reads the resulting files. The [Rust probe](../../../../validation/occt_inner/trim_probe.rs) reads each STEP file and writes each solid individually. The [comparison](../../../../validation/occt_inner/trim_check.py) requires a valid single solid and shell, matching edge and face counts, and an adaptive OCCT volume difference below 1e-5 mm³. Every vertex and five interior points per edge must lie within 1e-6 mm of the opposite edge set in both directions. Sampling does not bound the maximum error between samples. Closed-form integrals independently check the source volumes to within 1.74e-6 mm³.

| Input | Unassigned half-edges before | Prior max sampled distance (mm) | Prior volume change (mm³) |
|---|---:|---:|---:|
| Uncut | 0 | 0 | 0 |
| Rectangular opening | 72 | 0.003672 | +0.019650 |
| Same in metres | 72 | 0.003672 | +0.019650 |
| Open notch | 54 | 0.012060 | +0.062276 |
| Through slot, right | 18 | 0.025451 | -0.084907 |
| Through slot, left | 18 | 0.020641 | -0.066499 |
| Circular opening | 164 | 0.053429 | +0.325470 |
| Rational cylinder | 54 | 1.78e-12 | +0.000026 |

## Why the geometry changed

The reader could subdivide a shared edge twice. The writer then approximated the boundary from the sampled chords. The reader now keeps one ordered chain and the spline that produced it. The writer checks the chain, twins and positions before using that curve again. The transform path updates its poles. All eight fixed imports and all three reimports per solid have zero unassigned half-edges and stable edge counts. This path uses numerical endpoint localization and finite sampling. It does not solve arbitrary parameter inversions or recover exact curves after unrelated topology edits.

The [cap control](caps138.json) changes just two edge references on the exported rational cylinder, bypassing the surface curves that provide the planar trims. With the trims, OCCT gives the same 169.6460050312 mm³ as on import. Without them, each cap grows from 28.2743338823 to 28.2744890860 mm² and the volume reaches 169.6463154386 mm³. All three solids pass validity and the largest radial error at 33 points per edge is below 2.53e-13 mm in each. The writer supplies this 2D representation for verified affine spline caps.

Rust callers matching all curve kinds must account for `CurveKind::BSpline`. The `Curve3d` trait now requires `Any`, so implementations must be static.

## Remaining discrepancies

The [raw records](trim138.json) distinguish STEP fidelity from mesh accuracy. Display and captured meshes passed edge incidence checks at 24, 64 and 128. At 128 the display volume for the circular cut is 943.20042 mm³ against 942.85534 mm³ analytically. The rational cylinder gets worse from 64 to 128, moving from 169.44577 to 169.24750 mm³ against 54π. These are unresolved tessellation errors. Creating the rectangular cut with the kernel's own difference still triggers mesh fallback, yielding 2,328 faces and 871.09545 mm³ versus 871.25432 mm³. The import result above uses the cut from OCCT.

## Reproduction

Run the [PowerShell commands](trim_commands138.json) using the baseline and build notes in the file. The [audit](trim_report138.json) records 1,066 passed Rust tests with four ignored, 28 Python passes and all 27 surveyed operations passing. The [renderer checks](integration_report138.json) and [fillet fields](six_fields138.json) use CPU package `pkg138` with SHA-256 `a1a7776d983084639184993c86cb86143a2538b37717ddbb79ba255c93a1ce2d`. The [0.05 mm shoulder](stub_native138.json) now produces five gradients within 3.99e-8 of two fresh central differences. These controls do not establish derivatives for the imported trim curves.
