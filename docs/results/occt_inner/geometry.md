# Extrusions against OpenCASCADE

**All eight STEP round trips passed.** At 96 circle segments, all eight native meshes passed the shape checks. The main discrepancy appeared in derivatives of the rounded profiles. Autograd tracked the frozen mesh accurately, but its derivatives could differ from both rebuilt meshes and OCCT solids.

## Reproduce on CPU

Run from the CAD repository root in PowerShell with the supplied dcad package for kernel `89313c1d71e6d24689a8e82b5d27772f9d2a57ae`. Python 3.12.11, CadQuery 2.8.0, OCP 7.9.3.1, NumPy 2.5.4, PyTorch 2.15.0+cu132 and SciPy 1.18.1 were used. The installed extension SHA-256 was `f32d8f41c4d47d6689afb26237bf5889aee1c6df45a537e6d4165da5d64bade9`. Both reports record hashes of the Python bindings too. The supplied build is an input to this experiment.

```powershell
$env:PYTHONPATH = (Resolve-Path .\target\layer\pkg).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/geometry.py
& $python -B -u validation/occt_inner/probe.py
```

The scripts overwrite [geometry.json](geometry.json) and [probe.json](probe.json). Exact STEP files go to `target/occt_inner/<name>.step`. Each record includes dimensions, with vector order given by the family bounds. See [models.py](../../../validation/occt_inner/models.py) for both construction paths, [geometry.py](../../../validation/occt_inner/geometry.py) for the tests and [probe.py](../../../validation/occt_inner/probe.py) for the isolation experiment.

## Independent solids

All lengths are in mm. Each pair uses the same construction with different free parameters. The formulas give the cross-sectional area. Volume is area times depth, including for the oblique extrusion.

| Family | Free parameters in order | Instance 0 | Instance 1 | Cross-sectional area |
|---|---|---|---|---|
| elbow | width w, height h, depth, X shear | 47, 32, 11, 6 | 36, 41, 8, −5 | 9w + 12(h − 9) |
| window | width w, slot width a, depth, Y rotation in degrees, X translation | 51, 15, 9, 24, −6 | 43, 9, 14, −17, 8 | 30w − 12a |
| triangle | height h, triangle base a, depth, X offset | 39, 18, 12, −7 | 32, 11, 7, 6 | 40h − 7a |
| round | width w, height h, depth, bore radius r | 53, 33, 8, 5.5 | 41, 42, 13, 3.25 | wh − 36(4 − π) − πr² |

The elbow uses a concave profile extruded along (shear, −2, depth). CadQuery builds a wire from relative lines. For the other families dcad uses interior sketch loops. OCCT cuts separate tools through stock, including a triangular prism on YZ and a cylindrical tool through a plate with 6 mm vertical edge fillets. The window rotates and translates after cutting. Every OCCT reference must validate as one solid with one shell.

## Shape results

CadQuery imported each dcad STEP into one valid root with one solid, a closed single shell and no extra faces. Across all eight, relative volume and area errors were below 1e−14 and centroid and sampled boundary distances below 1e−12 mm. These are numerical results on these fixtures, subject to OCCT import processing and floating-point variation. STEP acceptance limits were 1e−7 relative for volume and area, 1e−6 mm for centroid and 1e−5 mm for boundary.

All 12 meshes passed checks for positive signed volume, referenced vertices, triangle area above 1e−12 mm², opposite pairing of every directed edge and Euler characteristic 2 for the elbow or 0 for each through-hole. These checks do not rule out all self-intersections. The six planar meshes passed 1e−9 relative volume and area, 1e−8 mm centroid and 1e−6 mm boundary limits.

Worst errors across the two rounded specimens at each requested circle segment count follow. The kernel chooses the actual vertex counts.

| Segments | Vertices | Relative volume | Relative area | Centroid mm | Boundary mm | Passed |
|---:|---:|---:|---:|---:|---:|---:|
| 24 | 194 | 3.09e−4 | 3.99e−4 | 0.005539 | 0.028892 | 0/2 |
| 96 | 578 | 3.44e−5 | 4.44e−5 | 0.0006165 | 0.003213 | 2/2 |
| 384 | 1538 | 4.84e−6 | 6.25e−6 | 0.00008671 | 0.0004518 | 2/2 |
| Limit | | 1e−4 | 1e−4 | 0.001 | 0.005 | |

Volume alone would have accepted `round_0` at 24 segments (7.14e−5 relative error). The area, centroid and boundary all missed their limits. The outer arcs remove material when faceted and the faceted hole leaves extra material.

Boundary error is the larger of two sampled maxima. Each OCCT shell contributes vertices, 11 interior points per edge and a 7 × 7 interior UV grid per face filtered by the trim classifier. Mesh samples include every vertex, edge midpoint and triangle centroid. Distances go to the opposite shell using OCCT extrema or to the nearest triangle using plane projection and segment distances. The JSON gives both directions, counts, RMS and worst points. Sampling cannot certify a continuous Hausdorff bound.

## Which derivative does autograd reproduce?

We integrated volume, centroid and the six upper-triangular covariance components over signed tetrahedra. OCCT supplied volume, centroid and central inertia I. The covariance is (trace(I) identity / 2 − I) / volume. Each Jacobian covers all ten measurements against every free parameter. Finite differences use independent symmetric perturbations, in mm or degrees as applicable. Each count includes three step sizes per entry.

| Comparison | Steps | Absolute and relative limits | Failed entries / tested |
|---|---|---|---:|
| Same capture, frozen plan | 1e−4, 1e−5, 1e−6 | 1e−7, 1e−5 | 0 / 1,500 |
| Fresh dcad mesh | 1e−3, 1e−4, 1e−5 | 1e−7, 1e−5 | 167 / 1,500 |
| Fresh OCCT solid | 1e−3, 1e−4, 1e−5 | 1e−6, 1e−3 | 129 / 1,500 |

A comparison passes when absolute error ≤ absolute limit × measurement scale + relative limit × |FD|. Scales are 10,000 mm³, 10 mm and 100 mm² respectively. The tolerances are experimental criteria. JSON stores raw unscaled Jacobians and zero-based failure pairs in measurement, parameter order. All misses were on rounded specimens. At 96 segments each rounded specimen missed the same 16 rebuilt-mesh entries at all three steps. At 384 each still missed two OCCT entries at all three steps. Small steps can amplify numerical scatter in fresh tessellations.

### A derivative with a known zero

Take `round_0` at 96 segments. For a straight Z extrusion of a constant section, X and Z are independent under uniform volume sampling. Thus Cov(X,Z) and its derivative with respect to sketch height are both zero. In [probe.json](probe.json), compare the four records with index 0 at h = 1e−4 mm, using h for both the internal probe and external difference.

| Outer corners | Bore | Autograd | Frozen FD | Rebuilt FD |
|---|---|---:|---:|---:|
| Square | No | 2.78e−17 | 0 | 0 |
| Square | Yes | 8.41e−13 | 2.13e−10 | 2.13e−10 |
| Rounded | No | −0.00124643 | −0.00124643 | 9.82e−7 |
| Rounded | Yes | −0.00132040 | −0.00132040 | 1.04e−6 |

At the default internal probe of 1e−6 the last autograd value remains −0.00132040. OCCT FD at 1e−4 is about 9e−11 (row 6, column 1 in `round_0`, 96 segments). The discrepancy survives removing the bore. This isolates a difference in the frozen geometry response for rounded corners. It does not identify the responsible kernel operation.

The wider diagnostic sweep also records correspondence failures for large perturbations. Null frozen derivatives mark unavailable differences. Their raw exceptions are in the plus/minus arrays. An internal probe can raise `TopologyChangedError` with matching displayed signatures. The reported parameter can vary between runs. These diagnostic failures are separate from the three complete Jacobian comparisons above.
