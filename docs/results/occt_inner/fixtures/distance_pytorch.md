# Fitting CAD dimensions with signed distances in PyTorch

`CompiledProgram.signed_distance(theta, points)` evaluates distances in mm to a closed, oriented triangle mesh. Negative means material. The [Python API](../../../../python/solidgrad/cad.py) accepts points of shape (..., 3) and returns float64 distances with the last dimension removed. The [backward pass](../../../../python/solidgrad/autograd.py) combines contributions at shared vertices before applying the CAD pullback. Both parameter and point derivatives use the same capture.

```python
import dcad
import torch

m = dcad.Model()
w = m.param("width", 4.)
part = m.compile(m.cube(w, 5., 6.))
theta = torch.tensor([4.], dtype=torch.float64, requires_grad=True)
points = torch.tensor([[4.5, 2., 3.], [3.5, 2., 3.]], dtype=torch.float64, requires_grad=True)
d = part.signed_distance(theta, points)
dw, dp = torch.autograd.grad(d.sum(), (theta, points))
# d = [0.5, -0.5], dw = [-2], both point gradients = [1, 0, 0]
```

The native query runs on CPU. For large world offsets, supply coordinates as float64 before the first addition of the placement. Use a single closed surface or disjoint solids. Internal faces of overlapping shells remain candidates for the shortest distance. The derivative is first order on the active branch. At ties one branch wins. Exact zero distance has no direction in this implementation and raises DiffError when its upstream gradient is nonzero. See the [Rust query tests](query.md).

[PyTorch gradcheck](distance_api185.json) passed jointly for dimensions and points. The [API test](../../../../validation/occt_inner/distance_api.py) also covers repeated samples, scalar and empty outputs, noncontiguous batches, float32 gradient storage, masked contact, invalid inputs and stale capture rejection.

## Five signed observations

The [solver](../../../../validation/occt_inner/distance_fit.py) varies width, thickness and radius in a rotated L profile. It knows the pose and sketch family. Measurements come from point-to-face distances signed using an independent OCCT solid. The model defaults are the imperfect starts (12, 6, 1.6) and (16, 3.5, 0.9) mm. The unknown dimensions (14.25, 4.5, 1.25) mm enter only target generation and scoring. Each step solves the least squares problem for the complete native Jacobian. The stopping threshold is a maximum proposed change below 1e−8 mm, with at most ten evaluations.

The [18 histories](distance_fit185.json) cover both starts and offsets t × (1, −2, 3) mm for t = 0, 10⁷ and 10⁹. All five stations are outside material on the target, including three inside the bore. Maximum radius errors were 0.000654 mm for 96 samples, 0.000142 mm for 192 and 0.0000298 mm for the estimate (4 × fine − coarse)/3. The last estimator is validation code. Width errors stayed below 3.27e−8 mm and thickness errors below 2.87e−12 mm.

Weighted distance derivatives at both starts and 96 samples were checked by fresh central differences at 1/512 and 1/1024 mm. Maximum absolute dimensional errors were 3.07e−10, 2.68e−7 and 3.42e−5 with increasing placement. Point derivatives agreed within 7.37e−13 throughout.

## Material-side stations and convergence

The [phase experiment](../../../../validation/occt_inner/distance_phase.py) uses four material-side stations 2.2 mm from the known bore center and the two outer probes. With 96 segments, maximum radius error ranged from 2.09e−8 mm along sampled directions to 0.000670 mm at the half-chord direction. At 192 segments the worst error over the same angles fell below 0.000168 mm. See all [48 histories](distance_phase186.json). Probe direction can produce a substantial bias even for a small residual.

**22 of 66 world-space solves hit the budget.** These are all runs at t = 10⁹. The largest remaining update was 6.54e−8 mm, rounding up. We [replayed all 22](distance_local187.json) after subtracting the known placement from the already rounded world coordinates and solving with the part at the origin. The observations, starts and threshold stayed fixed. All reached the stopping criterion within three evaluations. The largest final update was below 7.78e−11 mm. Parameters moved by at most 6.46e−8 mm from the raw solve, so this resolved the numerical stopping problem while leaving polygon bias in place.

## Reproduction

The [summary](distance_summary185.json) verifies one CPU extension with SHA-256 `b1e9c445f6eb0c884bf2e212c293d04b6dc4017869344feace76daf545e74143` at `target/occt_inner/pkg185`. After the [full Rust run](query_summary184.json), the two changed binding crates passed six Rust tests. The selected 28 Python tests and all 27 operation controls passed. See the [PowerShell commands](distance_commands185.json).
