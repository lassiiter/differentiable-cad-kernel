# Error contributions around a conical opening

The [diagnostic](../../../../validation/occt_inner/cone_terms.py) reconstructs the mesh volume derivative for changes in lateral position, floor, width and rise. It uses the [recorded OCCT and integral controls](comb240.json) and a 5e-5 mm central step. It excludes the end caps, whose volume relative to the apex is unchanged by those four edits. The remaining terms are the five planar pieces by the divergence theorem and the signed tetrahedra on the conical wall. A triangle on two generators has zero volume relative to the apex. The diagnostic only has to construct triangles in the angular sector containing the opening.

In the off-center 26-to-12 mm case at 96 cap segments and 64 construction intervals, the lateral derivative is 14.36057427 mm² against the integral value of 13.46175268 mm². The wall contributes 0.89880364 mm². The modeled derivative differs from the production autograd result by less than 1e-8 mm². The physical cone wall is tangent to rays from its apex, so the corresponding continuous contribution is zero.

[All 84 measurements](wall_terms241.json) include both taper directions and a shallow taper, two construction densities and seven cap densities. Connecting the entire hyperbolic side to one exterior cap vertex leaves a maximum scaled error of about 0.0136 on the off-center case even at 12,288 cap intervals. Merging the two angular chains instead brings all six modeled configurations below 0.001 at 768 intervals. At 384 intervals the latter method inverts triangles in some cases. The invalid counts use the radial component of each oriented triangle normal. This model tests a candidate meshing strategy and records its limitations. It does not change the production kernel.

Run from the CAD root with the environment used for the [preceding checks](cone_complements.md).

```powershell
$env:RAYON_NUM_THREADS = '2'
$env:PYTHONPATH = (Resolve-Path .\target\occt_inner\pkg240).Path
$env:CUDA_VISIBLE_DEVICES = '-1'
$env:OMP_NUM_THREADS = '1'
$env:OPENBLAS_NUM_THREADS = '1'
$env:MKL_NUM_THREADS = '1'
$python = '..\inverse-differentiable-renderer\.venv\Scripts\python.exe'
& $python -B -u validation/occt_inner/cone_terms.py
```
