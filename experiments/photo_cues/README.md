# Do single-photo normals or relative depth recover interior shape?

**Discard these losses for the full loop.** None of six variants met the
[decision rule](protocol.md). On nine Berkeley YCB objects, adding DSINE to the
outline reduced mean interior depth error by 10.4%, but helped only four objects.
The unchanged landmark seed was more accurate on the full 3D surface than every
refinement on average. The test concerns these models, inputs and loss weights.
It cannot establish that learned shape cues never help.

## Paired results

Errors are equal-weight means in mm, lower is better. Interior measures optical
depth more than four pixels inside the scan silhouette after removing one
median range offset per object. Absolute keeps the offset. Both charge 50 mm
per missing ray. Coverage averaged 98.8% or higher. Recess is visible upper
surface to central floor relief on the three open parts. Whole surface uses
bidirectional sampled point-to-triangle distances in registered 3D without
rescaling or alignment. Wins are strict improvements over the outline fit.

| Input to fit | Interior | Wins / 9 | Absolute | Recess | Wins / 3 | Whole surface |
|---|---:|---:|---:|---:|---:|---:|
| Landmark seed | 5.25 | 6 | 6.52 | 3.27 | 3 | 4.39 |
| Outline | 5.76 | — | 9.51 | 5.61 | — | 5.38 |
| + normals | 5.16 | 4 | 8.92 | 3.20 | 3 | 5.22 |
| + depth | 6.51 | 4 | 10.39 | 6.48 | 2 | 5.90 |
| + both | 6.50 | 2 | 10.38 | 5.37 | 2 | 5.85 |
| + zoom normals | 5.67 | 4 | 10.07 | 4.76 | 2 | 5.71 |
| + zoom depth | 5.88 | 5 | 9.65 | 6.43 | 1 | 5.68 |
| + zoom both | 5.69 | 4 | 9.98 | 6.00 | 1 | 5.75 |

| Interior error (mm) | Seed | Outline | Normals | Depth | Both | Zoom normals | Zoom depth | Zoom both |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Bowl | 1.97 | 4.65 | 3.14 | 7.08 | 7.95 | 4.43 | 7.50 | 5.85 |
| Mug | 6.21 | 7.40 | 5.27 | 5.19 | 5.07 | 6.02 | 5.58 | 6.06 |
| Plate | 1.79 | 1.91 | 3.20 | 1.80 | 2.69 | 1.54 | 3.28 | 2.23 |
| Mustard | 11.82 | 10.46 | 10.68 | 10.15 | 10.34 | 10.69 | 10.34 | 10.30 |
| Cleanser | 13.19 | 11.20 | 11.37 | 11.16 | 11.28 | 11.24 | 11.16 | 11.21 |
| Soup can | 3.27 | 4.85 | 3.84 | 6.61 | 5.59 | 4.67 | 1.93 | 2.41 |
| Sugar | 2.23 | 2.15 | 2.42 | 2.49 | 2.46 | 2.47 | 4.04 | 3.06 |
| Crackers | 4.06 | 4.14 | 4.21 | 4.57 | 4.56 | 4.74 | 5.34 | 6.17 |
| Meat tin | 2.68 | 5.07 | 2.31 | 9.56 | 8.56 | 5.24 | 3.77 | 3.91 |

### What improved on the vessels?

The 320-pixel normal term improved relief on all three. The plate's broader
interior got worse. Breaking the relief into its two heights after scoring
helps explain the discrepancy. The upper surface (95th percentile of visible
world Z) moved closer to the scan, while the central floor moved farther away
on **each** vessel. The seed already had a plausible floor from an explicit
prior. A recovered relief alone would have overstated the benefit.

| Mean absolute error across three vessels (mm) | Seed | Outline | Normals | Zoom depth |
|---|---:|---:|---:|---:|
| Upper surface | 3.61 | 6.90 | 1.33 | 6.17 |
| Central floor | 1.22 | 1.43 | 3.53 | 0.86 |
| Difference in heights | 3.27 | 5.61 | 3.20 | 6.43 |

Zoom depth had a low central floor error, yet worsened the average relief and
whole surface. These scan-based proxies are susceptible to holes and occlusion.
No hidden wall thickness was measured. No per-object winners were combined.

## Scope and controls

- One calibrated view 00 per object from the renderer's Berkeley YCB pack.
  The table plane anchors scale. The original six development cases plus a
  plate, cleanser and meat tin use supplied single-view box prompts and
  corner or rim/base landmarks. Masks come from SAM on that frame. No
  archived segmentation, scan, other camera or reference size guided the fits.
- The 320 × 320 crops are challenging. The mug interior is almost black.
  For the zoom control we recovered the same JPEG crop at 560 or 562 pixels
  (1853 for the mug), checked that bilinear reduction reproduced every input
  RGB pixel, then cropped to 1.4 times the longer box side and resized to 512.
  Intrinsics follow the crop. Predictions map back to the same 320 grid.
  Zoom changes framing and context along with detail. The mask stays fixed.
- Programs were fixed by visual inspection. Round profiles approximate the
  bottles, a tapered solid approximates the soup can and boxes approximate
  the cartons and rounded meat tin. Wall offset and floor fraction can vary
  on the plate, bowl and mug. The mug handle is a separate overlapping mesh.
  Model mismatch and pose contribute to these errors. No structural selection,
  STEP export, validity certification or full agent loop was attempted.
- Each fit uses dcad with external table translation and yaw, one common
  landmark start, 36 objective evaluations with bounded Adam steps,
  a weak quadratic prior and the best observed objective. The CPU outline
  term matches projected boundaries in both directions. This differs from
  the pilot's GPU mask loss. Visibility and matches refresh each proposal
  and stay fixed during its backward pass. This approximates boundary gradients.
- [DSINE](https://github.com/baegwangbin/DSINE/tree/ef0c2afa32b4dd19cb8ca4567c652802cd92591c)
  uses calibrated rays. Compare its field at moving material points with
  negated dcad corner normals in right/down/forward coordinates.
  [Depth Anything V2 Small](https://huggingface.co/depth-anything/Depth-Anything-V2-Small-hf)
  supplies relative disparity. Compare standardized disparity with standardized
  inverse CAD ray depth. Neither contributes a metric scale measurement.
  Use robust penalties inside an eroded foreground mask, with no learned
  uncertainty model. Weights, masks and step budget were fixed across objects.
- All 63 fits completed with zero logged rejected proposals. CPU fit time was
  149.9 s total, 2.00–2.64 s per object on average by variant. SAM averaged
  11.92 s. Normals and depth averaged 3.36 and 3.01 s on the small inputs,
  23.17 and 6.22 s on zoom. These wall times exclude model loading and varied
  with shared-machine contention. No CUDA job ran.

## Kernel check

[Random scalar projection tests](checks.json) separately compare position,
split-corner normal and external pose gradients at each seed with fresh
rebuilds at steps 0.0002 and 0.001 in native units (mm, fractions, radians).
For the installed binary, the native shape-to-position backward pass disagreed
on the five revolved profiles and the taper. A separate cone check below has
an analytic reference. This is a finding about the loaded binary, whose exact
build revision is unknown. It was reported to the validation thread.

The experiment uses the native backward pass for box positions and all corner
normals. For other positions it differentiates fresh dcad vertices by central
differences at 0.002 mm or 0.0001 for floor fraction. Probes guard topology,
array sizes and point displacement. Coplanar annular triangles can reorder on
rebuild, so this check does not require identical face ordering. It assumes
stable vertex correspondence. Against 0.001 probes, the maximum projected
shape-gradient difference divided by max(1, reference norm) was 0.00201 for
hybrid positions and 0.000277 for normals. This smoke test does not certify
all directions or rendered gradients. A trial increasing the native probe to
0.001 triggered a local topology rejection on the cleanser. No kernel fix here.

```python
import dcad, torch
m = dcad.Model()
p = [m.param(k, v) for k, v in zip("abh", [32., 33., 97.])]
m = m.compile(m.cone(*p, segments=96))
x = torch.tensor([32., 33., 97.], dtype=torch.float64, requires_grad=True)
def radius(x):
    v = m.forward_with_normals(x, circle_segments=64, height_segments=2,
                               mesh_dtype=torch.float64)[0]
    return v[:, :2].norm(dim=1).mean()
print(torch.autograd.grad(radius(x), x))
print([(radius(x+i)-radius(x-i)).item()/.002 for i in .001*torch.eye(3, dtype=x.dtype)])
```

Native gave [−10.3906, 11.0504, −0.1105]. Fresh gave [0.49484536,
0.49484536, −0.00000093]. Two 96-point rings plus two axial centers imply
[96/194, 96/194, 0] for this tessellation.

## Reproduction and audit

[Predictions and incumbent histories](frozen.json) were frozen at
`5a767daa2b5ab991b67b2cb85672e13a02270b31` before scan scoring.
[Scores](scores.json) and [an independent scoring replay](replay.json)
agree exactly on the interior and recess errors. Maximum whole-surface
difference was 0.00108 mm or less. This replay rebuilds the frozen predictions.
It does not repeat optimization. The CPU Warp run reported no CUDA device as
expected. SAM setup initially tried an unavailable private config attribute,
then recorded the local model snapshot revision instead.

Kernel branch base `6097cc97f3191f01f3f6c974a35a8d4db29f3142`.
Renderer inputs and helpers at `8ceb1322e7aa98c901c48a9070acd729787593b2`
were unchanged in the relevant files through `e18a2e6`. Python 3.12 loaded
the renderer environment's dcad extension, SHA-256
`c94ee1be2ffee8368e0efc17b8766460f91d593031a47d7a061615d685813ea2`.
Torch 2.15.0+cu132, torchvision 0.29.2+cu132, transformers 5.27.0,
NumPy 2.5.4, SciPy 1.18.1, trimesh 5.2.2, warp-lang 1.20.0, Pillow 13.0.0
and h5py 3.16.0. The raw packets, weights and dependencies are excluded
from Git. The local renderer pack and cached SAM and depth snapshots named
in frozen.json are required for a fresh fit.

Run from this folder in PowerShell. The original execution used a separate
writable output directory for the scripts, with DSINE_HOME pointing to the
experiment scratch folder. For a fresh fit use a new directory containing
only the Python scripts and protocol.md so frozen.json cannot be overwritten.
For a read-only check of the archived tables, run just verify.py.

```powershell
$idr = "C:/Users/Lassiter/Documents/GitHub/inverse-differentiable-renderer"
$py = "$idr/.venv/Scripts/python.exe"
& $py verify.py
# Fresh directory only
New-Item -ItemType Directory scratch
git clone https://github.com/baegwangbin/DSINE.git scratch/DSINE
git -C scratch/DSINE checkout ef0c2afa32b4dd19cb8ca4567c652802cd92591c
curl.exe -fLsS https://huggingface.co/camenduru/DSINE/resolve/main/dsine.pt -o scratch/dsine.pt
Get-FileHash scratch/dsine.pt
& $py -m pip install --no-deps --target scratch/packages geffnet==1.0.2 embreex==4.4.0.post1
$env:DSINE_HOME = (Resolve-Path scratch).Path
$env:PYTHONPATH = "$env:DSINE_HOME/packages;$env:DSINE_HOME/DSINE;$idr;$idr/src"
$env:CUDA_VISIBLE_DEVICES = "-1"
$env:HF_HUB_OFFLINE = "1"
$env:WARP_CACHE_PATH = "$PWD/scratch/warp"
& $py prepare.py "$idr/runs/berkeley_ycb/evidence"
& $py detail.py "$idr/runs/berkeley_ycb"
& $py check.py
& $py fit.py
Get-FileHash frozen.json
& $py score.py "$idr/runs/berkeley_ycb/raw_cache" scores.json
& $py score.py "$idr/runs/berkeley_ycb/raw_cache" replay.json
& $py verify.py
```
