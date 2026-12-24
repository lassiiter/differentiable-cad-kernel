<div align="center">

# SolidGrad: A Natively Differentiable CAD Kernel

[Tristan Lassiter](https://github.com/lassiiter)

[![License](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](LICENSE)
![Python](https://img.shields.io/badge/python-%E2%89%A53.10-blue.svg)
![Rust](https://img.shields.io/badge/core-Rust-orange.svg)

[Method](docs/architecture/new-core.md) · [Results](docs/results.md) · [User guide](docs/guide.md) · [Citation](#citation)

![A bracket and its normal velocity with respect to wall thickness, fillet radius and hole radius](docs/figures/teaser.png)

</div>

**Figure 1.** *(a)* A bracket built by SolidGrad. *(b–d)* The velocity of its surface along the outward
normal, for each of three design parameters. Red moves outward and blue inward. Rates are computed in
reverse mode ([source](docs/figures/teaser.py)).

## Abstract

> Parametric CAD models are controlled by a few dimensions, but conventional geometry kernels do not
> say how a shape responds when those dimensions change. SolidGrad is a boundary representation
> (B-rep) kernel that computes these derivatives as part of building the solid. Edges and vertices are
> defined implicitly, as the places where surfaces meet, so geometry and derivatives follow from the
> same equations. Discrete decisions use error bounds, and what cannot be decided is refused rather
> than approximated. With a tolerance suited to rounded input, SolidGrad correctly rebuilds 99.4% of
> 3,785 previously unseen designs with a verifiable answer, and none of them was found wrong. The
> kernel is written in Rust, works with PyTorch, reads STEP, and exports to STEP, OpenUSD, MJCF and URDF.

## Contributions

- **Derivatives for every modeling operation.** Sketches, extrusions, revolves, lofts, sweeps, Booleans, fillets, chamfers and shells.
- **One intersection method for all surfaces.** Planes, cylinders, cones, spheres, tori and B-splines share the same method. Direct formulas are only a shortcut for simple pairs, such as two planes.
- **Defined behavior where faces line up.** Where no gradient exists, the kernel says so and gives one-sided rates instead.
- **An evaluation** against Open CASCADE, NVIDIA usd-brep and adOCCT, with refusals and known errors reported.

## Method

Let $p$ be the design parameters and $S_i(u, v; p)$ the surfaces of a solid, with unit normals $n_i$.
At fixed $(u, v)$, each surface moves along its normal at the rate

```math
v_i = n_i \cdot \frac{\partial S_i}{\partial p}.
```

A point $x$ on an edge must stay on both of its surfaces, and a vertex on all three:

```math
n_i \cdot \frac{\partial x}{\partial p} = v_i \quad \text{for every surface } i \text{ through } x.
```

The derivative therefore comes from a small linear system at the solved point, not from
differentiating the iterations that found it. Integral properties are differentiated on the solid
itself, independently of any mesh. For a fixed function $f$ over a solid $\Omega$ with boundary velocity $v_n$,

```math
\frac{d}{dp} \int_{\Omega} f \, dV = \int_{\partial \Omega} f \, v_n \, dA.
```

Setting $f = 1$ gives the volume, and higher powers of position give the moments and inertia.
Construction steps use automatic differentiation. See [Method](docs/architecture/new-core.md) for
the representation, the error-bounded decisions, Booleans and blends.

## Capabilities

Every modeling and measuring operation carries derivatives with respect to its dimensions. The links lead to examples.

| Area | Operations |
| --- | --- |
| [Sketches](docs/guide.md#constrain-a-sketch) | Lines, arcs, Bézier curves and splines, with 16 kinds of geometric constraint, and [text](docs/guide.md#write-text) from a font file |
| [Solids](docs/guide.md#draw-curves-and-loft-between-sections) | Extrusions, revolves, ruled and smooth lofts, [sweeps](docs/guide.md#sweep-along-a-path) along lines, arcs and splines, and Booleans |
| [Changing faces](docs/guide.md#change-faces) | [Fillets](docs/guide.md#round-and-bevel-edges) with fixed or varying radius, chamfers with one or two lengths, shells, face offsets, moved faces and draft angles |
| [Selection](docs/guide.md#pick-faces-and-edges) | Faces and edges chosen by type, direction, size or position, again at every build |
| [Measurement](docs/guide.md#measure-distances) | Volume, area, inertia, distances, wall thickness, bounding boxes, signed distance and [cross-sections](docs/guide.md#cut-a-cross-section) |
| [STEP input](docs/guide.md#read-a-step-file) | Solids from a file, which have no parameters of their own but can be modified with new ones |

## Results

**Table 1.** Reconstruction of designs that the kernel had not been tested on before.
*Correct* means a volume within 0.1% of the reference, and nearly always within $10^{-6}$. Each row is the
latest version that was tested on new designs of that kind.

| Dataset | Designs | Correct | Refused or timed out | Not verifiable | Commit |
| --- | ---: | ---: | ---: | ---: | --- |
| Fusion 360 Gallery [1, 2] | 1,000 | **1,000** | 0 | 0 | `2e6531f7` |
| Fusion 360 Gallery, complex | 205 | **205** | 0 | 0 | `d9d54416` |
| DeepCAD [3] | 1,000 | **997** | 3 | 0 | `2e6531f7` |
| DeepCAD, complex | 1,000 | **993** | 7 | 0 | `2e6531f7` |
| WHUCAD [4], with fillets, chamfers and shells | 655 | **567** | 13 | 75 | `d9d54416` |

These runs allow a [looser fit](docs/guide.md#parts-with-rounded-dimensions) of $5 \times 10^{-6}$ of
the part's size, which is off by default. Without it, about a third of complex DeepCAD designs are refused.

**Table 2.** Comparison with other kernels, on a different sample from Table 1. The designs were new to
SolidGrad when this was measured, at commit `67d70c28`. Designs without a verifiable answer are left out.

| Correct results | Designs | SolidGrad, default | SolidGrad, looser fit | Open CASCADE 8.0.1 | NVIDIA [usd-brep](https://github.com/NVIDIA-Omniverse/usd-brep) 2.0.0 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fusion 360 Gallery | 1,000 | 947 | 979 | **1,000** | 952 |
| Fusion 360 Gallery, complex | 500 | 418 | 452 | **491** | 419 |
| DeepCAD | 999 | 915 | **995** | 984 | 950 |
| DeepCAD, complex | 1,000 | 664 | **975** | 928 | 794 |
| WHUCAD, with fillets, chamfers and shells | 865 | 811 | 813 | **862** | 423 of 437 |
| **Wrong without an error, all datasets** | | **4** | **4** | 70 | 14 |

SolidGrad's four wrong results are right at commit `5d7e9408`. NVIDIA's kernel was run on the first 500 WHUCAD
designs only. The other failures are refusals, timeouts or results that the kernel itself marks as invalid.

<p align="center">
  <img src="docs/figures/kernels.png" width="880" alt="A knob, a ribbed mount and a hollow pipe fitting. SolidGrad builds all three. Open CASCADE and NVIDIA usd-brep each stop or give an invalid solid partway through.">
</p>

**Figure 2.** Three parts that SolidGrad builds at its default settings and the other two kernels do not. All
get the same steps in the same order. *Knob*: the grip's tips are rounded, then its rim with the same radius.
*Ribbed mount*: the plate's corners and rim are rounded with one radius, then the rib's top into a half circle.
*Hollow fitting*: a pipe tee with a rounded seam is hollowed, then gets a lug with a fully round end. A failed
panel shows, faded, the last shape that the kernel returned. The second column shows how fast the surface
moves outward (red) or inward (blue) as one dimension grows, which the other two kernels do not compute.

The drawn sizes are ones where both other kernels fail, and the counts cover 24 sizes of each part. A result is right if its volume and area are within 0.1% of a reference.
The other kernels also got the [alternative settings](docs/figures/kernels.py) that were tried. These parts were
chosen because the others fail on them, so they do not measure how often that happens, as Table 2 does.
Another route often works: Open CASCADE made the references itself, with other steps or a slightly smaller radius.

**Table 3.** Median time in milliseconds to build and measure a design on one processor core, for designs
that every kernel gets right.

| Kernel | DeepCAD | DeepCAD, complex | Fusion 360 Gallery |
| --- | ---: | ---: | ---: |
| SolidGrad | **2.5** | **16** | **3.8** |
| Open CASCADE | 8.3 | 47 | 7.9 |
| NVIDIA usd-brep | 16 | 130 | 32 |

SolidGrad was called from Rust and the others from Python, which favors SolidGrad.

**Table 4.** Values and derivatives on 1,664 parts from Open CASCADE's own test suite.

| | Correct or close | Wrong | Derivative missing | Refused |
| --- | ---: | ---: | ---: | ---: |
| adOCCT [5] | 1,071 | 589 | 1 | 2 |
| SolidGrad, first run | 1,031 | 1 | 195 | 436 |
| SolidGrad, after fixing refusals on these parts | 1,436 | **0** | 224 | 3 |

One further part has no reference. The last row is not a held-out result, because these parts guided the fixes.

[Results](docs/results.md) gives the protocol and further comparisons.

## Installation

Requirements: Python 3.12, Rust, a C toolchain and [uv](https://docs.astral.sh/uv/). On Linux:

```bash
git clone --depth 1 https://github.com/lassiiter/solidgrad.git
cd solidgrad
uv venv --python 3.12
source .venv/bin/activate
uv pip install torch --index-url https://download.pytorch.org/whl/cpu
uv pip install 'maturin>=1.7,<2' numpy mujoco usd-core coacd
maturin develop --release --locked --uv
```

To use SolidGrad without changing it, install it straight from the repository. This compiles it, so it needs Rust and a C
toolchain too. There is no release on PyPI yet.

```bash
uv pip install "solidgrad @ git+https://github.com/lassiiter/solidgrad.git"
```

## Quick start

The following computes the derivative of a cup's mass with respect to its three dimensions, and
exports the part. Run it with `python examples/cup.py`.

```python
import torch
import solidgrad as sg

m = sg.Model()
r_bot, r_top, h = m.param("r_bot", 30.0), m.param("r_top", 38.0), m.param("height", 90.0)
cup = m.compile(m.revolve([(0, 0), (r_bot, 0), (r_top, h), (r_top - 4, h), (r_bot - 4, 6), (0, 6)]))

theta = cup.initial_theta(dtype=torch.float64)
verts, faces, meta = cup(theta)                 # a mesh that is differentiable in theta
mp = sg.mass_properties(verts * 1e-3, faces, density=1100.0)
mp["mass"].backward()                           # theta.grad: how the mass changes per mm

sg.export_part(cup, "out/cup", name="cup", density=1100.0)   # USD, MJCF, URDF and STEP
```

The [user guide](docs/guide.md) covers sketch constraints, measuring, fitting, one-sided rates and mesh precision.

## Limitations

- **Near misses.** Gaps between about $10^{-9}$ and $10^{-7}$ of the part's size are refused unless a looser fit is allowed.
- **Blends.** Some corners are refused, such as those where more than three rounded edges meet.
- **Freeform surfaces.** Surfaces with a side pinched to a point are refused.
- **STEP input.** Open sheets and solids made only of flat facets are refused. Of 3,135 solids in 649 public files, 2,896 are read and 200 are open sheets ([details](docs/results.md#reading-step-files)).
- **Scope.** Derivatives are first order.

The [full list](docs/architecture/new-core.md#limitations) is in the method description.

## Reproducibility

[Validation](validation/README.md) describes the comparison of 187 parts with Open CASCADE, which
generates its own geometry. 170 are correct, 6 are close, 11 have no comparable Open CASCADE result and are checked
by rebuilding, and none is refused or wrong. The designs in Table 1 are published in
[CAD Histories](https://github.com/lassiiter/cad-histories), with reference values and each source's own
license terms. [Contributing](CONTRIBUTING.md) explains how to run the test suite.

```
python/solidgrad          Python API
crates/solidgrad-kernel   geometry core (Rust, no dependencies)
crates/solidgrad-core     evaluates Python programs on the core
crates/solidgrad-py       Python bindings
tests/                    regression tests
benchmarks/               gradient audit and timings
validation/               independent checks against Open CASCADE
```

## Citation

There is no accompanying paper yet. If you use SolidGrad in your research, please cite the software:

```bibtex
@software{lassiter2026solidgrad,
  author  = {Lassiter, Tristan},
  title   = {{SolidGrad}: A Natively Differentiable {CAD} Kernel},
  year    = {2026},
  version = {0.1.0},
  url     = {https://github.com/lassiiter/solidgrad}
}
```

## Acknowledgements

SolidGrad began as a fork of [vcad](https://github.com/muni-works/vcad) by Municipal Robotics
Corporation. Its geometry core has since been rewritten. [Open CASCADE](https://dev.opencascade.org/)
is used as an independent reference, and is not part of the kernel.

## References

1. K. D. D. Willis et al. [Fusion 360 Gallery: A Dataset and Environment for Programmatic CAD Construction from Human Design Sequences](https://arxiv.org/abs/2010.02392). *ACM Transactions on Graphics*, 2021.
2. X. Dong et al. [HistCAD: Constraint-Aware Parametric CAD Histories for Evaluating Editability](https://arxiv.org/abs/2602.19171). arXiv:2602.19171. Source of the Fusion 360 design histories used here.
3. R. Wu, C. Xiao and C. Zheng. [DeepCAD: A Deep Generative Network for Computer-Aided Design Models](https://arxiv.org/abs/2105.09492). *ICCV*, 2021.
4. R. Fan et al. [A parametric and feature-based CAD dataset to support human-computer interaction for advanced 3D shape learning](https://doi.org/10.3233/ICA-240744). *Integrated Computer-Aided Engineering*, 32(1):75–96, 2025.
5. M. Banović et al. [Algorithmic differentiation of the Open CASCADE Technology CAD kernel and its coupling with an adjoint CFD solver](https://optimization-online.org/2017/03/5931/). *Optimization Methods and Software*, 33(4–6):813–828, 2018. Software: [adOCCT](https://github.com/dlr-sp/adOCCT).

## License

Released under the [Apache License 2.0](LICENSE). See [NOTICE](NOTICE) for attribution.
