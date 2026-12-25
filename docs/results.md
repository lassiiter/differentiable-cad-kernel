# Results

This page compares SolidGrad with other geometry kernels and with other differentiable CAD tools. SolidGrad was tested at
commit `4f5c165f` on 24 and 25 December 2026. When a newer version is tested, its numbers replace these.

**Contents.** [Protocol](#protocol) · [Comparison with other kernels](#comparison-with-other-kernels) ·
[Comparison with differentiable CAD tools](#comparison-with-differentiable-cad-tools) ·
[Fixed set of parts](#fixed-set-of-parts) · [Reading STEP files](#reading-step-files)

## Protocol

**Kernels.** Open CASCADE 8.0.1, [NVIDIA usd-brep](https://github.com/NVIDIA-Omniverse/usd-brep) 2.0.0, and
[Manifold](https://github.com/elalish/manifold), which works with triangles instead of exact surfaces.

**Settings.** SolidGrad is run at its default and with its [looser fit](guide.md#parts-with-rounded-dimensions), which closes gaps
of up to $5 \times 10^{-6}$ of the part's size and is used only where the default refuses or warns. Open CASCADE is run at its default
and with a fuzzy value of the same size.

**Reference.** The volume on which two of the three exact kernels agree to $10^{-6}$. For the sketch-and-extrude designs, a count
along thousands of lines, made without any kernel, must confirm it. That count also decides where no two kernels agree, to about
0.1%. SolidGrad is itself one of the three kernels.

**Outcomes.** *Correct* means a volume within 0.1% of the reference, no clearly wrong area, and a result that the kernel's own check
does not call invalid. Designs without a reference are left out.

**Designs.** They were drawn at random before SolidGrad ran on them, from the Fusion 360 Gallery, DeepCAD and WHUCAD, which are cited in
the [README](../README.md#references). *Complex* means at least four profiles and an arc or a circle. Rows marked † use designs that
were seen while SolidGrad was being developed. Many designs from the same sources are published, with reference values, in
[CAD Histories](https://github.com/lassiiter/cad-histories). The unseen designs of this run are not included there.

## Comparison with other kernels

### Correct results

**Table 1.** Correct results on public designs. The best result in each row is bold.

| Dataset | Designs | SolidGrad, looser fit | SolidGrad, default | Open CASCADE, default | Open CASCADE, fuzzy | NVIDIA usd-brep |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Fusion 360 Gallery, lines and arcs | 1,000 | **1,000** | 997 | 996 | 992 | 968 |
| Fusion 360 Gallery, complex † | 500 | **500** | 486 | 491 | 485 | 420 |
| Fusion 360 Gallery, splines and ellipses | 456 | 437 | 434 | **454** | 453 | 349 |
| DeepCAD | 1,000 | **998** | 972 | 988 | 994 | 959 |
| DeepCAD, complex | 1,000 | **990** | 800 | 912 | 975 | 776 |
| WHUCAD, DeepCAD designs with added fillets, chamfers and shells | 896 | **892** | 890 | 871 | 871 | 870 |
| WHUCAD, drawn by hand † | 904 | **903** | 901 | 878 | 877 | 859 |
| Wrong, without an error or a warning | 5,756 | **0** | **0** | 90 | 39 | 19 |

- **Open CASCADE is ahead on splines and ellipses.** SolidGrad refuses 16 of these designs and does not finish 3 within 60 seconds.
- **Warnings.** SolidGrad's default warns when it builds a near miss as drawn. 143 of its correct results came with that warning, 79 of
  them on complex DeepCAD designs. Four more results there had a wrong area, each with the warning.
- **Wrong without an error.** Of Open CASCADE's 90, 34 are wrong volumes and 56 are right volumes with too much surface, because pieces
  drawn a tiny gap apart keep their inner walls. The fuzzy value repairs most of these and breaks some other designs. Used
  only where the default fails, it gives at most 7 more correct results in a row than the default.
- **Second measurement.** Four results of Open CASCADE were first counted as wrong because its own integral was off. A finer
  measurement of the same solids showed that they are right. NVIDIA's wrong results were not measured a second way.
- **Other failures** are refusals, timeouts, crashes, or results that the kernel's own check calls invalid.
- **Faulty input.** 8 of the 12 DeepCAD designs that SolidGrad refuses with the looser fit store a half circle bending the wrong way, which puts a hole
  outside the part.
- **No reference.** 104 and 96 of the 1,000 designs drawn for each WHUCAD row are left out, because no two kernels agree on them. On 27 and
  16 of these, SolidGrad and Open CASCADE both give a result and differ, so either could be wrong.
- **Manifold** gets 999, 500, 456, 997 and 996 correct on the five Fusion and DeepCAD rows, and 8 wrong. It has no fillets, so it was not
  run on WHUCAD.

### Running time

**Table 2.** Median time in milliseconds to build and measure a design, on one processor core with nothing else running. Only
designs that every kernel gets right are timed. The fastest exact kernel is bold.

| Dataset | Designs | SolidGrad | SolidGrad, with all derivatives | Open CASCADE | NVIDIA usd-brep | Manifold |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Fusion 360 Gallery, lines and arcs | 100 | **3.1** | 4.3 | 7.1 | 46 | 5.8 |
| Fusion 360 Gallery, complex † | 60 | **12** | 70 | 36 | 123 | 45 |
| Fusion 360 Gallery, splines and ellipses | 60 | 94 | 101 | **40** | 77 | 14 |
| DeepCAD | 100 | **2.4** | 2.8 | 6.3 | 21 | 1.5 |
| DeepCAD, complex | 60 | **9.9** | 30 | 45 | 100 | 31 |
| WHUCAD, drawn by hand † | 60 | **8.8** | 15 | 23 | 64 | not run |

- **Slow designs.** SolidGrad is slower than Open CASCADE on 42 of the 60 spline designs, and its slowest took 15 s. On the WHUCAD designs its
  median is lower, but its total is higher, 5.1 s against 2.0 s, because a few designs take over a second.
- **Conditions.** SolidGrad was called from Rust and the others from Python, which favors SolidGrad a little. It was timed at its default. Designs
  that need the looser fit are slower.

## Comparison with differentiable CAD tools

These tools return derivatives with respect to the dimensions of a part. References are finite differences of parts rebuilt with
standard Open CASCADE. SolidGrad had been run on the Open CASCADE tests, and on designs from these datasets, during its development. As far as is
known the other tools had not, so this is not a blind comparison.

### Volume and area

**Table 3.** Parts on which volume, area and all their derivatives are within 0.1% of the reference.

| Dataset | Parts | SolidGrad, default | [Engineering Sketch Pad](https://acdl.mit.edu/ESP/) 1.30 | [evgunter/cad](https://github.com/evgunter/cad) `5ab4a98b` | [vcad](https://github.com/muni-works/vcad) `3a1911db`, 32 segments | vcad, 128 segments |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Fusion 360 Gallery | 100 | **98** | 88 | 90 | 54 | 84 |
| Fusion 360 Gallery, complex | 100 | **92** | 59 | 59 | 41 | 44 |
| DeepCAD | 200 | **199** | 176 | 186 | 137 | 176 |
| DeepCAD, complex | 100 | **89** | 63 | 58 | 35 | 40 |
| WHUCAD, with fillets, chamfers and shells | 100 | **99** | 89 | 70 | 25 | 33 |
| **All designs** | 600 | **577** | 475 | 463 | 292 | 377 |
| Open CASCADE's own tests | 1,663 | **1,652** | 881 | 888 | 832 | 871 |

**Table 4.** Outcomes on the 600 designs.

| Tool | Right | Wrong derivative | Wrong value | Derivative missing | Refused or failed | Not supported |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SolidGrad | 577 | 0 | 1 | 18 | 4 | 0 |
| Engineering Sketch Pad | 475 | 115 | 0 | 5 | 5 | 0 |
| evgunter/cad | 463 | 17 | 0 | 43 | 72 | 5 |
| vcad, 32 segments | 292 | 13 | 161 | 65 | 69 | 0 |
| vcad, 128 segments | 377 | 11 | 55 | 73 | 84 | 0 |

- **SolidGrad** mostly falls short by declining to give a derivative. With the centroid included, it is right on 503 of the 600 designs and
  lacks a derivative on 92. Its one wrong value depends on whether two almost touching pieces are read as joined.
- **Engineering Sketch Pad** builds nearly all solids correctly. What differs is the derivative that it reports for its built-in volume and area, mostly
  where a Boolean cuts a curved face. The surface velocities that it computes are much better. On 300 parts that were wrong or only
  close, integrating them on a finer mesh gave the right volume derivative for 285. It uses finite differences for fillets, chamfers, shells, revolves
  and tori, which affects 82 of the 600 designs.
- **evgunter/cad** is mostly limited by refusals and missing derivatives. It gives no centroid.
- **vcad** differentiates its mesh, so curved parts carry the error of the mesh. About half of its wrong results at 32 segments, its default, are
  such errors, which halve with each refinement. SolidGrad began as a fork of vcad.
- **Easier designs.** All sets except DeepCAD were drawn from designs that both Open CASCADE and NVIDIA usd-brep get right, so these shares cannot be
  compared with Table 1. This helps Engineering Sketch Pad most, because it is built on Open CASCADE.
- **Doubtful references.** Five parts count against SolidGrad although their reference is in doubt. They are kept, because leaving them out after
  seeing its score would favor it.
- **Time.** The median time per parameter was 3.1 ms for vcad, 5.9 ms for evgunter/cad and 46 ms for Engineering Sketch Pad, each on parts that the tool
  gets right. SolidGrad was not timed under these conditions.
- **Tools based on distance fields.** [TorchCAD](https://pypi.org/project/torchcad/) 0.1.0, [cadjoint](https://pypi.org/project/cadjoint/) 0.2.0 and
  [brepax](https://pypi.org/project/brepax/) 0.7.0 describe a shape on a grid. They were tried only on 100 simple shapes. On a grid of 128³ their median
  derivative errors were 0.1%, 0.5% and 0.7%, on the 94, 94 and 51 shapes that they answered.

### Volume, area and centroid, against adOCCT

[adOCCT](https://github.com/dlr-sp/adOCCT) is Open CASCADE with automatic differentiation. It was tested at commit `698dfb21`, with Open CASCADE 7.9.0
and CoDiPack 3.1.3.

**Table 5.** Volume, area and centroid with their derivatives, on 1,664 parts from Open CASCADE's own tests †. *Correct* is within
$10^{-6}$ plus the uncertainty of the reference, and *close* within $10^{-3}$. One part has no reference.

| Kernel | Correct | Close | Wrong derivative | Wrong value | Derivative missing | Refused |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| SolidGrad | **1,624** | 20 | **0** | **0** | 19 | **0** |
| adOCCT, best set-up for each part | 1,009 | 62 | 588 | 1 | 1 | 2 |

On four of these parts the fillet that Open CASCADE builds is taken to be inaccurate, and SolidGrad is checked only against its own rebuilds. With
Open CASCADE as the reference, they count as 2 wrong values and 2 wrong derivatives. For one of the four
(`blend/simple/H8`), Open CASCADE's own check calls its result invalid, so that part does not settle which kernel is right.

**Table 6.** Median time in milliseconds to build a part and compute all derivatives, on one processor core. Only parts that both get right are timed, with
adOCCT's fastest set-up that is right on each. Both were called from compiled programs.

| Parts | Timed | SolidGrad | adOCCT | Median ratio | SolidGrad faster on |
| --- | ---: | ---: | ---: | ---: | ---: |
| Open CASCADE's own tests † | 300 | **4.2** | 22 | 7.7 | 272 |
| DeepCAD designs | 186 | **2.4** | 16 | 7.6 | 185 |

## Fixed set of parts

**Table 7.** The [gate](../validation/README.md): 204 parts chosen for this project, compared with Open CASCADE in shape, volume, area,
gradients and STEP output.

| Outcome | Parts |
| --- | ---: |
| Correct | 179 |
| Close, because Open CASCADE's fitted blend differs | 11 |
| No comparable Open CASCADE result, checked by rebuilding | 14 |
| Refused | 0 |
| Wrong | 0 |

## Reading STEP files

**Table 8.** 649 public STEP files †: electronic components, mechanical parts and the samples of two STEP libraries.

| Files | Number |
| --- | ---: |
| Every solid read | 579 |
| Some solids refused | 23 |
| Not finished in 20 seconds | 4 |
| No solids in them, or not a STEP file | 43 |

These files hold 3,139 solids. 2,915 are read, and 200 are refused because they are open sheets. The other 24 are refused for reasons that the
[method](architecture/new-core.md#limitations) lists.

Of the solids that are read, 2,833 agree with Open CASCADE in volume and area within $10^{-6}$, and 59 within 1%. Six have no counterpart in Open
CASCADE. The other 17 come from three component files and one sample. There Open CASCADE's own numbers contradict each other, or a closed
form or a fine mesh sides with SolidGrad.
