# Results

This page reports how SolidGrad compares with other geometry kernels on public CAD designs, on Open
CASCADE's own tests, and on a fixed set of parts. All runs are from December 2026.

## Protocol

**Kernels.** SolidGrad at commit `5d7e9408` unless noted, Open CASCADE 8.0.1, NVIDIA usd-brep 2.0.0,
and adOCCT `698dfb21` with CoDiPack 3.1.3. SolidGrad's [looser fit](guide.md#parts-with-rounded-dimensions)
is allowed up to $5 \times 10^{-6}$ of the part's size.

**Reference volume.** The value on which two of the three exact kernels agree to $10^{-6}$. For the
sketch-and-extrude designs, a count along thousands of lines, made without any kernel, must confirm
it. That count also decides where no two kernels agree, to about 0.1%. SolidGrad is itself one of the
three kernels.

**Outcomes.** *Correct* is a volume within 0.1% of the reference, and nearly always within $10^{-6}$. A part
with the right volume but clearly the wrong surface area is not correct. *Refused* is an error and no part.
*Not verifiable* means that there is no reference.

**Sampling.** Designs were drawn at random before the kernel ran on them. *Complex* means at least four
profiles and an arc or a circle. The datasets are cited in the [README](../README.md#references). Their
designs are not included here, for licensing reasons.

## Unseen designs

**Table 1.** Designs that no earlier test or fix had used. Each row is the latest version that was tested on new
designs of that kind. No unused complex Fusion or WHUCAD designs were left for `2e6531f7`.

| Dataset | Designs | Correct | Refused or timed out | Not verifiable | Commit |
| --- | ---: | ---: | ---: | ---: | --- |
| Fusion 360 Gallery | 1,000 | 1,000 | 0 | 0 | `2e6531f7` |
| Fusion 360 Gallery, complex | 205 | 205 | 0 | 0 | `d9d54416` |
| DeepCAD | 1,000 | 997 | 3 | 0 | `2e6531f7` |
| DeepCAD, complex | 1,000 | 993 | 7 | 0 | `2e6531f7` |
| WHUCAD, with fillets, chamfers and shells | 655 | 567 | 13 | 75 | `d9d54416` |

- **No verifiable result was wrong.** Three complex DeepCAD results were first scored as wrong, by about 0.5%. A finer
  line count showed that they are right, and they are counted as correct.
- **Faulty input.** Some DeepCAD files store a half circle bending the wrong way, which puts a hole
  outside the part. Refusing those is right, but they count as refusals here. They are 5 of the 10 DeepCAD designs
  that fail.
- **Earlier version.** At `5d7e9408`, 4,327 of 4,379 verifiable new designs were correct (98.8%), and none was wrong.
- **Errors found later.** In the earlier WHUCAD samples, some hollowed parts came out 0.1% to 1.1% too small, without
  an error. No two kernels agreed on them, so they had been counted as not verifiable. This is fixed at `2e6531f7`, and
  described under [later fixes](#later-fixes).
- **Effect of the looser fit.** In an earlier sample of 1,000 complex DeepCAD designs, 666 were built
  without it and 981 with it.

## Comparison with other kernels

**Table 2.** A different sample from Table 1. These designs were new to SolidGrad when this was
measured, at commit `67d70c28`. Designs without a verifiable answer are left out.

| Correct results | Designs | SolidGrad, default | SolidGrad, looser fit | Open CASCADE 8.0.1 | NVIDIA [usd-brep](https://github.com/NVIDIA-Omniverse/usd-brep) 2.0.0 |
| --- | ---: | ---: | ---: | ---: | ---: |
| Fusion 360 Gallery | 1,000 | 947 | 979 | **1,000** | 952 |
| Fusion 360 Gallery, complex | 500 | 418 | 452 | **491** | 419 |
| DeepCAD | 999 | 915 | **995** | 984 | 950 |
| DeepCAD, complex | 1,000 | 664 | **975** | 928 | 794 |
| WHUCAD, with fillets, chamfers and shells | 865 | 811 | 813 | **862** | 423 of 437 |
| **Wrong without an error, all datasets** | | **4** | **4** | 70 | 14 |

- **Wrong without an error.** For Open CASCADE these are 26 wrong volumes and 44 right volumes with too much
  surface, all on sketch-and-extrude designs. SolidGrad's four are on WHUCAD, and give the
  right result at commit `5d7e9408`.
- **Other failures** are refusals, timeouts, crashes, or results that the kernel's own check marks as invalid.
- **NVIDIA usd-brep** was run on the first 500 WHUCAD designs only, of which 437 are verifiable.
- **Manifold**, which works with triangles instead of exact surfaces, was also run on the sketch-and-extrude
  designs. It gets 3,492 of 3,499 within 0.1%, and 7 wrong without an error.

**Table 3.** The same samples at commit `5d7e9408`, with the looser fit. SolidGrad was improved using these
designs in between, so this comparison favors it.

| Correct results | Designs | SolidGrad | Open CASCADE | NVIDIA usd-brep |
| --- | ---: | ---: | ---: | ---: |
| Fusion 360 Gallery | 1,000 | 998 | **1,000** | 952 |
| Fusion 360 Gallery, complex | 500 | 488 | **491** | 419 |
| DeepCAD | 999 | **995** | 984 | 950 |
| DeepCAD, complex | 1,000 | **985** | 928 | 794 |
| WHUCAD | 881 | **880** | 874 | 430 of 446 |

## Running time

**Table 4.** Median time in milliseconds to build and measure a design, on one processor core, at commit
`67d70c28`. The sample has 100 DeepCAD, 60 complex DeepCAD and 100 Fusion designs that every kernel gets right.

| Kernel | DeepCAD | DeepCAD, complex | Fusion 360 Gallery |
| --- | ---: | ---: | ---: |
| SolidGrad | **2.5** | **16** | **3.8** |
| SolidGrad, with all gradients | 4.0 | 45 | not timed |
| Open CASCADE | 8.3 | 47 | 7.9 |
| NVIDIA usd-brep | 16 | 130 | 32 |

SolidGrad was called from Rust and the others from Python, which favors SolidGrad. Its slowest design
in this sample took 0.8 s. Designs that need the looser fit are slower, up to 2.2 s.

## Derivatives

**Table 5.** Volume, area and centroid, with their derivatives, on 1,664 parts from Open CASCADE's own
tests. References are finite differences of rebuilt parts. *Correct* is within $10^{-6}$ plus the
uncertainty of the reference, and *close* within $10^{-3}$.

| | Correct | Close | Wrong derivative | Wrong value | Derivative missing | Refused |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| adOCCT, best set-up for each part | 1,009 | 62 | 588 | 1 | 1 | 2 |
| SolidGrad, first run (`eefc655b`) | 1,028 | 3 | 0 | 1 | 195 | 436 |
| SolidGrad, after fixing refusals | 1,421 | 15 | 0 | 0 | 224 | 3 |

One further part has no reference. The last row is not held out, because these parts guided the fixes. A
derivative is *missing* if it may exist but the kernel does not return it. On 150 of these parts that
both handle, SolidGrad's first version was a median of 6 times as fast as adOCCT.

**Where faces line up.** On 80 public designs and 339 random parts, SolidGrad returned about 51,000
one-sided rates. None was wrong when compared with rebuilt parts, and 532 were withheld that seem
to exist.

## Fixed set of parts

**Table 6.** The [gate](../validation/README.md): 187 parts chosen for this project, compared with Open
CASCADE in shape, volume, area, gradients and STEP output. Eleven of them have moved faces or draft angles,
and twelve have curved sketch sides or curved lofts.

| Outcome | Parts |
| --- | ---: |
| Correct | 170 |
| Close: Open CASCADE's fitted fillet or bevel differs by up to $10^{-4}$ | 6 |
| No comparable Open CASCADE result, checked by rebuilding | 11 |
| Refused | 0 |
| Wrong | 0 |

Three curved fillets are also checked by an integral that uses no CAD kernel, and it agrees with SolidGrad.

## Later fixes

**Table 7.** Designs that build on the earlier samples, before and after fixing what refused them. These
samples guided the fixes, so this is a regression test and not an estimate for unseen designs.

| Dataset | Designs | At `5d7e9408` | At `d9d54416` | At `097375f1` |
| --- | ---: | ---: | ---: | ---: |
| Fusion 360 Gallery | 1,000 | 998 | 999 | 999 |
| Fusion 360 Gallery, complex | 500 | 488 | 499 | 499 |
| DeepCAD | 1,000 | 995 | 995 | 997 |
| DeepCAD, complex | 1,000 | 984 | 986 | 990 |
| WHUCAD | 1,000 | 902 | 902 | 902 |

No design in these samples that built before is lost, and Table 5 is unchanged. In a later sample, two designs that built at
`d9d54416` are refused at `2e6531f7`. Up to `d9d54416` the fixes concern crossings that
almost touch, the order of faces around an edge, sketch corners that rounding crosses twice, and edges that pass
just beside a face. Those up to `097375f1` concern profiles that lie side by side, walls that almost line up, very
large radii, shells of chamfered parts, fillets almost as large as the corner they follow, cuts that end exactly on a
face, and arcs that touch their axis. None depends on a kind of surface.

A later sample contained 62 refused designs with a known answer. At `097375f1`, 29 of them build: 14 of 35 from Fusion
and DeepCAD and 15 of 27 from WHUCAD, one of which takes half a minute. These designs guided the fixes too. Of those still
refused, several have outlines that cross themselves, and in five WHUCAD designs a blend runs past the edge of its face.

The shells of three WHUCAD designs changed. Their volumes at `d9d54416` were 0.1% to 1.1% too small, without an error,
because the hollow cut into the walls beside an opened slot. One now agrees with Open CASCADE and NVIDIA usd-brep,
one with NVIDIA usd-brep only, and one has no valid reference.

## Reading STEP files

**Table 8.** 666 public STEP files: electronic components, mechanical parts and the samples of two STEP libraries.
They guided the work on the reader, so this is a regression test too.

| Files | Number |
| --- | ---: |
| Every solid read | 581 |
| Some solids refused | 36 |
| Not finished in 20 seconds | 6 |
| No solids in them, or not a STEP file | 43 |

These files hold 3,153 solids. 2,914 are read and 200 are refused because they are open sheets. The other 39 are
refused for reasons that the [method](architecture/new-core.md#limitations) lists.

Open CASCADE measured 2,720 of the solids too. Volume and area agree within 1e-6 for 2,662, and within 1% for another
41. The other 17 come from three component files and one sample. There Open CASCADE's own numbers contradict each
other, or a closed form or a fine mesh sides with SolidGrad.

## Full record

The [full test log](https://github.com/lassiiter/solidgrad/blob/d9d5441693000fdca876022b14c7c87e4c377b92/docs/architecture/new-core.md)
records every round, including the faults that were found and fixed. Studies of the kernel that this
one replaced are in the [old documentation](https://github.com/lassiiter/solidgrad/tree/5d7e94088/docs)
and the [benchmark archive](https://github.com/lassiiter/solidgrad-benchmarks).
