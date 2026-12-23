# Results

Measured in December 2026. **Correct** means that the volume is within 0.1% of the true one, and
nearly always within one part in a million. **Refused** means an error and no part.

The true volume is one that two of three exact kernels agree on (SolidGrad, Open CASCADE and
NVIDIA's usd-brep). Where no two agree, a count along thousands of lines, made without any kernel,
decides. The designs come from public data sets and are not included in this repository.

## Designs the kernel had not seen

Commit `5d7e9408`, with the [looser fit](guide.md#parts-with-rounded-dimensions) allowed up to 5e-6.

| Designs | Correct |
| --- | --- |
| Fusion 360 | 999 of 1,000 |
| Fusion 360, complex | 490 of 500 |
| DeepCAD | 996 of 1,000 |
| DeepCAD, complex | 967 of 1,000 |
| WHUCAD, with fillets, chamfers and shells | 875 of 889 |

- **Complex** means at least four profiles and an arc or a circle.
- **None of these was found wrong.** The others were refused, ran out of time, or had no answer to
  compare with. Ten of the complex DeepCAD designs could not be checked.
- **WHUCAD:** 1,000 designs were run. The other 111 have no known answer.
- **Faulty files:** some DeepCAD files store a half circle bending the wrong way, which puts a
  hole outside the part. Refusing those is right, but they count as refusals here.
- **One wrong part is known,** from another WHUCAD set. It is a hollowed part that comes out 1% too light.

**Without the looser fit** far more is refused. In an earlier sample of 1,000 complex DeepCAD designs,
666 were built without it and 981 with it.

## Compared with Open CASCADE

These designs were used to improve SolidGrad, so they favour it. SolidGrad is again commit
`5d7e9408` with the looser fit. Open CASCADE is 8.0.1.

| Correct | SolidGrad | Open CASCADE |
| --- | --- | --- |
| Fusion 360 | 998 of 1,000 | 1,000 of 1,000 |
| Fusion 360, complex | 488 of 500 | 491 of 500 |
| DeepCAD | 995 of 1,000 | 984 of 1,000 |
| DeepCAD, complex | 985 of 1,000 | 928 of 1,000 |
| WHUCAD | 880 of 881 | 874 of 881 |

A part with the right volume but clearly the wrong surface area is not counted as correct.

## Speed

Median milliseconds to build and measure a design, on one processor core. This was measured
at commit `67d70c28`, on designs that every kernel gets right.

| | DeepCAD | DeepCAD, complex | Fusion 360 |
| --- | --- | --- | --- |
| SolidGrad | 2.5 | 16 | 3.8 |
| SolidGrad with all gradients | 4.0 | 45 | not timed |
| Open CASCADE | 8.3 | 47 | 7.9 |
| NVIDIA usd-brep | 16 | 130 | 32 |

SolidGrad was called from Rust and the others from Python, which favours SolidGrad. The slowest
SolidGrad design took 0.8 seconds. Designs that need the looser fit are slower, up to 2.2 seconds.

## Gradients

- **Against adOCCT**, the version of Open CASCADE with automatic gradients. On 1,664 parts from Open
  CASCADE's own tests, adOCCT gave wrong derivatives on 588 and refused 2. SolidGrad refused 436 and
  got one shape wrong. SolidGrad has since been improved on the same parts: it now refuses 3, and
  none is wrong. On some parts it withholds a derivative that may exist. On the parts that were timed,
  it was typically 4 to 6 times as fast.
- **Where faces line up.** On 80 real designs and 339 random parts, SolidGrad gave about 51,000
  one-sided rates. None was wrong when compared with rebuilt parts, and 532 were withheld
  that seem to exist.

## Everyday parts

The [gate](../validation/README.md) builds 151 parts in SolidGrad and Open CASCADE and compares
shape, volume, area, gradients and the STEP file.

| Result | Parts |
| --- | --- |
| Correct | 137 |
| Close: Open CASCADE's own fitted fillet differs by up to 1e-5 | 5 |
| Open CASCADE has no comparable answer, so checked by rebuilding | 8 |
| Refused | 1 |
| Wrong | 0 |

For three curved fillets there is a separate check that uses no CAD kernel. It agrees with
SolidGrad.

## More detail

The [full test log](https://github.com/lassiiter/solidgrad/blob/5d7e94088/docs/architecture/new-core.md)
records every round, including the faults that were found and fixed. Studies of the kernel that this
one replaced are in the [old documentation](https://github.com/lassiiter/solidgrad/tree/5d7e94088/docs)
and the [benchmark archive](https://github.com/lassiiter/solidgrad-benchmarks).
