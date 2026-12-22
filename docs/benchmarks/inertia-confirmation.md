# A6 · Reserved slot inertia confirmation

All 96 programs passed the [predeclared checks](https://github.com/lassiiter/solidgrad-benchmarks/blob/331ca6fc9c2e8625c1d629cdf9759f909cc69766/results/architecture/a6-reserved-9d742691/PROTOCOL.md)
on the first run. The [default Jacobian](plate-inertia.md) and
[shared reverse pass](inertia-reverse.md) agreed with the independent
solid integrals and their derivatives across 384 pairs. Each native
STEP file reimported as one valid solid. There were no refusals or
skipped programs. Seed 137218 is now regression data.

[First run](https://github.com/lassiiter/solidgrad-benchmarks/blob/27b75c679081dc0f61b47ecfe4a19ba2dddb651d/results/architecture/a6-reserved-9d742691/first.jsonl) ·
[Error distributions](https://github.com/lassiiter/solidgrad-benchmarks/blob/27b75c679081dc0f61b47ecfe4a19ba2dddb651d/results/architecture/a6-reserved-9d742691/summary.json) ·
[Commands and hashes](https://github.com/lassiiter/solidgrad-benchmarks/blob/27b75c679081dc0f61b47ecfe4a19ba2dddb651d/results/architecture/a6-reserved-9d742691/manifest.json)

## Scope and accuracy

The [driver](https://github.com/lassiiter/solidgrad-benchmarks/blob/331ca6fc9c2e8625c1d629cdf9759f909cc69766/results/architecture/a6-reserved-9d742691/confirm.py)
drew 24 placements after publication of the protocol. Each generated
a prism and a through cut, with whole and split semicircles. Each
program used fresh and retained captures at 48 and 128 segments.
The reference integrates the middle rectangle and two semicircles,
transforms the second moments to the world frame and accounts for
the composite centroid. PyTorch differentiated that formula in
float64 with respect to radius, span, angle in degrees and x shift.

The table gives maximum component errors divided by the larger of
one and the absolute reference. The limit was 10⁻⁸. Each pass
used six unit loads and one signed loss. The last column compares
that loss gradient to the contraction of the six measured rows.

| Path | Evaluations | Tensor | 6 × 4 Jacobian | Signed gradient | Adjoint |
| --- | ---: | ---: | ---: | ---: | ---: |
| Default | 384 | 1.04 × 10⁻¹² | 5.88 × 10⁻¹³ | 4.25 × 10⁻¹³ | 2.04 × 10⁻¹⁵ |
| Shared | 384 | 1.04 × 10⁻¹² | 1.99 × 10⁻¹³ | 1.12 × 10⁻¹³ | 5.19 × 10⁻¹⁴ |

The smallest principal moment was 48.57 at unit density. The 192
direct capture checks passed for native columns, signed pullback,
volume and first moments. Across all 96 programs the independent
Jacobian had rank two for volume and first moments and four with
inertia. The [half-turn ambiguity](plate-inertia.md) remains.

## Exchange and perturbations

Open CASCADE checked one native STEP export per program from the
48-segment capture. Bounds matched to 5.05 × 10⁻¹⁶ scaled error.
At the required 10⁻¹⁴ integration tolerance, volume and centroid
errors were below 2.78 × 10⁻¹⁵ and 7.11 × 10⁻¹⁶ respectively.
Maximum tensor errors were 3.16 × 10⁻⁹, 1.46 × 10⁻¹⁰ and
1.16 × 10⁻¹⁰ at tolerances 10⁻¹⁰, 10⁻¹² and 10⁻¹⁴ respectively.
These 96 imports cover slot geometry away from contact.

Fresh central differences used absolute steps in mm or degrees,
compared with the 48-segment shared Jacobian. None of the 2,304
perturbed captures changed topology counts or mesh layout.

| Step | Programs above 10⁻⁶ | Maximum scaled difference |
| --- | ---: | ---: |
| 10⁻³ | 0 / 96 | 6.22 × 10⁻⁷ |
| 10⁻⁴ | 0 / 96 | 2.91 × 10⁻⁷ |
| 10⁻⁵ | 35 / 96 | 2.91 × 10⁻⁶ |

All 35 discrepancies were cuts. In 32 the worst entry was the angle
derivative of zz, and in two it was the shift derivative of xx.
These derivatives vanish by symmetry or translation invariance.
The two rebuilt entries differed by only one or two floating-point
increments. Dividing by twice the step magnified the rounding error.
In program 79 the yy angle derivative was 0.1827085412 from both
analytical methods. Fresh differences gave 0.1827085289, 0.1827086817
and 0.1827065716 in decreasing step order. The diagnostic threshold
and the separate analytical criteria are unchanged.

## Reproduction and limits

The [kernel](https://github.com/lassiiter/solidgrad/commit/9d742691a757be193b09554dec6aab77475bbf7e)
and release extension were unchanged at checkout `8e501a4a`.
The focused run passed 64 Python and four instrumented Rust tests.
The ordinary through-cut, shared tool and fillet checks matched A5.
The [full regressions and cost checks](inertia-reverse.md) apply to
the same code and were not rerun. No adOCCT or GPU comparison ran.
This internal confirmation leaves the [independent evaluation](../history/kernel-targets.md#independent-evaluation)
open.

From the benchmark repository at `27b75c6`, check the stored results
with NumPy and CPU PyTorch.

```bash
a=results/architecture/a6-reserved-9d742691
python -B "$a/audit.py" | diff -u "$a/summary.json" -
```
