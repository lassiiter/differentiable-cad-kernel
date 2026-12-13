# CPU recovery recheck on 32cc1d3a

All 27 public NodeOp controls passed from both imperfect starts on [build 253](attachment_moments.md). The [audit](operation_summary2531.json) checks observation agreement with the [independent survey](grip_regression253.json), the start values, strict descent, convergence, and each fitted parameter against the 0.1% limit. No fit exhausted the iteration budget.

| Requested circle segments | Fits passed | Worst relative dimension or angle error | Operation |
| --- | ---: | ---: | --- |
| [128](operation_fit2530.json) | 54/54 | 0.076394% | SweepHelix |
| [64 and 128](operation_fit2531.json) | 54/54 | 0.016551% | Difference |

The [original protocol](operation_recovery.md) and [solver](../../../../validation/occt_inner/operation_fit.py) are unchanged. The optimizer sees ten OCCT observables and a model initialized at the supplied start. One scalar per program is unknown. The two-resolution estimate applies (4 times the fine value minus the coarse value) divided by three to measurements and derivatives. Difference has essentially the same error in both runs. This extrapolation only corrects a particular form of discretization error.

All 108 trials passed fresh central differences at the start and finish at steps 0.0001 and 0.00005. Each recovered model passed the mesh and STEP comparisons with OCCT at its fitted dimensions. These are repeated controls with known designs and cannot establish coverage of all parameter combinations.

Run the [PowerShell commands](operation_repeat_commands253.json) from the CAD root after building pkg253 with [b253](attachment_commands253.json). The file suffixes 2530 and 2531 distinguish the two sampling policies on that same binary.
