# Joined through-bores on 32 reserved pairs

Round 59 tested the [frozen candidate](joined-integrated.md)
at `439b926d`. All 128 height fits on the new pairs reached
the target. Both drill orders passed all fine volume slopes.
Coarse radius slopes and ordinary tool differences remain
open. This study is limited to the opt-in native path and
does not establish general Boolean support.

## What was held out

The [protocol](../kernel-targets.md#integrated-joined-opening-evaluation)
was committed before running seed 364877. The 32 new pairs
use 12 × 10 × 8 mm boxes, cycling through plain, one vertical
round, four vertical rounds and all-edge rounds of 1.25 mm.
Draw two independent radii in [0.7, 1.1] mm, an overlap of
10 raised to a uniform exponent in [−5, −0.5] mm and a
uniform direction in [0, 360] degrees. Center the pair on
(6, 5) mm and rotate about X then Z by independent angles
in [−45, 45] degrees before translating each component by
up to 5 mm. Actual overlaps spanned 0.000010006 to 0.26542 mm.
Each draw was used in both orders and both 24 and 48 circle
settings without replacement. The independent sample size is
32, with repeated measurements on each physical pair.

The [development method](joined-integrated.md#scope-and-method)
is unchanged. Fit a 0.137 mm increase in height from 384
known 3D rim correspondences while fixing the other inputs.
Test initial and best handles. Compare analytic boundary
incidence, STEP reimport, independent OCCT cuts, mass, mesh,
derivative fields, reverse contractions, signed trials and
fresh radius probes. Changing height does not move the
intersection toward contact.

## Results by drill order


| Outcome | Original | Reversed |
|---|---:|---:|
| Captured and recovered height | 64/64 | 64/64 |
| Refused captures | 0/64 | 0/64 |
| Boundary, mesh, STEP and OCCT checks passed | 128/128 | 128/128 |
| Independent native direction checks passed | 1,888/1,888 | 1,888/1,888 |
| Signed retained trials accepted | 7,552/7,552 | 7,552/7,552 |
| Fresh builds matching ordered buffers at field tolerance | 256/256 | 256/256 |
| Fine volume slopes passed | 944/944 | 944/944 |
| Coarse volume slopes passed | 928/944 | 928/944 |
| Ordinary tool differences passed, larger step | 440/768 | 440/768 |
| Ordinary tool differences passed, smaller step | 536/768 | 536/768 |
| Fresh position differences passed | 80/128 | 80/128 |
| Fresh split-normal differences passed | 80/128 | 80/128 |
| Median full case time | 2.583 s | 2.617 s |
| Peak process memory | 809,044 KiB | 810,608 KiB |

Each solve took seven forward iterations and six accepted
steps without rejection. The maximum height error was
1.367e−5 mm. For all 128 paired state comparisons, heights
agreed exactly. The largest difference in STEP volume was
2.28e−13 mm³ and in centroid was 3.69e−15 mm. Swapping
the two tools back into physical order gave a maximum absolute
mesh volume rate difference of 1.55e−12 across 1,888 pairs.

### Accuracy and remaining failures

The largest relative STEP volume error against the closed
form was 8.89e−16. Worst support error was 1.23e−14 mm.
Centroidal inertia differed from independent rebuilds by
at most 1.88e−10 relative. Signed mesh volume error reached
0.1673%. Every fine slope passed with a maximum scaled error
of 0.9642%. All 32 coarse misses were the outer round radius
on fully rounded boxes, reaching 3.841%. This repeats the
development failure on every such coarse state.

Maximum absolute position and split-normal velocity errors
were 3.25e−9 and 3.35e−9. Corresponding relative errors
on nonzero fields were at most 1.42e−11 and 1.43e−11.
The largest adjoint discrepancy was 2.71e−13 and the largest
independent mixed loss discrepancy 4.26e−9. All 4,480
stock and pose central differences passed. All 3,072
extended tool comparisons passed, maximum 1.30e−8.

Ordinary tool differences missed 1e−6 on 1,120 of 3,072
comparisons, with identical failures on the retained mesh
and independent cosine-law probes. All misses occurred
at overlaps below 0.002779 mm. In the worst case, draw 23,
the original order at 24 segments and the second radius,
a step of 1.014e−6 mm covered a tenth of the overlap.
The ordinary errors were 0.38963336 on the native mesh
and 0.38963337 on the independent formula. The extended
difference error was 4.07e−9 or less on that probe.
This is consistent with near-contact truncation error.
Keep these misses visible under the original criteria.

All 512 independent fresh builds had distinct owners.
Their ordered triangles and face IDs matched, and f32
positions were identical. Slot errors were below 3.56e−15 mm.
Fresh radius differences still missed on 96 of 256 position
and 96 of 256 normal comparisons. The 32 development
triangle changes remain regression cases even though this
draw had none.

### Cost and decision

The main run took 110 seconds on the same four-CPU AMD
EPYC 9V74 workspace, with four single-threaded workers
and concurrent public control jobs. There was one traversal
without warmup. Median and p95 capture times were 34.4
and 100.4 ms, solver times 87.7 and 200.3 ms, and trial
times 15.5 and 50.4 ms. One native direction through Python
took 64.3 µs median. Two reverse passes took 0.812 ms
median. No comparative performance claim follows.

Both extensions reproduced the 116 public web controls.
The 17 focused solver, handle and layout tests passed.
This run reused the [tested builds](joined-integrated/suites.json)
without modifying production code. The default extension
remained installed. GPU checks remain unverified.

Proceed to an [explicit capture interface](../kernel-targets.md#explicit-joined-capture)
on the optional build. Preserve ordinary exact refusal.
The current graph matcher requires three placement nodes
even for an unplaced part. It also requires a particular
through-tool expression. Removing the placement requirement
is useful independently of automatic Boolean dispatch.
The narrow stock family, contact behavior, mesh sampling
and limited export contract make broad admission premature.
Use these 32 draws only as regressions from here onward.

## Reproduction

The exact candidate was `439b926df07de2c3a889f5b061e5a374179d3607`
on both branches. The [manifest](joined-reserved/suites.json)
binds the measurement code, binaries and archives. The clean
checkpoint containing this report also includes the supplemental
[order comparison](../../scripts/report_joined_orders.py).
No driver, native source or solver changed between the two.
Use the report checkpoint to audit the archived data.

```bash
d=docs/results/joined-reserved
python scripts/check_joined_integrated.py "$d" --reserved
python scripts/report_joined_orders.py "$d" | cmp "$d/orders.json" -
```

For a fresh reproduction follow the [development setup](joined-integrated.md#reproduction)
through the isolated extension build and ordinary and opt-in
web controls. Keep separate result directories. In the same
shell with `t` pointing to that setup directory, run

```bash
(
  export PYTHONPATH="$t/opt" RAYON_NUM_THREADS=1
  pids=()
  for k in 0 1 2 3; do
    python scripts/validate_joined_integrated.py "$t/held" --reserved --parts 4 --shard "$k" &
    pids+=($!)
  done
  for job in "${pids[@]}"; do wait "$job" || exit 1; done
  python scripts/compare_joined_layout.py "$t/held" --reserved
)
d=docs/results/repeat-joined-reserved
python scripts/check_joined_integrated.py "$d" --reserved --collect "$t/held" --guards "$t"
python scripts/check_joined_integrated.py "$d" --reserved
python scripts/report_joined_orders.py "$d" > "$d/orders.json"
PYTHONPATH="$t/opt" python -m pytest -q -rs tests/test_joined_solver.py tests/test_joined_torch.py tests/test_mesh_layout.py
```

The [full data](joined-reserved/runs.json.gz) contain all
per-case inputs and measurements. The [grouped summary](joined-reserved/summary.json)
reports counts, medians, p95, extrema, failures and misses.
Ordinary and coarse errors remain visible when the primary
audit passes. The [order report](joined-reserved/orders.json)
is a supplemental comparison after the draw. It uses paired
physical coordinates and remaps tool gradient columns. The
mixed losses use slot-dependent weights, so their raw gradients
are checked against their own independent contractions.
