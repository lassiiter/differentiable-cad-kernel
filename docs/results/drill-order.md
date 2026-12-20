# Preserving short cylindrical edges during later cuts

Round 74 fixed the twelve wrong exports in the
[longer drilling study](parallel-drills.md#what-a-third-and-fourth-cut-revealed).
The [native change](https://github.com/lassiiter/differentiable-cad-kernel/commit/ff6d1e49)
preserves points at the cutter seam. **64 of 128 histories now
pass the static gates**, up from 52. The other 64 refuse an
exact result. Moving an earlier hole remains unreliable even
when every exported edge is shared correctly.

## How the points disappeared

Consider four cuts through a 5 mm radius, 16 mm long bar.
The last tool in order 0123 is at 111° around the stock.
Its 1.125 mm radius gives 76 regular angular intervals.
The fourth station at 18.94737° and the tool seam at 19°
are only 0.001033 mm apart along the cutter. A ring on the
stock and its copy on the tool temporarily run in the same
direction. They appear open during fine pairing. Coarse
welding then treats the distinct points as a gap under
0.0015 mm and unlinks the collapsed edges. The later
orientation repair encounters detached uses.

On the [original run](drill-order/probe2.log.gz) at `5c56a32a`,
the through cut ended with 914 vertices, four detached uses
and 304 open live uses. The mixed history had 913 vertices,
two detached uses and 152 open live uses. Suppressing just
[endpoint welding](drill-order/no-weld2.log.gz) or the
[entire coarse pass](drill-order/fine.log.gz) restored 916
and 914 vertices respectively and paired all uses. Order
0132 showed the same fault one step earlier. The final cut
could pair the remaining edges again but could not recover
the lost stations. Checking only the last STEP file missed it.

The [sewer](../../crates/vcad-kernel-booleans/src/sew.rs) now
tries orientation repair after fine pairing for a difference
with equal nonzero counts of open forward and reversed
cylindrical uses. The existing side-opening code requires
unique mates by vertex identity, a closed nonbranching rim
and consistent twins on the connected tool patches before
editing. It reverses the loop traversal and pairs the edges.
Only complete closure bypasses ordinary gap repair. This
retains the coarse pass for actual gaps without changing
weld distances. The [Rust regression](../../crates/vcad-kernel-booleans/tests/drill_order.rs)
checks every prefix of eight histories, including short
edge survival, reciprocal twins and Euler characteristic.

## Static results

The [v1.74 protocol](../kernel-targets.md#three-and-four-separated-transverse-drills)
was committed at `8b24c525` before drawing seed 741253.
The baseline used the `5c56a32a` extension. Counts require
both direct and retained-handle exports. The two columns
for the new code vary the requested capture resolution.
The primitives use 48 segments and direct export is repeated.
All capture records match across the two settings. These
are repeated checks of the same shapes.

| Histories | Old 48 | New 24 | New 48 |
| --- | ---: | ---: | ---: |
| Angled permutations | 52/64 | 64/64 | 64/64 |
| Parallel permutations | 0/64 | 0/64 | 0/64 |
| Signed seam offsets including coincidence | 14/34 | 34/34 | 34/34 |
| Twelve new parameter sets in two orders | 0/24 | 24/24 | 24/24 |

All 186 independent CadQuery/Open CASCADE constructions
passed at each setting. Before import we check closure of
each STEP loop, opposite uses of every edge and the number
of repeated seams. After import we check the solid, floor
count, straight edge count, volume and sampled residuals
on incident surfaces. The [eight detailed inspections](drill-order/owners.json.gz)
now find one straight seam per tool radius. On the old code
all nonzero offsets through ±0.0014 mm failed, while exact
coincidence and magnitudes from 0.0016 to 0.005 mm passed.
Validity alone accepted the inaccurate files.

| Worst error | Permutations | Offset sweep | Randomized |
| --- | ---: | ---: | ---: |
| Old support, mm | 9.83e-4 | 9.91e-4 | 1.02e-3 |
| New support, mm | 3.23e-10 | 3.23e-10 | 3.25e-10 |
| Old STEP volume, relative | 1.37e-5 | 1.37e-5 | 1.44e-5 |
| New STEP volume, relative | 7.87e-12 | 7.87e-12 | 8.41e-12 |
| New mesh volume, relative | 1.93e-4 | 1.26e-4 | 1.56e-4 |
| New radius slope, relative | 1.45e-3 | 1.45e-3 | 2.18e-3 |

Across both settings this gives 488 successful STEP imports
and 936 radius slopes within 1% of the independent integrals.
All 64 parallel refusals per setting report
`WatertightnessSwap` through both routes. The [split warnings](drill-order/orders48.log.gz)
occur on precisely those orders. The two-hole control set of
32, the 66 band boundary cases and seven neighboring control
groups preserve previous results, including known limitations.
The comparisons exclude revision, binary and elapsed time.

## Motion remains open

The [four-hole probe](../../scripts/probe_four_drill_motion.py)
tests 0123 and 0132, through and mixed, at both settings.
It varies radius, lateral offset, axial location, spin and
end station for each drill, plus a mixed direction. Each uses
central steps 5e-6 and 1e-6. The independent trim calculation
undoes each tool's azimuth before evaluating the cylinder
intersection and any blind disk. Each radius volume slope
passes even where individual material velocities fail.

Of 672 signed edits all gave valid fresh and replayed meshes
with the same topology signature. **292 changed layout**.
This excludes 152 of 336 differences from indexed comparison.
Of the other 184, 120 missed the velocity bound and only the
64 end-station checks passed. Maximum component error against
fresh rebuilds reached 1.0, with median 0.0141. Frozen probes
also missed 120. All 184 adjoint identities passed within
1.1e-17, yet only 68 position and 68 normal contractions
matched fresh differences within 1e-6. The independent trim
test missed all 272 non-end probes, including those with
layout changes. No complete state passed.

The [old](drill-order/four-old.json.gz) and [alternate order](drill-order/four-alternate.json.gz)
baselines missed one seam in every state. They passed zero
complete directional checks even though the same 64 end
probes passed the velocity comparison alone. Restoring
the seam adds two through vertices or one mixed vertex.
That also changes the random normal weights drawn after
the position weights. Of 184 comparable normal contractions,
76 passed before and 68 after, with twelve losses and four
gains on tool 0 or 1 spin. All 16 already failed velocity.

To remove that weighting ambiguity, the [fixed normal probe](../../scripts/probe_drill_spin_normals.py)
selects the negative-axis entrance seam on each of those
tools by position and surface normal. In local coordinates
the inward unit normal is (0, −sin θ, cos θ). Contract it
against its unit tangent at the base angle. The derivative
per degree is π/180. [Before](drill-order/old-normals.json.gz)
and [after](drill-order/normals.json.gz), the native gradient
is **zero in all 32 checks**. Sixteen fresh differences agree
with π/180 to within 1.53e-10 and the other sixteen change
layout. The underlying error predates the sewing change.
The [two-band construction](../../crates/vcad-kernel-booleans/src/pipeline/bands.rs)
stores only two drill frames. Trace where the first frame
is lost in ordinary subsequent cuts before extending that
representation.

## Cost

The [driver](../../scripts/time_drill_order.py) uses all
prefix lengths of orders 32, 80–83 and 104–107 with the
same twenty parameters enabled. Each process measures
the first evaluation separately, then five repeats per
prefix. That yields 45 successful repeat samples at one
cut and 40 per length thereafter. Five attempts at each
longer length refuse on the second cut of order 32.
Forward includes construction and capture. Reverse uses
the mean squared positions plus mean normals. Replay
requests positions only. STEP measures writing bytes,
including cases with inaccurate old geometry.

In the [initial baseline](drill-order/old-time.json.gz)
and [first repeat](drill-order/time.json.gz), median
four-cut forward time was 169.76 and 155.03 ms. The
baseline overlapped another probe. We repeated the
comparison in reverse order without competing studies.
Numbers below are median/p95 wall milliseconds on CPU.

| Build, cuts | Forward | Build | Capture | Reverse | Replay | STEP | Refusal |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Old 1 | 18.43/20.35 | 16.61/18.26 | 1.45/1.66 | 1.88/2.10 | 17.02/18.26 | 1.58/1.86 | — |
| New 1 | 18.56/19.47 | 16.75/17.45 | 1.45/1.67 | 1.90/2.23 | 16.83/17.84 | 1.55/1.67 | — |
| Old 2 | 44.04/49.01 | 40.15/45.11 | 3.27/3.69 | 2.81/3.09 | 39.16/45.89 | 2.53/3.03 | 105.23/107.50 |
| New 2 | 41.49/48.44 | 38.09/44.41 | 3.11/3.82 | 2.77/3.01 | 38.91/45.20 | 2.47/2.86 | 100.23/103.33 |
| Old 3 | 87.04/103.90 | 78.74/92.63 | 8.03/12.53 | 4.43/5.36 | 80.45/94.48 | 3.21/4.04 | 103.11/105.51 |
| New 3 | 87.19/102.89 | 78.64/91.36 | 8.39/12.17 | 4.63/5.10 | 80.21/94.52 | 3.21/3.57 | 101.64/103.11 |
| Old 4 | 161.57/189.77 | 150.84/172.33 | 9.54/15.52 | 5.21/6.24 | 147.45/208.42 | 4.05/5.03 | 104.53/108.52 |
| New 4 | 150.76/184.43 | 139.65/170.73 | 9.46/14.78 | 5.52/6.27 | 145.39/172.46 | 4.00/4.49 | 101.86/102.26 |

Whole-process peak RSS was 724,004 KiB [before](drill-order/old-isolated.json.gz)
and 722,600 KiB [after](drill-order/isolated.json.gz).
Four-cut construction got faster in these samples while
median reverse rose from 5.21 to 5.52 ms. Construction
and replay still dominate. These small CPU samples do
not establish a performance advantage.

## Reproduction

The [manifest](drill-order/suites.json) gives versions,
binary hashes, file digests and skip reasons. Use the
drivers from this report's checkout. Build the old code
in a separate worktree at `5c56a32a` using the same
release command. Set `old` to its absolute `python`
directory. Reinstall this checkout last. Check the loaded
path and hash in a fresh process each time.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
t=target/recheck74
r=$t/regressions
mkdir -p "$r"
maturin develop --release --locked --uv
sha256sum python/dcad/*.so "$old"/dcad/*.so
cargo test --release --locked -p vcad-kernel-booleans --test drill_order
cargo test --release --locked --no-fail-fast
python -m pytest -q -rs tests

PYTHONPATH="$old" python scripts/probe_separated_drills.py --long "$t/old-orders.json"
PYTHONPATH="$old" python scripts/probe_drill_order.py "$t/old-owners.json"
for mode in sweep draw; do
  PYTHONPATH="$old" python scripts/validate_drill_order.py "$t/old-$mode.json" --mode "$mode"
done
for mode in orders sweep draw; do
  for n in 24 48; do
    python scripts/validate_drill_order.py "$t/$mode$n.json" --mode "$mode" --segments "$n"
  done
done
python scripts/probe_drill_order.py "$t/owners.json"
python scripts/probe_separated_drills.py "$t/pairs.json"
python scripts/probe_drill_bands.py "$t/limits.json"
PYTHONPATH="$old" python scripts/probe_four_drill_motion.py "$t/four-old.json" --ids 80 104
PYTHONPATH="$old" python scripts/probe_four_drill_motion.py "$t/four-alternate.json" --ids 81 105
python scripts/probe_four_drill_motion.py "$t/four.json"
PYTHONPATH="$old" python scripts/probe_drill_spin_normals.py "$t/old-normals.json"
python scripts/probe_drill_spin_normals.py "$t/normals.json"
PYTHONPATH="$old" python scripts/time_drill_order.py "$t/old-time.json"
python scripts/time_drill_order.py "$t/time.json"
python scripts/time_drill_order.py "$t/isolated.json"
PYTHONPATH="$old" python scripts/time_drill_order.py "$t/old-isolated.json"

python scripts/probe_cross_wall.py "$r/screen.json"
python scripts/probe_cross_scale.py "$r/scaled.json" --thin
python scripts/probe_drill_span.py "$r/span.json"
python scripts/check_drill_span.py "$r/span.json" --tight
python scripts/probe_blind_drill.py "$r/blind.json"
python scripts/probe_floor_sampling.py "$r/grid.json"
python scripts/validate_blend_contact.py "$r/blend.json" --mode static
python scripts/validate_bore_web.py "$r/guard.json" --mode static
python scripts/check_drill_order.py "$t"
python scripts/check_drill_order.py docs/results/drill-order
```

To repeat the topology diagnostic in the old worktree,
decompress [this test](drill-order/diagnostic.rs.gz) as
`crates/vcad-kernel-booleans/tests/drill_order.rs`.
Run the focused cargo command with `-- --nocapture`
normally, then separately with `VCAD_NO_WELD=1` and
`VCAD_NO_WELD2=1`. The first diagnostic iteration hit a
detached use without a destination. The archived version
lists detached uses separately.

The [Rust suite](drill-order/rust.log.gz) passed 1,184
with four ignored and an existing unreachable pattern
warning in `seam_conformity.rs`. The [Python suite](drill-order/python.log.gz)
passed 436 with 13 optional joined-study and five GPU
skips. This is CPU development evidence. GPU integration,
general Boolean coverage, external kernel parity and a
held-out evaluation remain open.
