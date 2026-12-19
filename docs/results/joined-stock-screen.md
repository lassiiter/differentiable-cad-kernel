# Stock edits on joined through-bores

Round 52 expands the [initial screen](joined-placement.md#stock-boundary-for-the-next-round)
on `b6c48ed9`. This measures fresh output from the unchanged
`joined-bore-study` example and tests a Python model of the
motion. It establishes which samples can be tracked before
implementing the [native stock protocol](../kernel-targets.md#joined-stock-motion).
Public exact mode still refuses the joined opening.

**All 232 edited solids passed STEP reimport.** Per resolution,
3,828 stock edits kept the same material indices and 116 edits
changed vertex count. The 24-segment mesh missed the 1% volume
slope gate for every fully rounded fillet radius. All fine
slopes passed, with little margin on those radii.

## Construction and readback

Use the earlier 112 development, 64 prior confirmation and 56
angular programs, including both drill orders. There are 58
programs each on [plain](joined-stock-screen/plain.json),
[one rounded vertical edge](joined-stock-screen/one.json),
[four vertical rounds](joined-stock-screen/vertical.json) and
[fully rounded](joined-stock-screen/all.json) boxes. Start at
12 × 10 × 8 mm with radius 1.25 mm where applicable. Hold the
local lower corner, drill centers, tool radii and pose fixed.
Vary each length and each active stock radius independently by
±1e−4 and ±1e−5 mm. Also edit the three lengths together to
12.375 × 9.75 × 8.125 mm and the active radius to 1.275 mm.

The [diagnostic](../../scripts/validate_joined_stock.py) reads
the two directed cylinder loops from the solid and matches 384
rail samples to output vertices. Only the upper rail moves with
stock height. Neither rail moves with width, length or outside
radius. In the local frame, every remaining sample lies within
a radius of a box corner along each rounded axis. Write it as
the corner plus a signed offset. A length change translates only
the high side on that axis. An outside radius change scales the
offset from the corner. Snap near-zero offsets below 2e−6 mm
to zero for that rate. Rotate the resulting velocities back to
world coordinates. This fits the sampled constructions. The
production plan still needs explicit stock and edge identity.

Compare the predicted positions with fresh f32 vertices by
index and by nearest neighbor. Require a bijection, unchanged
rail indices, less than 5e−6 mm indexed distance, positive dot
products between original and edited triangle normals on
retained indices, no open or overused edges and relative mesh
volume error under 1%. These are display checks. The separate
1e−7 unrounded field and 1e−6 derivative gates remain open.
Measure face tags and connectivity changes separately.

| Stock edit | Trials per resolution | Changed layouts | Worst indexed distance, mm |
| --- | ---: | ---: | ---: |
| Signed single parameter | 3,480 | 0 | 1.994e−6 |
| Combined dimensions | 232 | 0 | 1.918e−6 |
| Below subdivision threshold | 116 | 0 | 1.943e−6 |
| Above subdivision threshold | 116 | 116 | Different counts |

Both resolutions gave these counts. The minimum retained
triangle cosine exceeded 0.9999998. For one and four vertical
rounds, set the radius to `0.001 / (1 − cos(π/80))` mm plus
or minus 1e−5 mm. On the high side, the quarter arc grows
from 20 to 21 segments. One-edge meshes grow from 432 to 434
vertices and four-edge meshes from 552 to 560. All 116 rail
index maps change and the maximum nearest distance reaches
0.048509 mm. A fresh build is valid on either side. Reusing
the old slot map across that change is unsafe.

## Volume response

Contract each predicted velocity with the derivative of the
oriented triangle volume sum at both settings. Compare with
the analytic stock volume minus the union of the two drills,
scaling by the larger of one and the absolute analytic slope.
This estimates the discretization error before native
differentiation. It does not exercise a Rust stock pullback.

| Segments | Setting | Within 1% | Median scaled error | Worst scaled error |
| --- | --- | ---: | ---: | ---: |
| 24 | Base | 812 / 870 | 0.00256% | 3.840% |
| 24 | Edited | 812 / 870 | 0.00250% | 3.836% |
| 48 | Base | 870 / 870 | 0.00256% | 0.964% |
| 48 | Edited | 870 / 870 | 0.00250% | 0.963% |

Every miss was a fully rounded radius. To isolate the source,
[rebuild independently](joined-stock-screen/slope.json) at
radius offsets ±0.025 and ±0.0125 mm for all 58 fully rounded
programs in both states. Use only scalar mesh volumes, with
no vertex matching. The extrapolated central difference
`(4 D(h/2) − D(h)) / 3` removes the cubic volume term.
The same formula on analytic volumes reproduced their slopes
within 1e−8. The fresh mesh slopes agreed with the predicted
slopes within 4.23e−5 of the absolute analytic slope. Their
bias against the solid fell from 3.83–3.85% to 0.958–0.966%
as resolution doubled. A frozen material derivative can
therefore be accurate for its mesh while the coarse mesh
misrepresents the solid's response.

## Exchange and verification

For the combined edit, [all 232 STEP files](joined-stock-screen/step.json)
reimported in OCCT and matched the analytic reference within
8.89e−16 relative volume error. Independent CadQuery rebuilds
also passed. All solids retained the paired shell, two wall
patches and one hole per cap. The largest STEP junction error
was under 4.90e−14 mm. All 464 meshes passed split face
orientation and all failed the single welded normal check
at a crease. No GPU, performance or commercial comparison
ran. The integrated seed 364877 remains unused.

The [manifest](joined-stock-screen/suites.json) records the
loaded extension, example and data hashes. The example matched
the previous checkpoint byte for byte. The previous placement
audit and 33 focused Python tests passed. This round changes
validation only. See [Round 51](joined-placement.md#reproduction)
for the broader suites on the same native code.

## Reproduction

Build the example at `b6c48ed9` and run these scripts from
the results checkpoint. The scripts preserve completed rows
for resumption on the same build. Use an empty folder for
a new replicate.

```bash
export RAYON_NUM_THREADS=2 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
python scripts/check_joined_placement.py docs/results/joined-placement
cargo build --release --locked -p vcad-kernel --example joined_bores --features joined-bore-study
p=target/release/examples/joined_bores
d=$(mktemp -d)
for name in plain one vertical all step; do
    python scripts/validate_joined_stock.py "$p" "$d/$name.json" "$name"
done
python scripts/probe_joined_stock_slope.py "$p" "$d/slope.json"
python scripts/check_joined_stock.py "$d"
python scripts/check_joined_stock.py docs/results/joined-stock-screen
python -m pytest -q -rs tests/test_bore_web.py tests/test_drilled_rounds.py tests/test_two_drilled_rounds.py
```
