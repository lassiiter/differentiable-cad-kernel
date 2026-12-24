# Independent checks

These compare SolidGrad with Open CASCADE and with formulas. Install the
[test tools](../CONTRIBUTING.md) first, and run from the repository root.

```bash
cargo build --release -p solidgrad-kernel --example calc
python validation/occt/gate.py target/review/gate
python validation/occt/rolling_ball.py
python validation/occt/distances.py --pairs 200 --seed 0
python validation/occt/validate_revolved_solids.py target/review/revolved.json
```

| Check | What it does |
| --- | --- |
| `occt/gate.py` | Builds 202 parts in SolidGrad and Open CASCADE and compares them. Add `--sweep 50 0` for 50 random variants of each. |
| `occt/rolling_ball.py` | Checks curved fillets, and fillets that run past their walls, without a CAD kernel |
| `occt/distances.py` | Places random pairs of parts and compares distances, bounding boxes and inside tests, with their rates |
| `occt/validate_revolved_solids.py` | Checks turned parts and their STEP files |
| [`idr/`](idr/README.md) | Two programs that IDR depends on |
| [`adocct/`](adocct/README.md) | Optional comparison with adOCCT, on Linux |

## Archived data

The adOCCT comparison reads saved cases from
[solidgrad-benchmarks](https://github.com/lassiiter/solidgrad-benchmarks). Clone it next to this
repository, at the pinned commit:

```bash
git clone https://github.com/lassiiter/solidgrad-benchmarks.git ../solidgrad-benchmarks
git -C ../solidgrad-benchmarks switch --detach 83223eb9fbb6e97648541fead7c3dcf3992f5554
python ../solidgrad-benchmarks/verify.py
```
