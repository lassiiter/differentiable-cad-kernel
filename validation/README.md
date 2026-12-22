# Independent validation

## Current kernel

Install the [CPU dependencies](../README.md#cpu-quick-start). From the
SolidGrad root, run the checks below. These generate their own geometry.

```bash
cargo build --release -p solidgrad-kernel --example calc
python validation/occt/gate.py target/review/gate
python validation/occt/rolling_ball.py
python validation/occt/validate_revolved_solids.py target/review/revolved.json
```

The first builds 151 parts in the core and in Open CASCADE and compares them. Add
`--sweep 50 0` for 50 random variants of each. The second integrates three fillets
without a CAD kernel. For gradients and timings, see the
[operation audit](../benchmarks/README.md).

For downstream compatibility, run the [two editable IDR programs](idr/README.md)
with the installed SolidGrad wheel.

## Pinned evidence

From a SolidGrad checkout without an existing sibling benchmark directory,
obtain the archive once. For an existing clone, verify its revision before
replay or create a detached worktree at the pinned commit.

```bash
git clone https://github.com/lassiiter/solidgrad-benchmarks.git ../solidgrad-benchmarks
git -C ../solidgrad-benchmarks switch --detach 83223eb9fbb6e97648541fead7c3dcf3992f5554
python ../solidgrad-benchmarks/verify.py
export SOLIDGRAD_RESULTS="$PWD/../solidgrad-benchmarks/historical/0ddbd2714/docs/results"
python validation/adocct/report.py "$SOLIDGRAD_RESULTS"/adocct/{run,fresh,cones,after}.jsonl.gz
```

The report rechecks recorded cases. See [adOCCT](adocct/README.md) for a
new paired native run. To replay the slot and clip studies, use the archived
scripts and their matching inputs in a separate process.

```bash
(
  cd ../solidgrad-benchmarks/historical/0ddbd2714
  PYTHONPATH=tests python scripts/validate_slot_moments.py docs/results/slot-moments
  PYTHONPATH=tests python scripts/validate_clip_moments.py docs/results/clip-moments
)
```

## Historical checkout

Some studies use files outside the archive, including Rust sources or older
extension builds. From a full SolidGrad clone, recover the original layout
in an isolated checkout. Inspect the study's documented revision and
environment before rerunning a generator.

```bash
git worktree add --detach ../solidgrad-replay 0ddbd27146c1b1e850ccb121bb2ecdb1a164446c
python ../solidgrad-benchmarks/verify.py ../solidgrad-replay
```

The [historical index](https://github.com/lassiiter/solidgrad/blob/0ddbd27146c1b1e850ccb121bb2ecdb1a164446c/docs/results/kernel-status.md)
includes reports and commands. Keep generated results outside tracked paths.
