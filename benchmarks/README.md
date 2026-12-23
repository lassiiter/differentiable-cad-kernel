# Gradient benchmarks

Run these from the repository root, after [installing SolidGrad](../README.md#installation).

**Operation audit.** Times 19 operations forwards and backwards, and checks each gradient against
finite differences on the same mesh. It fails above an error of 1e-4.

```bash
python benchmarks/gradients/audit_ops.py
```

**Scaling.** Times cuts, a box fillet and plates, and shows how the cost grows with the number of
parameters and steps in a program.

```bash
mkdir -p target/review
RAYON_NUM_THREADS=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 \
  python -m benchmarks.gradients.architecture > target/review/architecture.json
```

Compare times only on the same machine. A gradient can match its own mesh and still be wrong for
the solid, so use the [independent checks](../validation/README.md) as well.
