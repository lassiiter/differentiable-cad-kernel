# SolidGrad CPU development environment

Use a fresh x86-64 Linux workspace with Bash, Git, curl, tar, xz, a C toolchain
and uv. Grant Git read access to [lassiiter/solidgrad](https://github.com/lassiiter/solidgrad)
and [lassiiter/inverse-differentiable-renderer](https://github.com/lassiiter/inverse-differentiable-renderer).
From a SolidGrad checkout, copy the setup files to the workspace root and
run the installer.

```bash
cp -n scripts/cloud/*.sh scripts/cloud/requirements-*.txt /workspace/
cd /workspace
bash setup.sh
source activate.sh
cd "$SOLIDGRAD_ROOT"
```

Use a new directory if existing helpers differ. The scripts install Rust,
Python 3.12, 67 pinned packages (including CPU PyTorch), and editable SolidGrad.
They remove an obsolete `differentiable-cad-kernel` installation in the workspace
virtual environment to prevent overlapping `dcad` imports. They use existing
checkouts in place and clone missing repositories from `main`. A legacy
`differentiable-cad-kernel` checkout can also be used via a local symlink.

Run `bash /workspace/check-cpu.sh` to check dependencies and run the Python
suite. For Rust changes run `cargo test --release --locked` in SolidGrad and
rebuild with `maturin develop --release --locked --uv` before testing Python.

The [research archive](../../validation/README.md) is optional and never
fetched during ordinary setup. The renderer is present as source by default. Use
`bash /workspace/setup.sh --with-renderer` to add the renderer, USDCraft,
Blender 4.4.1 and their CPU dependencies. Run
`bash /workspace/check-cpu.sh --with-renderer` to repeat both CPU suites.
GPU rendering requires CUDA, GPU PyTorch and nvdiffrast separately.
