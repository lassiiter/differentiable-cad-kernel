#!/usr/bin/env bash
set -euo pipefail
if (( $# > 1 )) || [[ $# == 1 && "$1" != --with-renderer ]]; then
    echo "Usage: bash setup.sh [--with-renderer]" >&2
    exit 2
fi
cd "$(dirname "$0")"
root="$PWD"
export CARGO_HOME="$root/.cargo" RUSTUP_HOME="$root/.rustup" UV_CACHE_DIR="$root/.uv-cache"
export PATH="$CARGO_HOME/bin:$PATH"
checkout_project() {
    local repo=$1 revision=$2 ref=$3 remote=${4:-$1}
    if [[ ! -e "$repo" ]]; then
        git clone --depth 1 --branch "$ref" "https://github.com/lassiiter/$remote.git" "$repo"
        if [[ $revision != "$ref" && $(git -C "$repo" rev-parse HEAD) != "$revision" ]]; then
            git -C "$repo" fetch --depth 1 origin "$revision"
            git -C "$repo" switch --detach "$revision"
        fi
    fi
    if [[ $revision != "$ref" && $(git -C "$repo" rev-parse HEAD) != "$revision" ]]; then
        echo "Using existing $repo checkout. Expected $revision for exact reproduction." >&2
    fi
    git -C "$repo" log -1 --oneline
}
# A Cloud checkout can still use the previous directory name.
if [[ ! -e solidgrad && -d differentiable-cad-kernel/.git ]]; then
    ln -s differentiable-cad-kernel solidgrad
fi
checkout_project solidgrad main main differentiable-cad-kernel
if [[ ! -f solidgrad/python/solidgrad/__init__.py ]]; then
    echo "Existing checkout predates SolidGrad. Update it before running setup." >&2
    exit 1
fi
checkout_project inverse-differentiable-renderer main main
mkdir -p scratch
if [[ ${1:-} == --with-renderer ]]; then
    checkout_project USDCraft ba8695147043e4c7c7b27440cc30748988c688b3 feat/idr-multiview-optimize
    if [[ ! -x blender-4.4.1-linux-x64/blender ]]; then
        curl -fsSL --retry 3 https://mirrors.dotsrc.org/blender/blender-release/Blender4.4/blender-4.4.1-linux-x64.tar.xz -o scratch/blender.tar.xz
        echo "163cb95bd7312c83ccc87e5a070bc4eaa5a4a40a821f818295199d55cafd6264  scratch/blender.tar.xz" | sha256sum -c -
        tar -xf scratch/blender.tar.xz
    fi
fi
if [[ ! -x "$CARGO_HOME/bin/rustup" ]]; then
    curl -fsSL --retry 3 https://sh.rustup.rs -o scratch/rustup.sh
    sh scratch/rustup.sh -y --profile minimal --no-modify-path --default-toolchain 1.100.1
fi
if [[ ! -x .venv/bin/python ]]; then uv venv --python 3.12 .venv; fi
source activate.sh
# The CPU wheel index carries an older packaging release. Use it only for
# the wheels originally installed from that index, then resolve the full lock.
grep -E '^(filelock|fsspec|jinja2|markupsafe|mpmath|networkx|numpy|setuptools|sympy|torch|typing-extensions)==' requirements-solidgrad-validation.txt > scratch/torch-pins.txt
uv pip install --default-index https://download.pytorch.org/whl/cpu --no-deps -r scratch/torch-pins.txt
uv pip install -r requirements-solidgrad-validation.txt
if [[ ${1:-} == --with-renderer ]]; then
    uv pip install -r requirements-renderer.txt
    uv pip install --no-build-isolation --no-deps -e ./USDCraft -e ./inverse-differentiable-renderer
fi
# Remove the old distribution before installing the dcad compatibility package.
if uv pip show differentiable-cad-kernel >/dev/null 2>&1; then
    uv pip uninstall differentiable-cad-kernel
fi
cd solidgrad
maturin develop --release --locked --uv
bash "$root/check-cpu.sh" "$@"
