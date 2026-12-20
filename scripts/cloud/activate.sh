export CAD_ROOT="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export SOLIDGRAD_ROOT="$CAD_ROOT/solidgrad"
export CARGO_HOME="$CAD_ROOT/.cargo" RUSTUP_HOME="$CAD_ROOT/.rustup" UV_CACHE_DIR="$CAD_ROOT/.uv-cache"
export PATH="$CARGO_HOME/bin:$PATH"
source "$CAD_ROOT/.venv/bin/activate"
export XDG_CACHE_HOME="$CAD_ROOT/.cache" MPLCONFIGDIR="$CAD_ROOT/.cache/matplotlib" WARP_CACHE_PATH="$CAD_ROOT/.cache/warp"
if [[ -x "$CAD_ROOT/blender-4.4.1-linux-x64/blender" ]]; then
    export BLENDER_BIN="$CAD_ROOT/blender-4.4.1-linux-x64/blender"
fi
