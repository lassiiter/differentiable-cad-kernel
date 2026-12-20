#!/usr/bin/env bash
set -euo pipefail
if (( $# > 1 )) || [[ $# == 1 && "$1" != --with-renderer ]]; then
    echo "Usage: bash check-cpu.sh [--with-renderer]" >&2
    exit 2
fi
source "$(dirname "$0")/activate.sh"
uv pip check
# Fail explicitly if an optional import would silently skip a validation test.
python -c 'import cadquery, coacd, solidgrad._solidgrad, mujoco, torch; from pxr import Usd; print(solidgrad._solidgrad.__file__, torch.__version__)'
cd "$CAD_ROOT/solidgrad"
python -m pytest -q -rs tests
if [[ ${1:-} != --with-renderer ]]; then exit 0; fi
"${BLENDER_BIN:?Run setup.sh --with-renderer first}" --version | sed -n '1p'
python -c 'import idr, usdcraft, sdk, warp'
idr-agent --help > /dev/null
cd "$CAD_ROOT/inverse-differentiable-renderer"
# CUDA and nvdiffrast cases in IDR lack skip markers.
python -m pytest -q -rs tests \
    --deselect=tests/test_diff_mesh_cad.py::test_gauss_newton_observability_distinguishes_outer_vs_interior_wall \
    --deselect=tests/test_diff_mesh_cad.py::test_staged_map_recovers_hollow_mug_preserves_wall_and_is_editable \
    --deselect=tests/test_diff_mesh_cad.py::test_gauss_newton_small_object_no_background_dilution \
    --deselect=tests/test_stage1_smoke.py::test_gpu_torch_and_nvdiffrast_cuda_context \
    --deselect=tests/test_stage1_smoke.py::test_warp_gpu_bvh_mesh_query \
    --deselect=tests/test_stage2_solver.py::test_camera_top_down_orientation \
    --deselect=tests/test_stage2_solver.py::test_multistart_pose_improves_a_translated_calibrated_target \
    --deselect=tests/test_stage2_solver.py::test_design_velocity_gradient_matches_central_fd \
    --deselect=tests/test_stage2_solver.py::test_stage2_three_object_reconstruction \
    --deselect=tests/test_stage3_physics_diagnostics.py::test_gate3_missing_handle_triggers_add_mass_cluster \
    --deselect=tests/test_stage3_physics_diagnostics.py::test_gate3_filled_hole_triggers_carve_hole_cluster \
    --deselect=tests/test_stage3_physics_diagnostics.py::test_gate3_tight_bound_triggers_regime_c \
    --deselect=tests/test_stage3_physics_diagnostics.py::test_gate3_physics_loss_fixes_top_heavy_drop_failure \
    --deselect=tests/test_usdcraft_articulated.py::test_articulated_multistate_recovers_geometry_and_open_angle \
    --deselect=tests/test_usdcraft_bridge.py::test_multiview_evidence_pack_and_load_roundtrip \
    --deselect=tests/test_usdcraft_bridge.py::test_usdcraft_cadquery_optimize_end_to_end
