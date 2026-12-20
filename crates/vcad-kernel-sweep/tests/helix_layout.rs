//! Ordinary and differentiable helical sweeps must agree at shared panel edges.

use vcad_kernel_math::Vec3;
use vcad_kernel_sweep::helical_tube;
use vcad_kernel_tessellate::frozen::{capture_plan, evaluate_plan};
use vcad_kernel_tessellate::{tessellate_brep, TessellationParams};

#[test]
fn signed_paths_share_the_display_and_capture_grid() {
    for (rise, turns) in [(12., 2.), (7., -1.25), (-3., 0.), (0., 0.75)] {
        // Non-default, odd minimum counts exercise pairing above the
        // requested angular resolution as well as ordinary sampling.
        for hints in [(10, 32), (51, 145)] {
            let body = helical_tube(1., 8., rise, turns, hints.0, hints.1).unwrap();
            let display = tessellate_brep(&body, 48);
            let plan = capture_plan(&body, &TessellationParams::from_segments(48)).unwrap();
            let frozen = evaluate_plan(&body, &plan).unwrap();
            assert_eq!(frozen.open_edge_count(), 0);
            assert_eq!(display.num_triangles(), frozen.triangles.len());

            let point = |i: u32| {
                let offset = 3 * i as usize;
                let p = &display.vertices[offset..offset + 3];
                Vec3::new(p[0] as f64, p[1] as f64, p[2] as f64)
            };
            let mut volume = 0.;
            for tri in display.indices.chunks_exact(3) {
                let [a, b, c] = [tri[0], tri[1], tri[2]].map(point);
                assert!((b - a).cross(c - a).norm() > 0.);
                volume += a.dot(b.cross(c)) / 6.;
            }
            assert!((volume / frozen.volume() - 1.).abs() < 1e-6);
        }
    }
}
