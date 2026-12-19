//! A rectangular block capped by a single polynomial height graph.

use crate::CoreError;
use vcad_kernel::Solid;
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_nurbs::BSplineSurface;
use vcad_kernel_primitives::make_cube;

/// make_cube stores the bottom first, then the top and four side planes.
pub(crate) const TOP: usize = 1;

/// The map from dimensions and offsets to the control net is linear.
/// Apply it to parameter velocities as well as to primal values.
pub(crate) fn net([x, y, h]: [f64; 3], offsets: [f64; 4]) -> [Vec3; 16] {
    std::array::from_fn(|index| {
        let (i, j) = (index % 4, index / 4);
        let dz = if (1..=2).contains(&i) && (1..=2).contains(&j) {
            offsets[2 * (j - 1) + i - 1]
        } else {
            0.
        };
        Vec3::new(x * (i as f64 / 3.), y * (j as f64 / 3.), h + dz)
    })
}

pub(super) fn build(node: usize, size: [f64; 3], offsets: [f64; 4]) -> Result<Solid, CoreError> {
    let [x, y, h] = size;
    if size.iter().any(|d| *d <= 0.) {
        return Err(CoreError::CadBuild(format!(
            "node {node} bicubic_block requires positive dimensions"
        )));
    }
    // The convex hull property guarantees positive thickness everywhere.
    for (i, d) in offsets.iter().enumerate() {
        if !(h + d).is_finite() || h + d <= 0. {
            return Err(CoreError::CadBuild(format!(
                "node {node} bicubic_block requires a finite positive control height at offsets[{i}]"
            )));
        }
    }
    let mut block = make_cube(x, y, h);
    let points = net(size, offsets)
        .map(|v| Point3::new(v.x, v.y, v.z))
        .to_vec();
    let knots = vec![0., 0., 0., 0., 1., 1., 1., 1.];
    // The four boundary rows are affine segments matching the existing
    // edges exactly. Keep the patch even at zero lift for stable edits.
    block.geometry.surfaces[TOP] = Box::new(BSplineSurface::new(
        points,
        4,
        4,
        knots.clone(),
        knots,
        3,
        3,
    ));
    // This is a complete [0,1]² patch with its loop in UV corner order.
    // Subdivide the shared edges too. An inset grid leaves long boundary
    // fans whose triangle normals need not converge on steep graphs.
    let roof = block
        .topology
        .faces
        .values_mut()
        .find(|face| face.surface_index == TOP)
        .ok_or_else(|| CoreError::CadBuild(format!("node {node} missing block roof")))?;
    roof.bezier_grid = Some([(8, 1); 2]);
    Ok(Solid::from_brep(block))
}

#[cfg(test)]
mod tests {
    use crate::{Capture, Expr, NodeOp, Program, ProgramSpec};
    use std::sync::Arc;

    #[test]
    fn block_uses_analytical_motion_even_at_flat_offsets() {
        let p = Expr::param;
        let program = Arc::new(
            Program::from_spec(ProgramSpec {
                num_params: 7,
                param_names: ["x", "y", "h", "a", "b", "c", "d"]
                    .map(String::from)
                    .to_vec(),
                nodes: vec![NodeOp::BicubicBlock {
                    sx: p(0),
                    sy: p(1),
                    sz: p(2),
                    offsets: [p(3), p(4), p(5), p(6)],
                }],
                output: 0,
            })
            .unwrap(),
        );
        for lift in [0., 1.] {
            let theta = vec![12., 10., 8., 2. * lift, -lift, 4. * lift, -3. * lift];
            let cap = Capture::new(program.clone(), theta, 24, 2, None).unwrap();
            let stats = cap.analytical_seeding_stats(1e-4).unwrap();
            assert_eq!(stats.analytical_steps, 7);
            assert_eq!(stats.local_probe_steps, 0);
            assert_eq!(stats.full_fallback_params, 0);
            for k in 0..7 {
                let rates = cap.forward_velocities(k, 1e-8).unwrap();
                for (&[x, y, z], rate) in cap.positions().iter().zip(rates) {
                    let (u, v) = (x / 12., y / 10.);
                    let b = |i, t: f64| {
                        if i == 0 {
                            3. * t * (1. - t).powi(2)
                        } else {
                            3. * t * t * (1. - t)
                        }
                    };
                    let expected = match k {
                        0 => [u, 0., 0.],
                        1 => [0., v, 0.],
                        _ if z == 0. => [0.; 3],
                        2 => [0., 0., 1.],
                        _ => [0., 0., b((k - 3) % 2, u) * b((k - 3) / 2, v)],
                    };
                    for (value, target) in rate.into_iter().zip(expected) {
                        assert!((value - target).abs() < 1e-10);
                    }
                }
            }
        }
    }

    #[test]
    fn trimmed_roof_shares_straight_edge_samples_in_both_mesh_paths() {
        use vcad_kernel::Solid;
        use vcad_kernel_tessellate::{
            frozen::capture_plan, tessellate_brep_with, tessellate_solid, TessellationParams,
        };

        let stock = super::build(0, [5., 11., 29.], [-12., 19., 18., -11.]).unwrap();
        for tool in [
            Solid::cube(2., 2., 60.).translate(1.5, 4.5, -5.),
            Solid::cylinder(1., 60., 32).translate(2.5, 5.5, -5.),
        ] {
            let result = stock.difference(&tool);
            let b = result.as_brep().unwrap();
            let top = b.topology.trimmed_patch.unwrap();
            assert!(b.topology.faces[top].bezier_grid.is_none());
            for count in [24, 31, 48] {
                let params = TessellationParams::from_segments(count);
                let plan = capture_plan(b, &params).unwrap();
                let count_on_sides = plan
                    .base_positions
                    .iter()
                    .filter(|p| {
                        (p.z - 29.).abs() < 1e-10
                            && (p.x.abs() < 1e-10
                                || (p.x - 5.).abs() < 1e-10
                                || p.y.abs() < 1e-10
                                || (p.y - 11.).abs() < 1e-10)
                    })
                    .count();
                assert_eq!(count_on_sides, 4 * (count + count % 2) as usize);
                for mesh in [
                    tessellate_solid(b, &params),
                    tessellate_brep_with(b, params),
                ] {
                    assert!(mesh.boundary_edges().is_empty());
                    assert!(mesh.non_manifold_edges().is_empty());
                    assert_eq!(mesh.num_vertices(), plan.nodes.len());
                    assert_eq!(mesh.num_triangles(), plan.triangles.len());
                }
            }
        }
    }

    #[test]
    fn single_bore_rows_survive_nonplanar_roof_edits() {
        use vcad_kernel::Solid;
        use vcad_kernel_tessellate::{
            frozen::capture_plan, tessellate_brep_with, tessellate_solid, TessellationParams,
        };

        let tool = Solid::cylinder(1.5, 30., 32).translate(3., 5., -5.);
        for count in [24, 48] {
            for rows in [1, 2, 4] {
                let mut reference = None;
                for lift in [0., -1e-5, 1e-5, 2.] {
                    let stock = super::build(0, [12., 10., 8.], [lift, 0., 0., 0.]).unwrap();
                    let cut = stock.difference(&tool);
                    let b = cut.as_brep().unwrap();
                    let mut params = TessellationParams::from_segments(count);
                    params.height_segments = rows;
                    let plan = capture_plan(b, &params).unwrap();
                    let rim = b.topology.faces[b.topology.trimmed_patch.unwrap()].inner_loops[0];
                    let samples = plan.base_positions.iter().filter(|p| {
                        ((p.x - 3.).hypot(p.y - 5.) - 1.5).abs() < 1e-10
                    });
                    assert_eq!(samples.count(), (rows as usize + 1) * b.topology.loop_len(rim));
                    for mesh in [tessellate_solid(b, &params), tessellate_brep_with(b, params)] {
                        assert!(mesh.boundary_edges().is_empty());
                        assert!(mesh.non_manifold_edges().is_empty());
                        assert_eq!(mesh.num_vertices(), plan.nodes.len());
                        let indices = reference.get_or_insert_with(|| mesh.indices.clone());
                        assert_eq!(&mesh.indices, indices);
                    }
                }
            }
        }
    }

    #[test]
    fn four_bore_meshes_keep_separate_rims_and_outward_base_triangles() {
        use vcad_kernel::Solid;
        use vcad_kernel_tessellate::{tessellate_brep_with, tessellate_solid, TessellationParams};

        for gap in [0.00002, 1.] {
            let mut stock = super::build(0, [12., 10., 8.], [2.; 4]).unwrap();
            for x in [3., 9.] {
                for sign in [-1., 1.] {
                    let y = 5. + sign * (1.5 + gap) / 2.;
                    let bore = Solid::cylinder(0.75, 30., 32).translate(x, y, -5.);
                    stock = stock.difference(&bore);
                }
            }
            let b = stock.as_brep().unwrap();
            for segments in [24, 48] {
                let params = TessellationParams::from_segments(segments);
                let mesh = tessellate_brep_with(b, params);
                let plain = tessellate_solid(b, &params);
                assert_eq!(mesh.vertices, plain.vertices);
                assert_eq!(mesh.indices, plain.indices);
                assert!(mesh.boundary_edges().is_empty());
                assert!(mesh.non_manifold_edges().is_empty());
                let mut base = 0;
                for tri in mesh.indices.chunks_exact(3) {
                    let point = |k: usize| {
                        let i = 3 * tri[k] as usize;
                        let v = &mesh.vertices[i..];
                        [v[0] as f64, v[1] as f64, v[2] as f64]
                    };
                    let [a, b, c] = [0, 1, 2].map(point);
                    if a[2] == 0. && b[2] == 0. && c[2] == 0. {
                        base += 1;
                        let cross = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]);
                        assert!(cross < 0., "inverted base triangle {tri:?}");
                    }
                }
                assert!(base >= 4 * 384 + 10);
            }
        }
    }

    #[test]
    fn narrow_through_cut_preserves_separate_vertices_in_both_meshes() {
        use vcad_kernel::Solid;
        use vcad_kernel_tessellate::{
            frozen::capture_plan, tessellate_brep_with, tessellate_solid, TessellationParams,
        };
        let stock = super::build(0, [12., 10., 8.], [2.; 4]).unwrap();
        for tool in [
            Solid::cube(4., 4., 30.).translate(8. - 3e-5, 3., -5.),
            Solid::cylinder(2., 30., 32).translate(10. - 3e-5, 5., -5.),
            Solid::cube(4., 4., 30.).translate(8. - 1.1e-5, 3., -5.),
            Solid::cylinder(2., 30., 32).translate(10. - 1.1e-5, 5., -5.),
            // A small off-center bore used to reverse the rail on
            // an adjacent side, losing the structured mesh.
            Solid::cylinder(1.3, 30., 32).translate(1.3 + 8e-5, 4.75, -5.),
        ] {
            let result = stock.difference(&tool);
            let b = result.as_brep().unwrap();
            for count in [24, 31, 48, 96] {
                let params = TessellationParams::from_segments(count);
                let plan = capture_plan(b, &params).unwrap();
                for mesh in [
                    tessellate_solid(b, &params),
                    tessellate_brep_with(b, params),
                ] {
                    assert!(mesh.boundary_edges().is_empty());
                    assert!(mesh.non_manifold_edges().is_empty());
                    assert_eq!(mesh.num_vertices(), plan.nodes.len());
                    assert_eq!(mesh.num_triangles(), plan.triangles.len());
                    for t in mesh.indices.chunks_exact(3) {
                        let point = |i: u32| {
                            let k = 3 * i as usize;
                            let v = &mesh.vertices[k..];
                            vcad_kernel_math::Point3::new(v[0] as f64, v[1] as f64, v[2] as f64)
                        };
                        let (a, b, c) = (point(t[0]), point(t[1]), point(t[2]));
                        assert!(
                            (b - a).cross(c - a).norm() > 0.,
                            "{count}: {a:?} {b:?} {c:?}"
                        );
                    }
                }
            }
        }
    }

    #[test]
    fn rotated_thin_graph_strips_keep_positive_projected_area() {
        use vcad_kernel::Solid;
        use vcad_kernel_math::{Point2, Point3};
        use vcad_kernel_tessellate::{tessellate_brep_with, tessellate_solid, TessellationParams};
        use vcad_kernel_topo::Orientation;

        let stock = super::build(0, [60., 10., 8.], [2.; 4]).unwrap();
        for tool in [
            Solid::cube(4., 4., 30.).translate(56. - 1.1e-5, 3., -5.),
            Solid::cylinder(2., 30., 32).translate(58. - 1.1e-5, 5., -5.),
        ] {
            let result = stock.difference(&tool).rotate(25., 0., -30.);
            let b = result.as_brep().unwrap();
            let roof = b.topology.trimmed_patch.unwrap();
            let face = &b.topology.faces[roof];
            let slot = b
                .topology
                .solid_faces(b.solid_id)
                .position(|f| f == roof)
                .unwrap() as u32;
            let surface = &b.geometry.surfaces[face.surface_index];
            let origin = surface.evaluate(Point2::new(0., 0.));
            let u = surface.evaluate(Point2::new(1., 0.)) - origin;
            let v = surface.evaluate(Point2::new(0., 1.)) - origin;
            let axis = if face.orientation == Orientation::Reversed {
                v.cross(u)
            } else {
                u.cross(v)
            };
            for n in [24, 48] {
                let params = TessellationParams::from_segments(n);
                let plain = tessellate_solid(b, &params);
                let mesh = tessellate_brep_with(b, params);
                assert_eq!(plain.vertices, mesh.vertices);
                assert_eq!(plain.indices, mesh.indices);
                assert!(mesh.boundary_edges().is_empty());
                assert!(mesh.non_manifold_edges().is_empty());
                let point = |i: u32| {
                    let p = &mesh.vertices[3 * i as usize..];
                    Point3::new(p[0] as f64, p[1] as f64, p[2] as f64)
                };
                let mut count = 0;
                for (t, &owner) in mesh.indices.chunks_exact(3).zip(&mesh.face_ids) {
                    if owner == slot {
                        let (a, b, c) = (point(t[0]), point(t[1]), point(t[2]));
                        assert!((b - a).cross(c - a).dot(axis) > 0., "{n}: {t:?}");
                        count += 1;
                    }
                }
                assert!(count > (n * n) as usize);
            }
        }
    }

    #[test]
    fn separated_through_cuts_keep_both_rims_and_native_motion() {
        use vcad_kernel_tessellate::{tessellate_brep_with, tessellate_solid, TessellationParams};
        let c = Expr::constant;
        let p = Expr::param;
        let mut nodes = vec![NodeOp::BicubicBlock {
            sx: c(12.),
            sy: c(10.),
            sz: p(0),
            offsets: [p(1), p(2), p(3), p(4)],
        }];
        for k in [5, 8] {
            let stock = nodes.len() - 1;
            nodes.push(NodeOp::Cube {
                sx: p(k + 2),
                sy: p(k + 2),
                sz: c(30.),
            });
            nodes.push(NodeOp::Translate {
                target: stock + 1,
                x: p(k),
                y: p(k + 1),
                z: c(-5.),
            });
            nodes.push(NodeOp::Difference {
                a: stock,
                b: stock + 2,
            });
        }
        nodes.push(NodeOp::Rotate {
            target: 6,
            x_deg: p(11),
            y_deg: c(0.),
            z_deg: p(12),
        });
        let program = Arc::new(
            Program::from_spec(ProgramSpec {
                num_params: 13,
                param_names: (0..13).map(|i| format!("p{i}")).collect(),
                nodes,
                output: 7,
            })
            .unwrap(),
        );
        for gap in [3.25, 0.6, 0.1, 2e-5] {
            let theta = vec![
                8.,
                1.,
                -0.5,
                2.,
                1.5,
                1.5,
                3.5,
                3.,
                4.5 + gap,
                3.75,
                2.5,
                24.,
                -37.,
            ];
            let b = program.build_brep(&theta).unwrap();
            let t = &b.topology;
            assert_eq!(t.trim_stations.len(), 2 * 4 * 47);
            assert_eq!(t.faces.len(), 14);
            assert_eq!(
                t.faces
                    .values()
                    .filter(|f| f.inner_loops.len() == 2)
                    .count(),
                2
            );
            let top = t.trimmed_patch.unwrap();
            for &ring in &t.faces[top].inner_loops {
                assert_eq!(t.loop_len(ring), 192);
                assert_eq!(
                    t.loop_vertices(ring)
                        .iter()
                        .filter(|id| t.trim_stations.contains_key(id))
                        .count(),
                    188
                );
            }
            for n in [24, 48] {
                let params = TessellationParams::from_segments(n);
                let mesh = tessellate_brep_with(&b, params);
                let plain = tessellate_solid(&b, &params);
                assert_eq!(mesh.vertices, plain.vertices);
                assert_eq!(mesh.indices, plain.indices);
                assert!(mesh.boundary_edges().is_empty(), "{gap} {n}");
                assert!(mesh.non_manifold_edges().is_empty());
                let mut values = theta.clone();
                if gap == 2e-5 {
                    // The sampled slopes across this web disagree with
                    // the analytic normals. The flat version still has
                    // an oriented mesh and supports the same derivatives.
                    let err = Capture::new(program.clone(), values.clone(), n, 2, None)
                        .err()
                        .expect("unresolved curved strip");
                    assert!(err.to_string().contains("lost orientation"), "{err}");
                    values[1..5].fill(0.);
                }
                let cap = Capture::new(program.clone(), values, n, 2, None).unwrap();
                let stats = cap.analytical_seeding_stats(1e-6).unwrap();
                assert_eq!(stats.local_probe_steps, 0, "{stats:?}");
                assert_eq!(stats.full_fallback_params, 0, "{stats:?}");
                assert_eq!(cap.positions().len(), mesh.num_vertices());
            }
        }
    }

    #[test]
    fn mixed_through_cuts_keep_the_first_rim_and_periodic_seam() {
        check_circular_openings(false, [[3., 5.], [8., 4.]]);
    }

    #[test]
    fn two_bores_keep_independent_periodic_seams() {
        check_circular_openings(true, [[3., 5.], [8., 4.]]);
    }

    #[test]
    fn diagonal_bores_share_both_rims_through_zero_lift() {
        check_circular_openings(true, [[4.7, 3.7], [7.3, 6.3]]);
    }

    fn check_circular_openings(two_bores: bool, centers: [[f64; 2]; 2]) {
        let c = Expr::constant;
        let p = Expr::param;
        for left_first in [true, false] {
            let mut nodes = vec![NodeOp::BicubicBlock {
                sx: c(12.),
                sy: c(10.),
                sz: c(8.),
                offsets: [p(0), c(0.), c(0.), c(0.)],
            }];
            for left in [left_first, !left_first] {
                let stock = nodes.len() - 1;
                nodes.push(if left || two_bores {
                    NodeOp::Cylinder {
                        radius: p(if left { 1 } else { 2 }),
                        height: c(30.),
                        segments: 32,
                    }
                } else {
                    NodeOp::Cube {
                        sx: p(2),
                        sy: p(2),
                        sz: c(30.),
                    }
                });
                nodes.push(NodeOp::Translate {
                    target: stock + 1,
                    x: c(centers[usize::from(!left)][0]),
                    y: c(centers[usize::from(!left)][1]),
                    z: c(-5.),
                });
                nodes.push(NodeOp::Difference {
                    a: stock,
                    b: stock + 2,
                });
            }
            let build = |output: usize| {
                Arc::new(
                    Program::from_spec(ProgramSpec {
                        num_params: 3,
                        param_names: vec!["lift".into(), "radius".into(), "size".into()],
                        nodes: nodes[..=output].to_vec(),
                        output,
                    })
                    .unwrap(),
                )
            };
            let values = vec![0., 1.5, 2.];
            let first = build(3).build_brep(&values).unwrap();
            let program = build(6);
            let result = program.build_brep(&values).unwrap();
            let t = &result.topology;
            let old = &first.topology;
            let roof = old.trimmed_patch.unwrap();
            assert_eq!(t.trimmed_patch, Some(roof));
            assert_eq!(t.trim_stations.len(), if two_bores { 0 } else { 188 });
            for (id, station) in &old.trim_stations {
                assert_eq!(t.trim_stations.get(id), Some(station));
            }
            let previous = old.faces[roof].inner_loops[0];
            assert_eq!(t.faces[roof].inner_loops[0], previous);
            assert_eq!(t.loop_vertices(previous), old.loop_vertices(previous));
            let walls: Vec<_> = t
                .faces
                .values()
                .filter(|f| t.loop_len(f.outer_loop) == 770)
                .collect();
            assert_eq!(walls.len(), if two_bores { 2 } else { 1 });
            for wall in walls {
                let mut seam = 0;
                for edge in t.loop_half_edges(wall.outer_loop) {
                    let twin = t.half_edges[edge].twin.unwrap();
                    assert_eq!(t.half_edges[twin].twin, Some(edge));
                    seam += usize::from(t.half_edges[twin].loop_id == Some(wall.outer_loop));
                }
                assert_eq!(seam, 2);
            }
            use vcad_kernel_tessellate::{
                tessellate_brep_with, tessellate_solid, TessellationParams,
            };
            let params = TessellationParams::from_segments(24);
            if two_bores {
                use vcad_kernel_tessellate::frozen::{
                    capture_plan, evaluate_plan, evaluate_plan_naive, FrozenError,
                };
                let plan = capture_plan(&result, &params).unwrap();
                assert!(matches!(
                    evaluate_plan(&first, &plan),
                    Err(FrozenError::TopologyChanged { .. })
                ));

                // Neither a matching face census nor coincident positions
                // authorize a new seam origin or a different cap pairing.
                let mut shifted = result.clone();
                let edge = t.loops[previous].half_edge;
                shifted.topology.loops[previous].half_edge = t.half_edges[edge].next.unwrap();
                let mut swapped = result.clone();
                swapped.topology.faces[roof].inner_loops.swap(0, 1);
                let mut unmarked = result.clone();
                unmarked.topology.trimmed_patch = None;
                for changed in [&shifted, &swapped, &unmarked] {
                    for evaluate in [evaluate_plan, evaluate_plan_naive] {
                        assert!(matches!(
                            evaluate(changed, &plan),
                            Err(FrozenError::UnsupportedFace { .. })
                        ));
                    }
                }
            }
            let mesh = tessellate_brep_with(&result, params);
            let plain = tessellate_solid(&result, &params);
            assert_eq!(mesh.indices, plain.indices);
            assert_eq!(mesh.vertices, plain.vertices);
            assert!(mesh.boundary_edges().is_empty());
            assert!(mesh.non_manifold_edges().is_empty());
            let mut count = None;
            for lift in [0., 1e-5, -1e-5] {
                let cap = Capture::new(program.clone(), vec![lift, 1.5, 2.], 24, 2, None).unwrap();
                let stats = cap.analytical_seeding_stats(1e-6).unwrap();
                assert_eq!(stats.local_probe_steps, 0);
                assert_eq!(stats.full_fallback_params, 0);
                assert_eq!(
                    *count.get_or_insert(cap.positions().len()),
                    cap.positions().len()
                );
            }
        }
    }
}
