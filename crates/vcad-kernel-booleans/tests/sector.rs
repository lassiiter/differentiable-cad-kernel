use vcad_kernel_booleans::{boolean_op, BooleanOp};
use vcad_kernel_math::{Point3, Transform, Vec3};
use vcad_kernel_primitives::{make_cylinder, BRepSolid};
use vcad_kernel_sketch::{revolve, SketchProfile};
use vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};

fn drill(base: &BRepSolid, x: f64, y: f64, z: f64) -> BRepSolid {
    let mut cutter = make_cylinder(0.9, 16., 32);
    let t = Transform::translation(x, y, z);
    for v in cutter.topology.vertices.values_mut() {
        v.point = t.apply_point(&v.point);
    }
    for s in &mut cutter.geometry.surfaces {
        *s = s.transform(&t);
    }
    boolean_op(base, &cutter, BooleanOp::Difference, 32)
        .unwrap().into_brep().unwrap()
}

#[test]
fn intact_sector_rails_survive_internal_bores() {
    let profile = SketchProfile::rectangle(Point3::new(7., 0., 0.), Vec3::x(), Vec3::z(), 5., 14.);
    let co = 9.5 / 2_f64.sqrt();
    for angle in [90_f64, 180., 227.5] {
        let base = revolve(&profile, Point3::origin(), Vec3::z(), angle.to_radians()).unwrap();
        let result = drill(&base, co, co, -1.);
        let topo = &result.topology;
        let chart = topo.partial_turn.as_ref().expect("untouched outer loops");
        assert_eq!(chart.strips.len(), 4);
        assert_eq!(topo.faces.values().filter(|f| !f.inner_loops.is_empty()).count(), 2);
        for count in [79, 192, 257] {
            let plan = capture_plan(&result, &TessellationParams::from_segments(count)).unwrap();
            let mut edges = std::collections::BTreeSet::new();
            for &[a, b, c] in &plan.triangles {
                for edge in [(a, b), (b, c), (c, a)] {
                    assert!(edges.insert(edge));
                }
            }
            assert!(edges.iter().all(|&(a, b)| edges.contains(&(b, a))));
            let rim = plan.base_positions.iter().filter(|p| {
                let radius = p.x.hypot(p.y);
                (radius - 12.).abs() < 1e-8 || (radius - 7.).abs() < 1e-8
            });
            assert_eq!(rim.count(), 4 * (count as usize + 1));
            assert_eq!(plan.triangles.len(), 2 * plan.nodes.len());
        }
    }
}

#[test]
fn interrupted_sector_rails_do_not_keep_the_original_chart() {
    let profile = SketchProfile::rectangle(Point3::new(7., 0., 0.), Vec3::x(), Vec3::z(), 5., 14.);
    let base = revolve(&profile, Point3::origin(), Vec3::z(), std::f64::consts::FRAC_PI_2).unwrap();
    let center = 11.7 / 2_f64.sqrt();
    let clipped = drill(&base, center, center, -1.);
    assert!(clipped.topology.partial_turn.is_none());
}

#[test]
fn blind_bore_sews_both_rims_without_cracking_the_floor() {
    let profile = SketchProfile::rectangle(Point3::new(7., 0., 0.), Vec3::x(), Vec3::z(), 5., 14.);
    let base = revolve(&profile, Point3::origin(), Vec3::z(), std::f64::consts::PI).unwrap();
    for z in [5., -11.] {
        let part = drill(&base, 6.8, 6.2, z);
        let t = &part.topology;
        assert_eq!(t.faces.len(), 8);
        for (id, h) in &t.half_edges {
            let other = h.twin.expect("unpaired edge on a blind cut");
            assert_eq!(t.half_edges[other].twin, Some(id));
            assert_eq!(t.half_edges[other].origin, t.half_edge_dest(id));
        }
        for n in [79, 128, 192, 257] {
            let mut params = TessellationParams::from_segments(n);
            params.height_segments = 2;
            let plan = capture_plan(&part, &params).unwrap();
            assert_eq!(plan.triangles.len(), 2 * plan.nodes.len() - 4);
            let mut edges = std::collections::BTreeSet::new();
            for &[a, b, c] in &plan.triangles {
                for edge in [(a, b), (b, c), (c, a)] {
                    assert!(edges.insert(edge));
                }
            }
            assert!(edges.iter().all(|&(a, b)| edges.contains(&(b, a))));
        }
    }
}
