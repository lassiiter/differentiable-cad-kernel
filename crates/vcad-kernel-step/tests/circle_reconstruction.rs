//! Conformance: curved boundaries must export as analytic CIRCLE edges.
//!
//! The regression this pins: every edge used to be written as a LINE, so a
//! circular intersection edge (cylinder ∩ plane) exported as a chain of ~n
//! chord edges deviating from the analytic surfaces by the chord sagitta
//! (r·(1−cos(π/n)) ≈ 0.06 mm at r=50, n=66). With the spec-conventional
//! 1e-6 uncertainty declared, conforming importers (Shapr3D, OCC) failed to
//! sew those edges to the surfaces and DROPPED the curved faces — annular
//! faces and cylinder walls were simply absent, while all-planar boxes
//! rendered perfectly.
//!
//! The assertions here are entity-graph assertions on the STEP text; the
//! real acceptance oracle is a third-party kernel (validated against
//! FreeCAD/OpenCascade: all faces present, sews to a valid closed solid,
//! analytic-exact volume). vcad's own reader is deliberately NOT the oracle
//! — that circular-validation trap has bitten twice before.

use std::collections::HashMap;

use vcad_kernel_booleans::{boolean_op, BooleanOp};
use vcad_kernel_math::Transform;
use vcad_kernel_primitives::{make_cube, make_cylinder};
use vcad_kernel_step::{read_step_from_buffer, write_step_to_buffer};

/// Minimal STEP entity graph: id -> (keyword, referenced ids).
fn parse_entities(step: &str) -> HashMap<u64, (String, Vec<u64>)> {
    let mut out = HashMap::new();
    for line in step.lines() {
        let Some(rest) = line.strip_prefix('#') else {
            continue;
        };
        let Some((id, body)) = rest.split_once(" = ") else {
            continue;
        };
        let Ok(id) = id.parse::<u64>() else { continue };
        let keyword: String = body
            .chars()
            .take_while(|c| c.is_ascii_alphanumeric() || *c == '_')
            .collect();
        let mut refs = Vec::new();
        for (i, c) in body.char_indices() {
            if c == '#' {
                let num: String = body[i + 1..]
                    .chars()
                    .take_while(|c| c.is_ascii_digit())
                    .collect();
                if let Ok(n) = num.parse() {
                    refs.push(n);
                }
            }
        }
        out.insert(id, (keyword, refs));
    }
    out
}

/// For every ADVANCED_FACE on a CYLINDRICAL_SURFACE, count LINE-backed and
/// CIRCLE-backed edges in its bounds.
fn cylindrical_face_edge_stats(step: &str) -> Vec<(usize, usize)> {
    let ent = parse_entities(step);
    let curve_kind = |edge_curve: u64| -> Option<&str> {
        // EDGE_CURVE('', #start, #end, #curve, sense)
        let (kw, refs) = ent.get(&edge_curve)?;
        if kw != "EDGE_CURVE" {
            return None;
        }
        let (ck, _) = ent.get(refs.get(2)?)?;
        Some(ck.as_str())
    };
    let mut stats = Vec::new();
    for (kw, refs) in ent.values() {
        if kw != "ADVANCED_FACE" {
            continue;
        }
        let Some(surf) = refs.last() else { continue };
        if ent.get(surf).map(|(k, _)| k.as_str()) != Some("CYLINDRICAL_SURFACE") {
            continue;
        }
        let (mut lines, mut circles) = (0usize, 0usize);
        for bound in &refs[..refs.len() - 1] {
            let Some((_, loop_refs)) = ent.get(bound) else {
                continue;
            };
            let Some((_, oe_refs)) = loop_refs.first().and_then(|l| ent.get(l)) else {
                continue;
            };
            for oe in oe_refs {
                let Some((_, ec_refs)) = ent.get(oe) else {
                    continue;
                };
                if let Some(kind) = ec_refs.first().and_then(|e| curve_kind(*e)) {
                    match kind {
                        "LINE" => lines += 1,
                        "CIRCLE" => circles += 1,
                        _ => {}
                    }
                }
            }
        }
        stats.push((lines, circles));
    }
    stats
}

fn assert_conformant(step: &str, what: &str) {
    assert!(
        step.contains("CIRCLE("),
        "{what}: no CIRCLE entities — circular edges were not reconstructed"
    );
    for (i, (lines, circles)) in cylindrical_face_edge_stats(step).iter().enumerate() {
        assert!(
            *lines <= 4,
            "{what}: cylindrical face {i} is bounded by {lines} LINE edges \
             (> 4) — a chord-chain polyline survived reconstruction"
        );
        assert!(
            *circles >= 1,
            "{what}: cylindrical face {i} has no CIRCLE boundary edges"
        );
    }
    assert!(
        step.contains("LENGTH_MEASURE(1.0E-6)"),
        "{what}: declared uncertainty is not the spec-conventional 1e-6"
    );
    // The product anchor conforming importers traverse.
    for kw in [
        "PRODUCT(",
        "SHAPE_DEFINITION_REPRESENTATION",
        "ADVANCED_BREP_SHAPE_REPRESENTATION",
    ] {
        assert!(step.contains(kw), "{what}: missing product anchor {kw}");
    }
}

#[test]
fn pristine_cylinder_exports_circles() {
    let buf = write_step_to_buffer(&make_cylinder(10.0, 20.0, 32)).unwrap();
    let step = String::from_utf8_lossy(&buf);
    assert_conformant(&step, "cylinder");
    // Two boundary circles, each split into two semicircular arcs.
    assert_eq!(
        step.matches("CIRCLE(").count(),
        4,
        "expected 2 circles x 2 arcs"
    );
    // Readback sanity (not the acceptance oracle).
    assert_eq!(read_step_from_buffer(&buf).unwrap().len(), 1);
}

#[test]
fn boolean_difference_reconstructs_arcs() {
    let cube = make_cube(20.0, 20.0, 20.0);
    let cyl = make_cylinder(5.0, 30.0, 32);
    let result = boolean_op(&cube, &cyl, BooleanOp::Difference, 32).unwrap();
    let buf = write_step_to_buffer(result.as_brep().unwrap()).unwrap();
    let step = String::from_utf8_lossy(&buf);
    assert_conformant(&step, "cube minus cylinder");
    assert_eq!(read_step_from_buffer(&buf).unwrap().len(), 1);
}

#[test]
fn split_cylinder_rims_have_no_transverse_chords() {
    // Repeated flush bosses split the caps and leave some short rim
    // segments with no intermediate vertex to fit a circle through.
    let mut gear = make_cylinder(17.35, 8.0, 44);
    for i in 0..16 {
        let mut tooth = make_cube(1.2, 0.70, 8.0);
        for t in [
            Transform::translation(17.3, -0.42, 0.0),
            Transform::rotation_z(std::f64::consts::TAU * i as f64 / 16.0),
        ] {
            for (_, v) in &mut tooth.topology.vertices {
                v.point = t.apply_point(&v.point);
            }
            for s in &mut tooth.geometry.surfaces {
                *s = s.transform(&t);
            }
        }
        gear = boolean_op(&gear, &tooth, BooleanOp::Union, 44)
            .unwrap()
            .into_brep()
            .unwrap();
    }
    let buf = write_step_to_buffer(&gear).unwrap();
    let walls = cylindrical_face_edge_stats(&String::from_utf8_lossy(&buf));
    assert!(walls.len() >= 16);
    for (lines, arcs) in walls {
        assert_eq!(lines, 2, "only the two axial sides should be straight");
        assert!(arcs >= 2);
    }
}

#[test]
fn through_hole_reconstructs_full_circles() {
    // The annulus-style case from the field report: a plate with a round
    // through-hole. The plate faces carry the hole as full-circle inner
    // loops; the hole wall is a cylindrical band.
    let plate = make_cube(40.0, 40.0, 10.0);
    let mut hole = make_cylinder(8.0, 30.0, 64);
    let t = Transform::translation(20.0, 20.0, -5.0);
    for (_, v) in &mut hole.topology.vertices {
        v.point = t.apply_point(&v.point);
    }
    for s in &mut hole.geometry.surfaces {
        *s = s.transform(&t);
    }
    let result = boolean_op(&plate, &hole, BooleanOp::Difference, 64).unwrap();
    let buf = write_step_to_buffer(result.as_brep().unwrap()).unwrap();
    let step = String::from_utf8_lossy(&buf);
    assert_conformant(&step, "plate with hole");
    // Each cap must reuse the closed EDGE_CURVE anchored at the wall seam.
    // Counting CIRCLE entities alone misses both disconnected duplicates
    // and a cap replaced by chords.
    assert_eq!(cylindrical_face_edge_stats(&step), vec![(2, 2)]);
    let ent = parse_entities(&step);
    let mut caps = HashMap::new();
    let mut wall = Vec::new();
    let mut seams = Vec::new();
    for (&face, (kind, refs)) in &ent {
        if kind != "ADVANCED_FACE" {
            continue;
        }
        let (&support, bounds) = refs.split_last().unwrap();
        let cylindrical = ent[&support].0 == "CYLINDRICAL_SURFACE";
        for bound in bounds {
            if !cylindrical && ent[bound].0 != "FACE_BOUND" {
                continue;
            }
            let oriented = &ent[&ent[bound].1[0]].1;
            for oe in oriented {
                let edge = ent[oe].1[0];
                let curve = &ent[&edge].1;
                if cylindrical && ent[&curve[2]].0 == "LINE" {
                    seams.push(edge);
                    continue;
                }
                assert_eq!(ent[&curve[2]].0, "CIRCLE");
                assert_eq!(curve[0], curve[1], "rim must be closed");
                if cylindrical {
                    wall.push(edge);
                } else {
                    assert_eq!(ent[&support].0, "PLANE");
                    assert!(caps.insert(face, edge).is_none());
                }
            }
        }
    }
    assert_eq!(seams[0], seams[1]);
    assert_ne!(wall[0], wall[1]);
    let mut rims: Vec<_> = caps.into_values().collect();
    rims.sort_unstable();
    wall.sort_unstable();
    assert_eq!(rims, wall);
    assert_eq!(read_step_from_buffer(&buf).unwrap().len(), 1);
}

#[test]
fn transverse_drill_keeps_shared_curved_trims_and_a_straight_seam() {
    for (y, sign, spin, radius, scale) in [
        (0., 1., 0., 1.5, 1.),
        (0.35, -1., 0., 1.5, 1.),
        (1.5, 1., 0., 1.5, 1.),
        (1.5, 1., 0., 1.5 - 5e-6, 1.),
        (1.5, 1., 0., 1.5 + 5e-6, 1.),
        (-1.5, -1., 0., 1.5, 1.),
        (-3.4, -1., 0., 1.5, 1.),
        (0.35, 1., 0.327, 1.5, 1.),
        (3.4999, 1., 0., 1.5, 0.25),
        (-3.4999, -1., 0., 1.5, 0.5),
    ] {
        let stock = make_cylinder(5. * scale, 16. * scale, 48);
        let mut tool = make_cylinder(radius * scale, 14. * scale, 48);
        for t in [
            Transform::rotation_z(spin),
            Transform::rotation_y(sign * std::f64::consts::FRAC_PI_2),
            Transform::translation(-7. * sign * scale, y * scale, 8. * scale),
        ] {
            for (_, v) in &mut tool.topology.vertices {
                v.point = t.apply_point(&v.point);
            }
            for surface in &mut tool.geometry.surfaces {
                *surface = surface.transform(&t);
            }
        }
        let cut = boolean_op(&stock, &tool, BooleanOp::Difference, 48).unwrap();
        let brep = cut.as_brep().unwrap();
        // No orphan chord chains, even when local samples are closer
        // than the coarse weld tolerance on a small stock.
        assert!(brep.topology.transverse_drill.is_some());
        for face in brep.topology.faces.values() {
            for h in brep.topology.loop_half_edges(face.outer_loop) {
                let other = brep.topology.half_edges[h].twin.unwrap();
                assert_eq!(brep.topology.half_edges[other].twin, Some(h));
            }
        }
        let data = vcad_kernel_step::write_step_to_buffer_checked(brep).unwrap();
        let text = String::from_utf8(data).unwrap();
        // Only the drill seam is straight. Each opening has three
        // shared trim arcs and four oblique stock partitions, including
        // when a rim extremum crosses the original stock seam.
        assert_eq!(text.matches(" = LINE(").count(), 1, "offset {y}");
        assert_eq!(text.matches(" = B_SPLINE_CURVE_WITH_KNOTS(").count(), 14, "offset {y}");
    }
}

#[test]
fn third_drill_keeps_isolated_stock_divider_arcs() {
    let mut body = make_cylinder(5., 16., 48);
    for (i, r, y) in [(0., 1.25, 0.25), (2., 0.875, 0.), (1., 1., -0.3)] {
        let mut tool = make_cylinder(r, 14., 48);
        let pose = Transform::rotation_z((37_f64 * i).to_radians())
            .then(&Transform::translation(-7., y, 2. + 4. * i))
            .then(&Transform::rotation_y(std::f64::consts::FRAC_PI_2))
            .then(&Transform::rotation_z(19_f64.to_radians()));
        for v in tool.topology.vertices.values_mut() {
            v.point = pose.apply_point(&v.point);
        }
        for s in &mut tool.geometry.surfaces {
            *s = s.transform(&pose);
        }
        let cut = boolean_op(&body, &tool, BooleanOp::Difference, 48).unwrap();
        body = cut.as_brep().unwrap().clone();
    }
    let step = vcad_kernel_step::write_step_to_buffer_checked(&body).unwrap();
    let text = String::from_utf8(step).unwrap();
    // One straight seam for each cutter. The short interface interval
    // between two adjacent stock junctions must still be a circle.
    assert_eq!(text.matches(" = LINE(").count(), 3);
}
