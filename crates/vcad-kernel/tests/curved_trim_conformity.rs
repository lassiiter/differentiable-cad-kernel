//! Trimmed curved faces must share their boundary samples with whatever
//! is on the other side of the seam.
//!
//! A face a boolean leaves whole keeps its analytic seam loop, which
//! records nothing about how the split sampled the circle they now
//! share; the faces that close it off DO carry that ring. When the two
//! sides pick their own schedules the shell zippers open along every
//! such seam — no volume lost, just a mesh that is not closed. A bore
//! through a plain, unfilleted box was the smallest instance.

use vcad_kernel::Solid;

const SEGMENTS: u32 = 64;

fn open_edges(solid: &Solid) -> usize {
    solid.to_mesh(SEGMENTS).boundary_edges().len()
}

/// The smallest case: a through-bore in a plain box. Nothing curved is
/// filleted, nothing is re-split — the wall is one whole cylinder and
/// the two caps carry its ring as a hole loop.
#[test]
fn bore_through_plain_box_is_watertight() {
    let box_solid = Solid::cube(100.0, 100.0, 100.0);
    let bore = Solid::cylinder(10.0, 200.0, 48).translate(50.0, 50.0, -50.0);
    let result = box_solid.difference(&bore);

    assert_eq!(open_edges(&result), 0, "bore seam left the shell open");

    // A 48-gon bore removes slightly less than the true cylinder, so the
    // result sits just above the analytic value — that gap is chord
    // error, and it must stay that small.
    let analytic = 1.0e6 - std::f64::consts::PI * 100.0 * 100.0;
    let volume = result.volume();
    assert!(
        volume >= analytic && volume < analytic * 1.001,
        "{volume} vs analytic {analytic}"
    );
}

/// The same bore through a filleted box: the blends are untouched by the
/// cut, so this must be exactly as clean as the plain case.
#[test]
fn bore_through_filleted_box_is_watertight() {
    let filleted = Solid::cube(100.0, 100.0, 100.0)
        .fillet(12.0)
        .expect("r=12 fits a 100mm cube");
    let bore = Solid::cylinder(10.0, 200.0, 48).translate(50.0, 50.0, -50.0);
    let result = filleted.difference(&bore);

    assert_eq!(open_edges(&result), 0);
    // The bore removes π·r²·h from the filleted body; the blends are far
    // from it, so the whole difference is the bore.
    let expected = filleted.volume() - std::f64::consts::PI * 100.0 * 100.0;
    assert!(
        (result.volume() - expected).abs() < expected * 0.001,
        "{} vs {expected}",
        result.volume()
    );
}

/// Off-centre and non-axis-aligned bores exercise the same seam without
/// landing on the cylinder's u = 0 seam by luck.
#[test]
fn offset_bores_are_watertight() {
    let box_solid = Solid::cube(60.0, 60.0, 40.0);
    for (x, y, r) in [(20.0, 20.0, 6.0), (37.5, 22.5, 4.0), (30.0, 30.0, 12.5)] {
        let bore = Solid::cylinder(r, 200.0, 32).translate(x, y, -50.0);
        let result = box_solid.difference(&bore);
        assert_eq!(
            open_edges(&result),
            0,
            "bore r={r} at ({x},{y}) left the shell open"
        );
    }
}

/// Two bores through one box: each cap ends up with two hole rings, and
/// each wall must adopt its own.
#[test]
fn two_bores_share_a_cap_and_stay_watertight() {
    let box_solid = Solid::cube(80.0, 40.0, 20.0);
    let a = Solid::cylinder(5.0, 100.0, 32).translate(20.0, 20.0, -40.0);
    let b = Solid::cylinder(7.0, 100.0, 32).translate(60.0, 20.0, -40.0);
    let result = box_solid.difference(&a).difference(&b);

    assert_eq!(open_edges(&result), 0);
    let expected = 80.0 * 40.0 * 20.0 - std::f64::consts::PI * (25.0 + 49.0) * 20.0;
    assert!(
        (result.volume() - expected).abs() < expected * 0.01,
        "{} vs {expected}",
        result.volume()
    );
}

/// A holed planar face must not gain vertices of its own. The bridge +
/// ear-clip path used to drop a Steiner point every 8 mm along the
/// OUTER ring — a ring it shares with a neighbor that has no way to
/// know, so every one was an unweldable T-junction.
#[test]
fn holed_planar_face_keeps_its_outer_ring() {
    let plate = Solid::cube(200.0, 200.0, 10.0);
    let bore = Solid::cylinder(20.0, 100.0, 48).translate(100.0, 100.0, -40.0);
    let result = plate.difference(&bore);

    assert_eq!(
        open_edges(&result),
        0,
        "a 200mm face with a hole cracked along its own outer ring"
    );
}

#[test]
fn independent_through_cuts_rebind_rounded_frames() {
    let stock = Solid::cube(12., 10., 8.).fillet(1.25).unwrap();
    let tool = Solid::cylinder(1., 10., 48);
    let first = stock.difference(&tool.translate(4., 5., -1.));
    let body = first.as_brep().unwrap();
    let t = &body.topology;
    let bore = t.rounded_bore.expect("complete transverse bore");
    assert!(!t.follows_rounded_stock(bore));
    assert_eq!(
        t.faces.values().filter(|f| t.follows_rounded_stock(f.surface_index)).count(),
        26
    );
    let blind = stock.difference(&tool.translate(4., 5., 3.));
    let second = first.difference(&tool.translate(8., 5., -1.));
    let t = &second.as_brep().unwrap().topology;
    assert_eq!(t.additional_rounded_bores.len(), 1);
    let a = t.rounded_bore.unwrap();
    let b = t.additional_rounded_bores[0];
    assert_ne!(a, b);
    assert!(!t.follows_rounded_stock(a) && !t.follows_rounded_stock(b));
    let pocket = first.difference(&tool.translate(8., 5., 3.));
    for part in [blind, pocket] {
        assert!(part.as_brep().unwrap().topology.rounded_bore.is_none());
    }
}

#[test]
fn a_short_bore_arc_across_a_generator_is_uncertified_in_either_order() {
    use vcad_kernel::{BooleanError, BooleanOp};
    use vcad_kernel_booleans::SsiError;
    use vcad_kernel_geom::SurfaceKind;
    let place = |s: Solid| s.rotate(19., -7., 38.).translate(15., -8., 2.);
    let stock = place(Solid::cube(12., 16., 8.).fillet(2.5).unwrap());
    let cutter = place(Solid::cylinder(1., 10., 48).translate(3.4999, 8., -1.));
    for (a, b) in [(&stock, &cutter), (&cutter, &stock)] {
        assert!(matches!(
            a.try_boolean_reported_exact(b, BooleanOp::Intersection),
            Err(BooleanError::Ssi(SsiError::Uncertified {
                a: SurfaceKind::Cylinder,
                b: SurfaceKind::Cylinder
            }))
        ));
    }
}

#[test]
fn a_short_internal_cutter_does_not_reach_the_tangent_generators() {
    use vcad_kernel::BooleanOp;
    let stock = Solid::cube(12., 16., 8.).fillet(2.5).unwrap();
    let cutter = Solid::cylinder(1., 2., 48).translate(3.4999, 8., 3.);
    let (body, event) = stock
        .try_boolean_reported_exact(&cutter, BooleanOp::Difference)
        .unwrap();
    assert!(event.is_none());
    assert_eq!(body.as_brep().unwrap().topology.faces.len(), 29);
}

#[test]
fn a_reversed_tool_meeting_either_through_bore_is_uncertified() {
    use vcad_kernel::{BooleanError, BooleanOp};
    use vcad_kernel_booleans::SsiError;
    use vcad_kernel_geom::SurfaceKind;
    let tool = Solid::cylinder(1., 10., 48);
    let block = Solid::cube(15., 10., 8.);
    let first = block.difference(&tool.translate(4., 5., -1.));
    let pair = first.difference(&tool.translate(11., 5., -1.));
    let place = |s: Solid| s.rotate(19., 7., -21.).translate(8., -7., 4.);
    let stock = place(pair);
    let cutter = |x| {
        place(
            Solid::cylinder(0.75, 10., 48)
                .rotate(180., 0., 0.)
                .translate(x, 5., 9.),
        )
    };
    for x in [5.75, 9.2501] {
        assert!(matches!(
            stock.try_boolean_reported_exact(&cutter(x), BooleanOp::Difference),
            Err(BooleanError::Ssi(SsiError::Uncertified {
                a: SurfaceKind::Cylinder,
                b: SurfaceKind::Cylinder,
            }))
        ));
    }
    let (clear, event) = stock
        .try_boolean_reported_exact(&cutter(7.5), BooleanOp::Difference)
        .unwrap();
    assert!(event.is_none());
    assert_eq!(clear.as_brep().unwrap().topology.faces.len(), 9);
}
