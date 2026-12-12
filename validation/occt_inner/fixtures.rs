//! Replay the actual Rust fixtures without substituting a Python model.
use std::{env, fs, path::Path};
use vcad_kernel::{
    vcad_kernel_booleans::{boolean_op, BooleanOp},
    vcad_kernel_math::Transform,
    vcad_kernel_primitives::{make_cube, make_cylinder, BRepSolid},
    vcad_kernel_tessellate::tessellate_brep,
    Solid,
};

fn apply(brep: &mut BRepSolid, t: Transform) {
    for (_, v) in &mut brep.topology.vertices {
        v.point = t.apply_point(&v.point);
    }
    for s in &mut brep.geometry.surfaces {
        *s = s.transform(&t);
    }
}

fn plate() -> BRepSolid {
    let mut hole = make_cylinder(8., 30., 64);
    apply(&mut hole, Transform::translation(20., 20., -5.));
    boolean_op(&make_cube(40., 40., 10.), &hole, BooleanOp::Difference, 64)
        .unwrap()
        .into_brep()
        .unwrap()
}

fn gear(overhang: f64) -> BRepSolid {
    let mut blank = make_cylinder(17.35, 8., 44);
    for i in 0..16 {
        let mut tooth = make_cube(1.2, 0.70, 8. + 2. * overhang);
        apply(&mut tooth, Transform::translation(17.3, -0.42, -overhang));
        apply(
            &mut tooth,
            Transform::rotation_z(std::f64::consts::TAU * i as f64 / 16.),
        );
        blank = boolean_op(&blank, &tooth, BooleanOp::Union, 44)
            .unwrap()
            .into_brep()
            .unwrap();
    }
    blank
}

fn hub(joined: bool) -> Solid {
    let z = if joined { 0. } else { -15. };
    let hub = Solid::cylinder(15., 30., 64);
    let flange = Solid::cylinder(35., 6., 64).translate(0., 0., z);
    let mut bore = Solid::cylinder(6., 40., 32);
    if joined {
        bore = bore.translate(0., 0., -5.);
    }
    let mut result = hub.union(&flange).difference(&bore);
    for i in 0..6 {
        let a = std::f64::consts::TAU * i as f64 / 6.;
        let bolt = Solid::cylinder(4., 10., 24).translate(
            25. * a.cos(),
            25. * a.sin(),
            if joined { -2. } else { z },
        );
        result = result.difference(&bolt);
    }
    result
}

fn main() {
    let base = env::args().nth(1).unwrap();
    for (name, solid, n) in [
        ("plate", Solid::from_brep(plate()), 64),
        ("gear", Solid::from_brep(gear(0.)), 44),
        ("overhang", Solid::from_brep(gear(0.5)), 44),
        ("separated", hub(false), 32),
        ("joined", hub(true), 32),
    ] {
        let path = Path::new(&base).join(name);
        let t = &solid.as_brep().unwrap().topology;
        let mut twin_errors = 0;
        let mut orphans = 0;
        let mut wrong_edges = 0;
        for (id, h) in &t.half_edges {
            if h.loop_id.is_none() {
                continue;
            }
            if let Some(twin) = h.twin {
                let other = &t.half_edges[twin];
                if h.origin != t.half_edge_dest(twin)
                    || other.origin != t.half_edge_dest(id)
                    || other.twin != Some(id)
                {
                    if twin_errors < 2 {
                        eprintln!(
                            "{name} {id:?} {:?}->{:?} vs {:?}->{:?}",
                            t.vertices[h.origin].point,
                            t.vertices[t.half_edge_dest(id)].point,
                            t.vertices[other.origin].point,
                            t.vertices[t.half_edge_dest(twin)].point
                        );
                    }
                    twin_errors += 1;
                }
            } else {
                orphans += 1;
            }
            if let Some(e) = h.edge {
                let start = t.edges[e].half_edge;
                if start != id && h.twin != Some(start) {
                    wrong_edges += 1;
                }
            }
        }
        eprintln!("{name} {twin_errors} twin errors {orphans} orphans {wrong_edges} wrong edges");
        let mesh = if n == 32 {
            solid.to_mesh(n)
        } else {
            tessellate_brep(solid.as_brep().unwrap(), n)
        };
        fs::write(
            path.with_extension("f32"),
            mesh.vertices
                .iter()
                .flat_map(|x| x.to_le_bytes())
                .collect::<Vec<_>>(),
        )
        .unwrap();
        fs::write(
            path.with_extension("u32"),
            mesh.indices
                .iter()
                .flat_map(|x| x.to_le_bytes())
                .collect::<Vec<_>>(),
        )
        .unwrap();
        match solid.to_step_buffer() {
            Ok(data) => fs::write(path.with_extension("step"), data).unwrap(),
            Err(err) => fs::write(path.with_extension("error"), format!("{err:?}")).unwrap(),
        }
    }
}
