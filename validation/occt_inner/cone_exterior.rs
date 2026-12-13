//! Independent shell experiment. Add a periodic outer wall around the
//! analytic intersection's conical patch and keep that patch as a hole.
#[allow(dead_code)]
mod cone_wall;
use std::collections::HashMap;
use std::path::PathBuf;
use vcad_kernel::vcad_kernel_geom::{ConeSurface, GeometryStore, Plane};
use vcad_kernel::vcad_kernel_math::{Point3, Vec3};
use vcad_kernel::vcad_kernel_primitives::BRepSolid;
use vcad_kernel::vcad_kernel_step::write_step_to_buffer_checked;
use vcad_kernel::vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    TessellationParams,
};
use vcad_kernel::vcad_kernel_topo::{Orientation, ShellType, Topology};

fn part(a: f64, b: f64, w: f64, join: bool) -> BRepSolid {
    let seed = cone_wall::solid(a, b, w, 12, false);
    let mut t = Topology::new();
    let mut g = GeometryStore::new();
    let mut vertices = HashMap::new();
    for (id, v) in &seed.topology.vertices {
        let mut p = v.point;
        if join && p.x == 12. {
            p.x = 30.;
        }
        vertices.insert(id, t.add_vertex(p));
    }
    let mut edges = HashMap::new();
    let mut faces = Vec::new();
    let mut hole = None;
    let cone = ConeSurface::from_frustum(Point3::origin(), a, b, 40.).unwrap();
    for f in seed.topology.faces.values() {
        let mut ids = seed.topology.loop_vertices(f.outer_loop);
        ids.reverse();
        let mut path = Vec::new();
        for (&i, &j) in ids.iter().zip(ids.iter().cycle().skip(1)) {
            let e = t.add_half_edge(vertices[&i]);
            if let Some(other) = edges.remove(&(j, i)) {
                t.add_edge(other, e);
            } else {
                edges.insert((i, j), e);
            }
            path.push(e);
        }
        let l = t.add_loop(&path);
        let Some(p) = seed.geometry.surfaces[f.surface_index]
            .as_any()
            .downcast_ref::<Plane>()
        else {
            hole = Some(l);
            continue;
        };
        let p = if join && f.surface_index == 4 {
            Plane::new(Point3::new(30., 0., 0.), Vec3::y(), Vec3::z())
        } else {
            p.clone()
        };
        let s = g.add_surface(Box::new(p));
        faces.push(t.add_face(
            l,
            s,
            if join {
                Orientation::Forward
            } else {
                Orientation::Reversed
            },
        ));
    }
    assert!(edges.is_empty());
    let mut outer = Vec::new();
    for sign in [-1., 1.] {
        let high = (b > a) == (sign > 0.);
        let z = if high { 40. } else { 0. };
        let radius = if high { b } else { a };
        let v = t.add_vertex(Point3::new(-radius, 0., z));
        let cap = t.add_half_edge(v);
        let circle = t.add_half_edge(v);
        outer.extend([circle, t.add_half_edge(v)]);
        t.add_edge(cap, circle);
        let l = t.add_loop(&[cap]);
        let p = Plane::new(
            Point3::new(0., 0., z),
            Vec3::x(),
            Vec3::y() * if high { 1. } else { -1. },
        );
        faces.push(t.add_face(l, g.add_surface(Box::new(p)), Orientation::Forward));
    }
    t.add_edge(outer[1], outer[3]);
    let l = t.add_loop(&outer);
    let wall = t.add_face(l, g.add_surface(Box::new(cone)), Orientation::Forward);
    t.add_inner_loop(wall, hole.unwrap());
    faces.push(wall);
    let mut map = HashMap::new();
    for (old, &new) in seed.topology.faces.keys().zip(&faces) {
        map.insert(old, new);
    }
    for (v, (pair, f)) in &seed.topology.trim_stations {
        t.trim_stations
            .insert(vertices[v], (pair.map(|q| map[&q]), *f));
    }
    let shell = t.add_shell(faces, ShellType::Outer);
    let solid_id = t.add_solid(shell);
    BRepSolid {
        topology: t,
        geometry: g,
        solid_id,
    }
}

fn main() {
    let dir = PathBuf::from(std::env::args().nth(1).unwrap());
    std::fs::create_dir_all(&dir).unwrap();
    let mut i = 0;
    for (a, b) in [(12., 26.), (26., 12.), (18., 20.)] {
        for w in [2., 4.] {
            for join in [true, false] {
                let p = part(a, b, w, join);
                print!("{i} {a} {b} {w} {join} ");
                match write_step_to_buffer_checked(&p) {
                    Ok(data) => {
                        std::fs::write(dir.join(format!("{i}.step")), data).unwrap();
                        print!("written ");
                    }
                    Err(e) => {
                        println!("refused {e:?}");
                        i += 1;
                        continue;
                    }
                }
                let params = TessellationParams::from_segments(96);
                match capture_plan(&p, &params).and_then(|q| evaluate_plan(&p, &q)) {
                    Ok(m) => println!(
                        "mesh {} {} {} {}",
                        m.positions.len(),
                        m.triangles.len(),
                        m.open_edge_count(),
                        m.volume()
                    ),
                    Err(e) => println!("failed {e:?}"),
                }
                i += 1;
            }
        }
    }
}
