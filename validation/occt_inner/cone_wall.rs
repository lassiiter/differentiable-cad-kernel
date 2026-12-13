//! Six faces meeting along two cone sections, without using the Boolean splitter.
use std::collections::HashMap;
use std::path::PathBuf;
use vcad_kernel::vcad_kernel_geom::{ConeSurface, GeometryStore, Plane};
use vcad_kernel::vcad_kernel_math::{Point3, Vec3};
use vcad_kernel::vcad_kernel_primitives::BRepSolid;
use vcad_kernel::vcad_kernel_step::write_step_to_buffer_checked;
use vcad_kernel::vcad_kernel_topo::{Orientation, ShellType, Topology, VertexId};

pub(crate) fn solid(a: f64, b: f64, w: f64, n: usize, flip: bool) -> BRepSolid {
    let mut t = Topology::new();
    let mut geometry = GeometryStore::new();
    let h = 40.;
    let cone = ConeSurface::from_frustum(Point3::origin(), a, b, h).unwrap();
    let mut patch = Vec::new();
    let mut sides = [Vec::new(), Vec::new()];
    let mut back = Vec::new();
    let mut rings = Vec::new();
    let mut arcs = Vec::new();
    for (k, z) in [17., 23.].into_iter().enumerate() {
        let r = a + (b - a) * z / h;
        #[cfg(not(stations))]
        let angle = (w / r).asin();
        let mut ring = Vec::new();
        let base = t.add_vertex(Point3::new(12., -w, z));
        let end = t.add_vertex(Point3::new(12., w, z));
        ring.push(base);
        let arc: Vec<_> = (0..=16)
            .map(|j| {
                #[cfg(not(stations))]
                let u = angle * (j as f64 / 8. - 1.);
                #[cfg(stations)]
                let u = ((w / r) * (j as f64 / 8. - 1.)).asin();
                t.add_vertex(Point3::new(r * u.cos(), r * u.sin(), z))
            })
            .collect();
        ring.extend(&arc);
        ring.push(end);
        back.extend([base, end]);
        if k == 0 {
            ring.reverse();
        }
        rings.push(ring);
        arcs.push(arc);
    }
    for (i, y) in [-w, w].into_iter().enumerate() {
        let mut side = vec![back[i], arcs[0][16 * i]];
        for j in 1..n {
            let z = 17. + 6. * j as f64 / n as f64;
            let r = a + (b - a) * z / h;
            side.push(t.add_vertex(Point3::new((r * r - y * y).sqrt(), y, z)));
        }
        side.extend([arcs[1][16 * i], back[i + 2]]);
        sides[i] = side;
    }
    patch.extend_from_slice(&arcs[0]);
    patch.extend_from_slice(&sides[1][2..n + 1]);
    patch.extend(arcs[1].iter().rev().copied());
    patch.extend(sides[0][2..n + 1].iter().rev().copied());
    sides[1].reverse();
    let x = Vec3::x();
    let y = Vec3::y();
    let z = Vec3::z();
    let planes = [
        (rings.remove(0), y, x),
        (rings.remove(0), x, y),
        (sides[0].clone(), x, z),
        (sides[1].clone(), z, x),
        (vec![back[0], back[2], back[3], back[1]], z, y),
    ];
    let mut specs: Vec<_> = planes
        .into_iter()
        .map(|(v, u, w)| {
            let s = geometry.add_surface(Box::new(Plane::new(t.vertices[v[0]].point, u, w)));
            (s, v)
        })
        .collect();
    specs.push((geometry.add_surface(Box::new(cone)), patch));
    if flip {
        specs.reverse();
    }
    let mut edges = HashMap::new();
    let mut faces = Vec::new();
    for (s, v) in specs {
        let mut path = Vec::new();
        for j in 0..v.len() {
            let (a, b): (VertexId, VertexId) = (v[j], v[(j + 1) % v.len()]);
            let e = t.add_half_edge(a);
            path.push(e);
            if let Some(mate) = edges.remove(&(b, a)) {
                t.add_edge(mate, e);
            } else {
                assert!(edges.insert((a, b), e).is_none());
            }
        }
        let l = t.add_loop(&path);
        faces.push(t.add_face(l, s, Orientation::Forward));
    }
    assert!(edges.is_empty());
    #[cfg(stations)]
    {
        // Material coordinates are fixed fractions of the separation
        // between opposing planar supports, for both families of edges.
        let face = |i: usize| faces[if flip { 5 - i } else { i }];
        for arc in &arcs {
            for j in 1..16 {
                t.trim_stations.insert(arc[j], ([face(2), face(3)], j as f64 / 16.));
            }
        }
        sides[1].reverse();
        for side in &sides {
            for j in 1..n {
                t.trim_stations.insert(side[j+1], ([face(0), face(1)], j as f64 / n as f64));
            }
        }
    }
    let shell = t.add_shell(faces, ShellType::Outer);
    let solid_id = t.add_solid(shell);
    BRepSolid {
        topology: t,
        geometry,
        solid_id,
    }
}

fn main() {
    let root = PathBuf::from(std::env::args().nth(1).unwrap());
    std::fs::create_dir_all(&root).unwrap();
    let mut i = 0;
    for (a, b) in [(12., 26.), (26., 12.), (18., 20.)] {
        for w in [2., 4.] {
            for n in [2, 8, 32] {
                for flip in [false, true] {
                    let part = solid(a, b, w, n, flip);
                    let data = write_step_to_buffer_checked(&part).unwrap();
                    std::fs::write(root.join(format!("{i}.step")), data).unwrap();
                    println!("{i} {a} {b} {w} {n} {flip}");
                    i += 1;
                }
            }
        }
    }
}
