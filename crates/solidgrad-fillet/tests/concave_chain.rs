//! Two concave edges of a corner notch, mitred where they meet.

use solidgrad_brep::BRepSolid;
use solidgrad_fillet::{fillet_plane_chain_edges, is_plane_plane_chain_set};
use solidgrad_geom::{GeometryStore, Plane};
use solidgrad_math::Point3;
use solidgrad_topo::{EdgeId, Orientation, ShellType, Topology};
use std::collections::HashMap;

/// A cube of side 10 without its corner octant of side 5.
fn notched() -> BRepSolid {
    let faces: [&[[f64; 3]]; 9] = [
        &[[0., 0., 0.], [0., 10., 0.], [10., 10., 0.], [10., 0., 0.]],
        &[[0., 0., 0.], [10., 0., 0.], [10., 0., 10.], [0., 0., 10.]],
        &[[0., 0., 0.], [0., 0., 10.], [0., 10., 10.], [0., 10., 0.]],
        &[[0., 0., 10.], [10., 0., 10.], [10., 5., 10.], [5., 5., 10.], [5., 10., 10.], [0., 10., 10.]],
        &[[10., 0., 0.], [10., 10., 0.], [10., 10., 5.], [10., 5., 5.], [10., 5., 10.], [10., 0., 10.]],
        &[[0., 10., 0.], [0., 10., 10.], [5., 10., 10.], [5., 10., 5.], [10., 10., 5.], [10., 10., 0.]],
        &[[5., 5., 5.], [10., 5., 5.], [10., 10., 5.], [5., 10., 5.]],
        &[[5., 5., 5.], [5., 10., 5.], [5., 10., 10.], [5., 5., 10.]],
        &[[5., 5., 5.], [5., 5., 10.], [10., 5., 10.], [10., 5., 5.]],
    ];
    let (mut t, mut g) = (Topology::new(), GeometryStore::new());
    let (mut vertices, mut pending) = (HashMap::new(), HashMap::new());
    let mut shell = Vec::new();
    for loop_ in faces {
        let p: Vec<_> = loop_.iter().map(|p| Point3::new(p[0], p[1], p[2])).collect();
        let ids: Vec<_> = loop_
            .iter()
            .zip(&p)
            .map(|(k, &p)| *vertices.entry(k.map(|x| x as i64)).or_insert_with(|| t.add_vertex(p)))
            .collect();
        let half: Vec<_> = ids.iter().map(|&v| t.add_half_edge(v)).collect();
        for (i, &he) in half.iter().enumerate() {
            let (a, b) = (ids[i], ids[(i + 1) % ids.len()]);
            match pending.remove(&(b, a)) {
                Some(twin) => {
                    t.add_edge(twin, he);
                }
                None => {
                    pending.insert((a, b), he);
                }
            }
        }
        let ring = t.add_loop(&half);
        let s = g.add_surface(Box::new(Plane::new(p[0], p[1] - p[0], p[p.len() - 1] - p[0])));
        shell.push(t.add_face(ring, s, Orientation::Forward));
    }
    assert!(pending.is_empty());
    let shell = t.add_shell(shell, ShellType::Outer);
    let solid_id = t.add_solid(shell);
    BRepSolid { topology: t, geometry: g, solid_id }
}

fn edge(body: &BRepSolid, a: [f64; 3], b: [f64; 3]) -> EdgeId {
    let t = &body.topology;
    let at = |v, p: [f64; 3]| (t.vertices[v].point - Point3::new(p[0], p[1], p[2])).norm() < 1e-9;
    t.edges
        .iter()
        .find(|(_, e)| {
            let (u, v) = (t.half_edges[e.half_edge].origin, t.half_edge_dest(e.half_edge));
            (at(u, a) && at(v, b)) || (at(u, b) && at(v, a))
        })
        .map(|(id, _)| id)
        .unwrap()
}

#[test]
fn concave_mitre_adds_the_exact_volume() {
    let body = notched();
    let inner = [5., 5., 5.];
    let edges = [edge(&body, inner, [10., 5., 5.]), edge(&body, inner, [5., 10., 5.])];
    let r = 1.5_f64;
    assert!(is_plane_plane_chain_set(&body, &edges, r));
    let (out, results) = fillet_plane_chain_edges(&body, &edges, r);
    assert!(results.iter().all(|r| r.is_success()));
    let mesh = solidgrad_tessellate::tessellate_brep(&out, 64);
    assert!(mesh.boundary_edges().is_empty());
    let volume = solidgrad_tessellate::manifold::check_manifold(&mesh).signed_volume;
    // Each strip has the spandrel section, shortened by the mitre plane.
    let pi = std::f64::consts::PI;
    let area = r * r * (1. - pi / 4.);
    let moment = r.powi(3) * (5. / 6. - pi / 4.);
    let expected = 875. + 2. * (5. * area - moment);
    assert!((volume - expected).abs() < 1e-3, "{volume} {expected}");
}

#[test]
fn convex_and_concave_strips_do_not_share_a_mitre() {
    let body = notched();
    let edges = [
        edge(&body, [5., 5., 5.], [10., 5., 5.]),
        edge(&body, [10., 5., 5.], [10., 10., 5.]),
    ];
    assert!(!is_plane_plane_chain_set(&body, &edges, 1.));
}
