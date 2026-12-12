//! Check reciprocal topology and single connected vertex stars on the
//! analytic path. A mesh conversion could mask a hole in the input.
use std::collections::HashSet;
use vcad_kernel::Solid;
fn main() {
    for (i, (h, t, b, l)) in [
        (18., 2.25, 2.5, 10.),
        (23., 1.4, 3.8, 7.25),
        (13.2, 3.05, 1.75, 11.5),
    ]
    .into_iter()
    .enumerate()
    {
        let stock = Solid::cylinder(16., h, 32);
        let hollow = stock.shell(t).unwrap();
        let tool = Solid::cube(12., 2. * b, h + 4.).translate(l, -b, -2.);
        for (name, blank) in [("solid", stock), ("hollow", hollow)] {
            let part = blank.difference(&tool);
            assert!(part.degradations().is_empty(), "{:?}", part.degradations());
            let t = &part.as_brep().unwrap().topology;
            let mut seen = HashSet::new();
            for (v, vertex) in &t.vertices {
                let first = vertex.half_edge.expect("isolated vertex");
                let mut h = first;
                loop {
                    assert!(seen.insert(h));
                    let e = &t.half_edges[h];
                    assert_eq!(e.origin, v);
                    let twin = e.twin.unwrap();
                    assert_eq!(t.half_edges[twin].twin, Some(h));
                    assert_eq!(t.half_edges[twin].origin, t.half_edge_dest(h));
                    assert_eq!(t.half_edges[twin].edge, e.edge);
                    assert!([h, twin].contains(&t.edges[e.edge.unwrap()].half_edge));
                    assert_eq!(t.half_edges[e.next.unwrap()].prev, Some(h));
                    h = t.half_edges[twin].next.unwrap();
                    if h == first {
                        break;
                    }
                }
            }
            assert_eq!(seen.len(), t.half_edges.len());
            assert_eq!(seen.len(), 2 * t.edges.len());
            let mut holes = 0;
            for (f, face) in &t.faces {
                holes += face.inner_loops.len();
                for ring in std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied())
                {
                    assert_eq!(t.loops[ring].face, Some(f));
                    for h in t.loop_half_edges(ring) {
                        assert_eq!(t.half_edges[h].loop_id, Some(ring));
                        assert!(seen.remove(&h));
                    }
                }
            }
            assert!(seen.is_empty());
            let (v, e, f) = (t.vertices.len(), t.edges.len(), t.faces.len());
            assert_eq!(v + f, e + holes + 2);
            println!("{name}{i} vertices={v} edges={e} faces={f} holes={holes}");
        }
    }
}
