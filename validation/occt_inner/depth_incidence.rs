//! Incidence and exactness in finite axial slots and windows.
use std::collections::BTreeMap;
use vcad_kernel::Solid;
fn main() {
    let stock = Solid::cylinder(16., 18., 32);
    let hollow = stock.shell(2.25).unwrap();
    for (name, s) in [("solid", stock), ("hollow", hollow)] {
        for (kind, z, d) in [("top", 11., 9.), ("bottom", -2., 9.), ("window", 5.5, 7.)] {
            let p = s.difference(&Solid::cube(12., 5., d).translate(10., -2.5, z));
            let b = p.as_brep().unwrap();
            let t = &b.topology;
            let mut free = BTreeMap::new();
            let mut use_count = 0;
            for (id, e) in &t.half_edges {
                let v = t.half_edge_dest(id);
                if let Some(peer) = e.twin {
                    let other = &t.half_edges[peer];
                    assert_eq!(other.origin, v);
                    assert_eq!(other.twin, Some(id));
                    assert_eq!(other.edge, e.edge);
                } else {
                    let l = e.loop_id.unwrap();
                    let f = &t.faces[t.loops[l].face.unwrap()];
                    let key = (
                        f.surface_index,
                        format!("{:?}", f.orientation),
                        format!("{:?}", b.geometry.surfaces[f.surface_index].surface_type()),
                    );
                    *free.entry(key).or_insert(0) += 1;
                    use_count += 1;
                }
            }
            println!(
                "{name}_{kind} {:?} faces={} halves={} unpaired={} {:?}",
                p.fidelity(),
                t.faces.len(),
                t.half_edges.len(),
                use_count,
                free
            );
        }
    }
}
