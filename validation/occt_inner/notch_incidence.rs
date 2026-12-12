//! Direct half-edge audit on an external-wall notch.
use std::collections::BTreeMap;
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
        let wall = stock.shell(t).unwrap();
        let cutter = Solid::cube(12., 2. * b, h + 4.).translate(l, -b, -2.);
        for (name, s) in [("solid", stock), ("hollow", wall)] {
            let part = s.difference(&cutter);
            let brep = part.as_brep().unwrap();
            let top = &brep.topology;
            let mut free = BTreeMap::new();
            let mut count = 0;
            for (id, e) in &top.half_edges {
                let u = e.origin;
                let v = top.half_edge_dest(id);
                if let Some(twin) = e.twin {
                    let other = &top.half_edges[twin];
                    assert_eq!(other.origin, v);
                    assert_eq!(other.twin, Some(id));
                    assert_eq!(other.edge, e.edge);
                } else {
                    free.entry((u.min(v), u.max(v)))
                        .or_insert_with(Vec::new)
                        .push((u, v));
                    count += 1;
                }
            }
            let same = free
                .values()
                .filter(|group| group.len() == 2 && group[0] == group[1])
                .count();
            println!(
                "{name}{i} total={} free={count} groups={} same={same}",
                top.half_edges.len(),
                free.len()
            );
        }
    }
}
