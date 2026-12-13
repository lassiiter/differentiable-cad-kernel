//! Check the actual B-rep before STEP reconstruction or mesh welding.
use std::collections::{HashMap, HashSet};
use vcad_kernel::Solid;

fn main() {
    for (w, d, h, r) in [
        (26.3, 19.7, 17.2, 5.4),
        (20., 20., 20., 5.),
        (18., 24., 12., 3.),
    ] {
        for (x, y) in [
            (0., 0.),
            (0., d / 2.),
            (w / 2., 0.),
            (w, d),
            (w / 2., d / 2.),
            (r / 2., 0.),
            (-r / 2., d / 2.),
            (w / 2., r / 2.),
        ] {
            for (z, depth) in [(-2., h + 4.), (0., h + 2.), (h / 2., h)] {
                let stock = Solid::cube(w, d, h);
                let cutter = Solid::cylinder(r, depth, 32).translate(x, y, z);
                let part = stock.difference(&cutter);
                print!("{w} {d} {h} {r} {x} {y} {z} {depth} ");
                let Some(b) = part.as_brep() else {
                    println!("fallback");
                    continue;
                };
                let t = &b.topology;
                let mut uses = HashMap::new();
                let mut missing = 0;
                let mut inconsistent = 0;
                let mut visited = HashSet::new();
                for (id, e) in &t.half_edges {
                    let (u, v) = (e.origin, t.half_edge_dest(id));
                    uses.entry((u.min(v), u.max(v)))
                        .or_insert_with(Vec::new)
                        .push(u);
                    if let Some(peer) = e.twin {
                        let mate = &t.half_edges[peer];
                        if mate.twin != Some(id)
                            || mate.origin != v
                            || t.half_edge_dest(peer) != u
                            || mate.edge != e.edge
                            || e.edge.is_none()
                        {
                            inconsistent += 1;
                        }
                    } else {
                        missing += 1;
                    }
                }
                let mut bad_stars = 0;
                for (v, vertex) in &t.vertices {
                    let Some(first) = vertex.half_edge else {
                        bad_stars += 1;
                        continue;
                    };
                    let mut curr = first;
                    loop {
                        let e = &t.half_edges[curr];
                        if !visited.insert(curr) || e.origin != v {
                            bad_stars += 1;
                            break;
                        }
                        let Some(next) = e.twin.and_then(|peer| t.half_edges[peer].next) else {
                            bad_stars += 1;
                            break;
                        };
                        if next == first {
                            break;
                        }
                        curr = next;
                    }
                }
                let same = uses
                    .values()
                    .filter(|u| u.len() == 2 && u[0] == u[1])
                    .count();
                let ambiguous = uses.values().filter(|u| u.len() != 2).count();
                let holes = t.faces.values().map(|f| f.inner_loops.len()).sum::<usize>();
                println!(
                    "{} {} {} {} {} {} {} {} {} {} {}",
                    t.vertices.len(),
                    t.edges.len(),
                    t.faces.len(),
                    holes,
                    t.half_edges.len(),
                    missing,
                    inconsistent,
                    same,
                    ambiguous,
                    bad_stars,
                    t.half_edges.len() - visited.len()
                );
            }
        }
    }
}
