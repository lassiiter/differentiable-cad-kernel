//! Show live edge incidence before tessellation on boolean port features.
use vcad_kernel::Solid;

fn main() {
    for (kind, stock) in [
        ("box", Solid::cube(32., 24., 18.).translate(-16., -12., 0.)),
        ("drum", Solid::cylinder(16., 18., 32)),
    ] {
        let base = stock.shell(2.25).unwrap();
        for (tool, p) in [
            (
                "round",
                Solid::cylinder(3.25, 7.25, 32).translate(4., 0., 13.75),
            ),
            (
                "slot",
                Solid::cube(6.5, 5., 7.25).translate(0.75, -2.5, 13.75),
            ),
        ] {
            for (op, shape) in [
                ("open", base.difference(&p)),
                ("boss", base.union(&p)),
                ("plug", base.intersection(&p)),
            ] {
                println!("{kind}_{tool}_{op}");
                let b = shape.as_brep().unwrap();
                let t = &b.topology;
                for (_, face) in &t.faces {
                    let s = &b.geometry.surfaces[face.surface_index];
                    let mut desc = vec![];
                    for ring in
                        std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied())
                    {
                        let n = t.loop_len(ring);
                        let free = t
                            .loop_half_edges(ring)
                            .filter(|&h| t.half_edges[h].twin.is_none())
                            .count();
                        let z = t
                            .loop_half_edges(ring)
                            .map(|h| t.vertices[t.half_edges[h].origin].point.z)
                            .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), z| {
                                (l.min(z), h.max(z))
                            });
                        desc.push((n, free, z));
                    }
                    println!("  {:?} {:?} {:?}", s.surface_type(), face.orientation, desc);
                }
            }
        }
    }
}
