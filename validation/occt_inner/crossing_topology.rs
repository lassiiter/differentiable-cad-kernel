//! Count out-of-surface vertices and open topology after crossing a sector rim.
use vcad_kernel::vcad_kernel_geom::CylinderSurface;
use vcad_kernel::vcad_kernel_math::{Point3, Vec3};
use vcad_kernel::vcad_kernel_sketch::SketchProfile;
use vcad_kernel::Solid;
fn main() {
    for (i, rad) in [11.7, 7.3, 9.5].into_iter().enumerate() {
        for z in [-1., 5.] {
            let rect =
                SketchProfile::rectangle(Point3::new(7., 0., 0.), Vec3::x(), Vec3::z(), 5., 14.);
            let stock = Solid::revolve(rect, Point3::origin(), Vec3::z(), 90.).unwrap();
            let c = rad / 2f64.sqrt();
            let (x, y) = if i == 2 { (9.5, 0.3) } else { (c, c) };
            let body = stock
                .try_difference(&Solid::cylinder(0.9, 18., 64).translate(x, y, z))
                .unwrap();
            let s = body.as_brep().unwrap();
            let t = &s.topology;
            println!(
                "rim={i} z={z} faces={} vertices={} open={}",
                t.faces.len(),
                t.vertices.len(),
                t.half_edges.values().filter(|h| h.twin.is_none()).count()
            );
            for (id, f) in &t.faces {
                let surf = &s.geometry.surfaces[f.surface_index];
                let cyl = surf.as_any().downcast_ref::<CylinderSurface>();
                let mut bad = Vec::new();
                let mut open = 0;
                let mut peers = std::collections::BTreeMap::new();
                for he in t.loop_half_edges(f.outer_loop) {
                    let e = &t.half_edges[he];
                    let p = t.vertices[e.origin].point;
                    if let Some(c) = cyl {
                        let err = (p - c.center).cross(*c.axis.as_ref()).norm() - c.radius;
                        if err.abs() > 1e-8 {
                            bad.push((e.origin, p, err));
                        }
                    }
                    if e.twin.is_none() {
                        open += 1;
                    }
                    let peer = e
                        .twin
                        .and_then(|h| t.half_edges[h].loop_id)
                        .and_then(|l| t.loops[l].face);
                    *peers.entry(peer).or_insert(0) += 1;
                }
                println!(
                    "  {id:?} r={:?} {:?} n={} open={open} errors={} {peers:?}",
                    cyl.map(|c| c.radius),
                    f.orientation,
                    t.loop_len(f.outer_loop),
                    bad.len()
                );
                for q in bad.iter().take(4) {
                    println!("    {q:?}");
                }
            }
        }
    }
}
