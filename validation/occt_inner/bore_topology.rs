//! Summarize axial trims and incidences before a whole-solid fillet.
use vcad_kernel::vcad_kernel_geom::{CylinderSurface, Plane};
use vcad_kernel::vcad_kernel_math::{Point3, Vec3};
use vcad_kernel::vcad_kernel_sketch::SketchProfile;
use vcad_kernel::Solid;

fn main() {
    let rect =
        SketchProfile::rectangle(Point3::new(-24., -16., 0.), Vec3::x(), Vec3::y(), 48., 32.);
    let stock = Solid::extrude(rect, Vec3::z() * 12.).unwrap();
    for kind in ["through", "blind", "counterbore", "bottom", "pair"] {
        let mut cut = stock
            .try_difference(
                &Solid::cylinder(4., if kind == "bottom" { 9. } else { 16. }, 64).translate(
                    -7.,
                    2.,
                    if kind == "blind" { 5. } else { -2. },
                ),
            )
            .unwrap();
        if kind == "counterbore" {
            cut = cut
                .try_difference(&Solid::cylinder(8., 8., 64).translate(-7., 2., 7.))
                .unwrap();
        }
        if kind == "pair" {
            cut = cut
                .try_difference(&Solid::cylinder(3.5, 16., 64).translate(11., -4., -2.))
                .unwrap();
        }
        let b = cut.as_brep().unwrap();
        let t = &b.topology;
        let (out, report) = cut.fillet_reported(1.);
        println!(
            "{kind}: {} faces, {} vertices. fillet {:?} ({}/{})",
            t.faces.len(),
            t.vertices.len(),
            out.err(),
            report.applied,
            report.requested
        );
        for (i, face) in &t.faces {
            let s = b.geometry.surfaces[face.surface_index].as_any();
            let mut desc = String::new();
            if let Some(c) = s.downcast_ref::<CylinderSurface>() {
                desc = format!(
                    "cyl {:?} {:?} {:?} r={}",
                    c.center, c.axis, c.ref_dir, c.radius
                );
            } else if let Some(p) = s.downcast_ref::<Plane>() {
                desc = format!("plane {:?} {:?}", p.origin, p.normal_dir);
            }
            if kind != "through"
                && face.inner_loops.is_empty()
                && s.is::<Plane>()
                && t.loop_len(face.outer_loop) == 4
            {
                continue;
            }
            println!("{i:?} {:?} {desc}", face.orientation);
            for l in std::iter::once(face.outer_loop).chain(face.inner_loops.iter().copied()) {
                let mut signs = [0; 3];
                let mut area = 0.;
                let mut missing = 0;
                let mut peers = std::collections::BTreeMap::new();
                let mut max_err = 0f64;
                let mut z = (f64::INFINITY, f64::NEG_INFINITY);
                for he in t.loop_half_edges(l) {
                    let e = &t.half_edges[he];
                    let p = t.vertices[e.origin].point;
                    let dest = t.half_edge_dest(he);
                    let q = t.vertices[dest].point;
                    area += 0.5 * (p.x * q.y - p.y * q.x);
                    if e.twin.is_none() {
                        missing += 1;
                        let neighbors: Vec<_> = t
                            .half_edges
                            .iter()
                            .filter(|(a, h)| {
                                *a != he
                                    && h.loop_id.is_some()
                                    && h.twin.is_none()
                                    && ((h.origin == e.origin && t.half_edge_dest(*a) == dest)
                                        || (h.origin == dest && t.half_edge_dest(*a) == e.origin))
                            })
                            .collect();
                        signs[if neighbors.len() != 1 {
                            2
                        } else if neighbors[0].1.origin == e.origin {
                            0
                        } else {
                            1
                        }] += 1;
                    }
                    z = (z.0.min(p.z), z.1.max(p.z));
                    if let Some(c) = s.downcast_ref::<CylinderSurface>() {
                        max_err = max_err
                            .max(((p - c.center).cross(*c.axis.as_ref()).norm() - c.radius).abs());
                    }
                    let other = e
                        .twin
                        .and_then(|h| t.half_edges[h].loop_id)
                        .and_then(|a| t.loops[a].face);
                    *peers.entry(other).or_insert(0) += 1;
                }
                println!("  {l:?} n={} z={z:?} dr={max_err:e} area_xy={area} open={missing} [same,opposite,other]={signs:?} {peers:?}",t.loop_len(l));
            }
        }
    }
}
