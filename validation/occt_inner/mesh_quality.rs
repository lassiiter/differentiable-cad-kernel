//! Compare display and frozen meshes against independently constructed analytic surfaces.
use std::collections::BTreeMap;
use vcad_kernel::vcad_kernel_math::{Point3, Vec3};
use vcad_kernel::vcad_kernel_step::read_step_with_report;
use vcad_kernel::vcad_kernel_tessellate::{
    frozen::{canonical_index, capture_plan, mesh_volume},
    tessellate_brep_with, TessellationParams,
};

fn main() {
    let mut args = std::env::args().skip(1);
    let file = args.next().unwrap();
    let radius: f64 = args.next().unwrap().parse().unwrap();
    let mut args = args.peekable();
    let (ry, theta): (f64, f64) = if args.peek().map(String::as_str) == Some("--pose") {
        args.next();
        (
            args.next().unwrap().parse().unwrap(),
            args.next().unwrap().parse().unwrap(),
        )
    } else {
        (radius.abs(), 0.)
    };
    let local = |p: Point3| {
        if theta == 0. {
            return p;
        }
        let (s, c) = theta.to_radians().sin_cos();
        let q = p - Point3::new(11., -8., 4.);
        Point3::new(q.x, q.y * c + q.z * s, q.z * c - q.y * s)
    };
    let roof = radius < 0.;
    let center = if roof {
        Point3::new(5.5, 5., 0.)
    } else {
        Point3::origin()
    };
    let read = read_step_with_report(std::path::Path::new(&file)).unwrap();
    assert!(read.report.is_clean());
    let [b] = read.solids.as_slice() else {
        panic!("one solid expected")
    };
    let ci = canonical_index(b);
    let t = &b.topology;
    for (slot, id) in ci.faces.iter().enumerate() {
        let f = &t.faces[*id];
        let s = &b.geometry.surfaces[f.surface_index];
        let points = t.loop_vertices(f.outer_loop);
        let mut counts = BTreeMap::new();
        for h in t.loop_half_edges(f.outer_loop) {
            let mate = t.half_edges[h].twin.unwrap();
            let g = t.loops[t.half_edges[mate].loop_id.unwrap()].face.unwrap();
            *counts
                .entry(ci.faces.iter().position(|k| *k == g).unwrap())
                .or_insert(0) += 1;
        }
        println!(
            "face={slot} kind=\"{:?}\" reversed={} outer={} holes={} mates=\"{}\"",
            s.surface_type(),
            f.orientation == vcad_kernel::vcad_kernel_topo::Orientation::Reversed,
            points.len(),
            f.inner_loops.len(),
            format!("{counts:?}").replace(" ", "")
        );
    }
    for arg in args {
        let n: u32 = arg.parse().unwrap();
        let params = TessellationParams::from_segments(n);
        let display = tessellate_brep_with(b, params);
        let pos: Vec<_> = display
            .vertices
            .chunks_exact(3)
            .map(|p| Point3::new(p[0] as f64, p[1] as f64, p[2] as f64))
            .collect();
        let dv = mesh_volume(&pos, display.indices.as_chunks::<3>().0);
        let plan = capture_plan(b, &params).unwrap();
        let v = mesh_volume(&plan.base_positions, &plan.triangles);
        let mut edges = BTreeMap::new();
        for tri in &plan.triangles {
            for i in 0..3 {
                let (a, b) = (tri[i], tri[(i + 1) % 3]);
                edges.entry((a.min(b), a.max(b))).or_insert([0, 0])[usize::from(a > b)] += 1;
            }
        }
        let bad = edges.values().filter(|e| **e != [1, 1]).count();
        println!(
            "n={n} nodes={} v={v} displayed={dv} bad={bad} open={} excess={}",
            plan.nodes.len(),
            display.boundary_edges().len(),
            display.non_manifold_edges().len()
        );
        for (slot, id) in ci.faces.iter().enumerate() {
            let f = &t.faces[*id];
            let s = &b.geometry.surfaces[f.surface_index];
            let mut area = 0.;
            let mut volume = 0.;
            let mut axial = 0.;
            let mut worst: f64 = 0.;
            let mut base: f64 = 0.;
            let mut invalid = 0;
            let mut count = 0;
            let radius = radius.abs();
            let mut flip = 0;
            let role = if roof
                && !f.inner_loops.is_empty()
                && format!("{:?}", s.surface_type()) == "BSpline"
            {
                "roof"
            } else if roof && format!("{:?}", s.surface_type()) == "Cylinder"
                || !roof
                    && t.loop_half_edges(f.outer_loop).any(|h| {
                        t.half_edges[t.half_edges[h].twin.unwrap()].loop_id == Some(f.outer_loop)
                    })
            {
                "wall"
            } else {
                "other"
            };
            let err = |q: Point3| match role {
                "wall" => {
                    let (x, y) = (q.x - center.x, q.y - center.y);
                    let rho = (x / radius).hypot(y / ry);
                    x.hypot(y) * (1. - 1. / rho).abs()
                }
                "roof" => {
                    let x = q.x / 12.;
                    let y = q.y / 10.;
                    (q.z - (8. + 32. * x * (1. - x) * y * (1. - y))).abs()
                }
                _ => 0.,
            };
            for (&tri, &owner) in plan.triangles.iter().zip(&plan.triangle_faces) {
                if owner != slot as u32 {
                    continue;
                }
                count += 1;
                let [a, b, c] = tri.map(|i| local(plan.base_positions[i as usize]));
                let normal = (b - a).cross(c - a);
                if normal.norm() <= 1e-14 {
                    invalid += 1;
                }
                area += normal.norm() / 2.;
                volume += (a - center).dot(normal) / 6.;
                let m = a + ((b - a) + (c - a)) / 3.;
                axial += m.z * normal.z / 2.;
                let expected = match role {
                    "wall" => {
                        Vec3::new(
                            (m.x - center.x) / radius.powi(2),
                            (m.y - center.y) / ry.powi(2),
                            0.,
                        ) * if roof { -1. } else { 1. }
                    }
                    "roof" => Vec3::z(),
                    _ => normal,
                };
                if expected.dot(normal) < 0. {
                    flip += 1;
                }
                for p in [a, b, c] {
                    base = base.max(err(p));
                }
                for p in [m, a + (b - a) / 2., a + (c - a) / 2., b + (c - b) / 2.] {
                    worst = worst.max(err(p));
                }
            }
            println!("slot={slot} role=\"{role}\" tris={count} area={area} vol={volume} axial={axial} point={base} interior={worst} degenerate={invalid} inverted={flip}");
        }
    }
}
