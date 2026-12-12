//! Exercise the native rim selection without invoking the whole-body fillet.
use std::io::{BufWriter, Write};
use std::path::Path;
use vcad_kernel::vcad_kernel_math::{Point2, Point3, Vec3};
use vcad_kernel::vcad_kernel_sketch::{SketchProfile, SketchSegment};
use vcad_kernel::vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    TessellationParams,
};
use vcad_kernel::Solid;
use vcad_kernel::{collect_fillet_target_edges, vcad_kernel_fillet::fillet_edges_detailed};

fn porkchop_segments() -> Vec<SketchSegment> {
    // The original six centers missed the perpendicular bisectors.
    // Project only in this fixture, preserving every endpoint.
    let points = [
        (45., 0.),
        (20., 40.),
        (-30., 35.),
        (-50., 5.),
        (-35., -25.),
        (10., -30.),
    ];
    let centers = [
        (10., 15.),
        (-5., 25.),
        (-25., 15.),
        (-30., -5.),
        (-10., -10.),
        (20., -10.),
    ];
    centers
        .into_iter()
        .enumerate()
        .map(|(i, (x, y))| {
            let point = |j: usize| Point2::new(points[j].0, points[j].1);
            let start = point(i);
            let end = point((i + 1) % points.len());
            let d = end - start;
            let c = Point2::new(x, y);
            let center = c + d * ((start + d * 0.5 - c).dot(d) / d.dot(d));
            SketchSegment::Arc {
                start,
                end,
                center,
                ccw: true,
            }
        })
        .collect()
}

pub fn build([h, r, angle]: [f64; 3]) -> Solid {
    let profile =
        SketchProfile::new(Point3::origin(), Vec3::x(), Vec3::y(), porkchop_segments()).unwrap();
    let stock = Solid::extrude(profile, Vec3::z() * h)
        .unwrap()
        .rotate(angle, 0., 0.);
    let b = stock.as_brep().unwrap();
    let edges = collect_fillet_target_edges(b);
    let (body, status) = fillet_edges_detailed(b, &edges, r);
    assert_eq!(edges.len(), status.len());
    assert!(
        status.iter().all(|s| s.is_success()),
        "{:?}",
        status.first()
    );
    Solid::from_brep(body)
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let dir = Path::new(&args[1]);
    std::fs::create_dir_all(dir).unwrap();
    let n = args[2].parse::<u32>().unwrap();
    let x = [3, 4, 5].map(|i| args[i].parse::<f64>().unwrap());
    let p = build(x);
    p.to_step(dir.join("rim.step")).unwrap();
    let m = p.to_mesh(n);
    println!(
        "{} {} {} {}",
        m.num_vertices(),
        m.num_triangles(),
        m.boundary_edges().len(),
        m.non_manifold_edges().len()
    );
    let params = TessellationParams::from_segments(n);
    let plan = capture_plan(p.as_brep().unwrap(), &params).unwrap();
    let mut buf = BufWriter::new(std::fs::File::create(dir.join("rim.bin")).unwrap());
    for n in [plan.base_positions.len(), plan.triangles.len()] {
        buf.write_all(&(n as u64).to_le_bytes()).unwrap();
    }
    for t in &plan.triangles {
        for j in t {
            buf.write_all(&j.to_le_bytes()).unwrap();
        }
    }
    let mut points = |v: &[Point3]| {
        for p in v {
            for q in [p.x, p.y, p.z] {
                buf.write_all(&q.to_le_bytes()).unwrap();
            }
        }
    };
    points(&plan.base_positions);
    let same = evaluate_plan(p.as_brep().unwrap(), &plan).unwrap();
    points(&same.positions);
    if args.len() > 6 {
        for &step in &[1e-5, 5e-6] {
            for i in 0..3 {
                for sign in [-1., 1.] {
                    let mut y = x;
                    y[i] += sign * step;
                    let moved = build(y);
                    let b = moved.as_brep().unwrap();
                    let fresh = capture_plan(b, &params).unwrap();
                    assert_eq!(fresh.base_positions.len(), plan.base_positions.len());
                    assert_eq!(fresh.triangles.len(), plan.triangles.len());
                    println!(
                        "{} {} {} {}",
                        step,
                        i,
                        sign,
                        fresh.triangles == plan.triangles
                    );
                    let mut faces = BufWriter::new(
                        std::fs::File::create(dir.join(format!("{step}_{i}_{sign}.tri"))).unwrap(),
                    );
                    for t in &fresh.triangles {
                        for j in t {
                            faces.write_all(&j.to_le_bytes()).unwrap();
                        }
                    }
                    let frozen = evaluate_plan(b, &plan).unwrap();
                    points(&fresh.base_positions);
                    points(&frozen.positions);
                }
            }
        }
    }
}
