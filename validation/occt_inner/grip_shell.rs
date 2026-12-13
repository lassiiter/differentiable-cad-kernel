//! Replace two buried ends of a polygonal extrusion by conic trims.
//! Standalone shell experiment, no production Boolean dispatch.
use std::collections::HashMap;
use std::path::PathBuf;
use vcad_kernel::vcad_kernel_geom::{ConeSurface, Plane};
use vcad_kernel::vcad_kernel_math::{Point2, Point3, Vec3};
use vcad_kernel::vcad_kernel_primitives::BRepSolid;
use vcad_kernel::vcad_kernel_sketch::{revolve, SketchProfile, SketchSegment};
use vcad_kernel::vcad_kernel_step::write_step_to_buffer_checked;
use vcad_kernel::vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    TessellationParams,
};
use vcad_kernel::vcad_kernel_topo::{Orientation, VertexId};

fn part(a: f64, b: f64, h: f64, profile: &[Point2]) -> BRepSolid {
    let meridian = [
        (0., 0.),
        (a, 0.),
        (b, h),
        (b - 3., h),
        (a - 3., 4.),
        (0., 4.),
    ]
    .map(|(x, z)| Point2::new(x, z));
    let section = SketchProfile::new(
        Point3::origin(),
        -Vec3::x(),
        Vec3::z(),
        meridian
            .iter()
            .zip(meridian.iter().cycle().skip(1))
            .map(|(&start, &end)| SketchSegment::Line { start, end })
            .collect(),
    )
    .unwrap();
    let mut body = revolve(&section, Point3::origin(), Vec3::z(), std::f64::consts::TAU).unwrap();
    let t = &mut body.topology;
    let g = &mut body.geometry;
    let wall = t
        .faces
        .iter()
        .find(|(_, f)| {
            f.orientation == Orientation::Forward
                && g.surfaces[f.surface_index].as_any().is::<ConeSurface>()
        })
        .unwrap()
        .0;
    let r = |z: f64| a + (b - a) * z / h;
    let on_wall = |y: f64, z: f64| Point3::new((r(z) * r(z) - y * y).sqrt(), y, z);
    let n = profile.len();
    let deep: Vec<_> = profile.iter().map(|p| p.x < r(p.y)).collect();
    let mut ends = Vec::new();
    let mut links = Vec::new();
    let mut tracks = Vec::new();
    for i in 0..n {
        let p = profile[i];
        let pt = |y: f64| {
            if deep[i] {
                on_wall(y, p.y)
            } else {
                Point3::new(p.x, y, p.y)
            }
        };
        let pair = [-5., 5.].map(|y| t.add_vertex(pt(y)));
        ends.push(pair);
        let mut edge = vec![pair[0]];
        if deep[i] {
            for j in 1..64 {
                let s = j as f64 / 64.;
                let v = t.add_vertex(pt(-5. + 10. * s));
                edge.push(v);
                tracks.push((v, [n, n + 1], s));
            }
        }
        edge.push(pair[1]);
        links.push(edge);
    }
    let mut patches = Vec::new();
    let mut large = [Vec::new(), Vec::new()];
    for i in 0..n {
        let j = (i + 1) % n;
        let p = profile[i];
        let q = profile[j];
        for side in 0..2 {
            large[side].push(ends[i][side]);
        }
        if deep[i] && deep[j] {
            for (side, y) in [-5., 5.].into_iter().enumerate() {
                for k in 1..16 {
                    let s = k as f64 / 16.;
                    let v = t.add_vertex(on_wall(y, p.y + (q.y - p.y) * s));
                    large[side].push(v);
                    tracks.push((v, [(i + n - 1) % n, j], s));
                }
            }
            continue;
        }
        if deep[i] || deep[j] {
            assert!((p.y - q.y).abs() < 1e-10);
        }
        let path = links[i]
            .iter()
            .chain(links[j].iter().rev())
            .copied()
            .collect();
        let d = Vec3::new(q.x - p.x, 0., q.y - p.y);
        let plane =
            Plane::from_normal(t.vertices[ends[i][0]].point, Vec3::y().cross(d).normalize());
        patches.push((i, path, plane));
    }
    for (side, mut path) in large.into_iter().enumerate() {
        let sign = if side == 0 {
            -1.
        } else {
            path.reverse();
            1.
        };
        let normal = Vec3::y() * sign;
        patches.push((
            n + side,
            path,
            Plane::from_normal(Point3::origin() + normal * 5., normal),
        ));
    }
    let mut edges = HashMap::new();
    let mut faces = HashMap::new();
    for (i, path, plane) in patches {
        let mut hes = Vec::new();
        for (&a, &b) in path.iter().zip(path.iter().cycle().skip(1)) {
            let e = t.add_half_edge(a);
            if let Some(mate) = edges.remove(&(b, a)) {
                t.add_edge(e, mate);
            } else {
                assert!(edges.insert((a, b), e).is_none());
            }
            hes.push(e);
        }
        let l = t.add_loop(&hes);
        let f = t.add_face(l, g.add_surface(Box::new(plane)), Orientation::Forward);
        t.shells.values_mut().next().unwrap().faces.push(f);
        faces.insert(i, f);
    }
    let mut next: HashMap<VertexId, _> =
        edges.into_iter().map(|((a, b), he)| (b, (a, he))).collect();
    while let Some(&start) = next.keys().min() {
        let mut v = start;
        let mut path = Vec::new();
        loop {
            let (u, he) = next.remove(&v).unwrap();
            path.push(t.add_half_edge(v));
            t.add_edge(*path.last().unwrap(), he);
            v = u;
            if v == start {
                break;
            }
        }
        let l = t.add_loop(&path);
        t.add_inner_loop(wall, l);
    }
    // Adding a loop invalidates existing trim station metadata.
    for (v, pair, s) in tracks {
        t.trim_stations.insert(v, (pair.map(|i| faces[&i]), s));
    }
    assert_eq!(t.faces[wall].inner_loops.len(), 2);
    body
}

fn main() {
    let dir = PathBuf::from(std::env::args().nth(1).unwrap());
    for (i, line) in std::fs::read_to_string(dir.join("inputs.txt"))
        .unwrap()
        .lines()
        .enumerate()
    {
        let v: Vec<f64> = line
            .split_whitespace()
            .map(|q| q.parse().unwrap())
            .collect();
        let pts: Vec<_> = v[3..]
            .chunks_exact(2)
            .map(|p| Point2::new(p[0], p[1]))
            .collect();
        let s = part(v[0], v[1], v[2], &pts);
        print!("{i} ");
        match write_step_to_buffer_checked(&s) {
            Ok(data) => {
                std::fs::write(dir.join(format!("{i}.step")), data).unwrap();
                print!("written ");
            }
            Err(e) => print!("refused {e:?} "),
        }
        let params = TessellationParams::from_segments(192);
        match capture_plan(&s, &params).and_then(|q| evaluate_plan(&s, &q)) {
            Ok(m) => println!(
                "mesh {} {} {} {}",
                m.positions.len(),
                m.triangles.len(),
                m.open_edge_count(),
                m.volume()
            ),
            Err(e) => println!("failed {e:?}"),
        }
    }
}
