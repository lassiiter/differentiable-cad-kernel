//! Two circular rails bounded by the intersections of neighboring tori.
//! The endpoints change longitude with the tube angle. Constant-u columns
//! would leave a gap along every shared trim.
use super::*;
use solidgrad_geom::{RimIntersection, TorusSurface};

pub(super) fn grid(
    topo: &Topology,
    geom: &GeometryStore,
    id: FaceId,
    n_v: usize,
    reversed: bool,
    precise: Option<&mut Vec<Point3>>,
) -> Option<TriangleMesh> {
    let face = &topo.faces[id];
    let torus = |f: FaceId| {
        geom.surfaces[topo.faces[f].surface_index]
            .as_any()
            .downcast_ref::<TorusSurface>()
    };
    let a = torus(id)?;
    let count = topo.loop_len(face.outer_loop);
    if count < 6 || count % 2 != 0 || !face.inner_loops.is_empty() {
        return None;
    }
    let n = count / 2;
    let he: Vec<_> = topo.loop_half_edges(face.outer_loop).collect();
    let pt = |i: usize| topo.vertices[topo.half_edges[he[i]].origin].point;
    let seam = |i: usize| {
        let other = topo.half_edges[he[i]].twin?;
        let b = torus(topo.loops[topo.half_edges[other].loop_id?].face?)?;
        RimIntersection::between(a, b, pt(i), pt((i + 1) % count))
    };
    let (left, from_cap) = seam(count - 1)?;
    let (right, other) = seam(n - 1)?;
    if from_cap == other {
        return None;
    }
    // The last half-edge goes from the second rail back to the first.
    let mut rows = Vec::with_capacity(n_v + 1);
    for j in 0..=n_v {
        let f = if from_cap { j } else { n_v - j } as f64 / n_v as f64;
        let l = left.sample(f).0;
        let r = right.sample(f).0;
        let u = torus_uv(a, &l).0;
        let span = (torus_uv(a, &r).0 - u + PI).rem_euclid(2. * PI) - PI;
        rows.push((l, r, u, span, f * PI * 0.5));
    }
    let mut mesh = TriangleMesh::new();
    let mut points = Vec::with_capacity(n * (n_v + 1));
    for i in 0..n {
        for (j, &(l, r, u, span, v)) in rows.iter().enumerate() {
            let uv = Point2::new(u + span * i as f64 / (n - 1) as f64, v);
            let candidate = a.evaluate(uv);
            let point = if j == 0 || j == n_v {
                let anchor = pt(if j == 0 { i } else { count - 1 - i });
                // Require the equal-angle rails made by the rim builder.
                let tol = (16.0 * f64::EPSILON * a.center.coords().norm())
                    .min(1e-5)
                    .max(1e-7);
                if (anchor - candidate).norm() > tol {
                    return None;
                }
                anchor
            } else if i == 0 {
                l
            } else if i + 1 == n {
                r
            } else {
                candidate
            };
            points.push(point);
            let mut normal = *a.normal(uv);
            if reversed {
                normal = -normal;
            }
            mesh.vertices
                .extend([point.x as f32, point.y as f32, point.z as f32]);
            mesh.normals
                .extend([normal.x as f32, normal.y as f32, normal.z as f32]);
        }
    }
    let out = torus_grid_indices(a, mesh, &points, n, n_v, reversed);
    if out.is_some() {
        if let Some(output) = precise {
            output.extend(points);
        }
    }
    out
}

/// A torus bounded by two transverse intersections. The material fraction
/// is measured on each horizontal circle, whose two endpoints depend on v.
pub(super) struct Trim<'a> {
    faces: [u32; 3],
    branches: [i8; 2],
    surfaces: [&'a TorusSurface; 3],
}

impl<'a> Trim<'a> {
    pub(super) fn capture(
        b: &'a BRepSolid,
        ci: &frozen::CanonicalIndex,
        face: usize,
    ) -> Option<Self> {
        let t = &b.topology;
        let id = ci.faces[face];
        let torus = |f: FaceId| {
            b.geometry.surfaces[t.faces[f].surface_index]
                .as_any()
                .downcast_ref::<TorusSurface>()
        };
        let a = torus(id)?;
        let ring = t.faces[id].outer_loop;
        let count = t.loop_len(ring);
        if count < 6 || count % 2 != 0 {
            return None;
        }
        let side = |k: usize| {
            let he = t.loop_half_edges(ring).nth(k)?;
            let edge = &t.half_edges[he];
            let other = t.loops[t.half_edges[edge.twin?].loop_id?].face?;
            let b = torus(other)?;
            let p = t.vertices[edge.origin].point;
            let q = t.vertices[t.half_edge_dest(he)].point;
            let (_, reverse) = RimIntersection::between(a, b, p, q)?;
            let wall = if reverse { q } else { p };
            let sign = a
                .axis
                .as_ref()
                .cross(b.center - a.center)
                .dot(wall - a.center)
                .signum() as i8;
            Some((ci.faces.iter().position(|&f| f == other)? as u32, b, sign))
        };
        let (i, b, left) = side(count - 1)?;
        let (j, c, right) = side(count / 2 - 1)?;
        Some(Self {
            faces: [face as u32, i, j],
            surfaces: [a, b, c],
            branches: [left, right],
        })
    }

    pub(super) fn sample(&self, uv: Point2) -> Option<frozen::TangentBand> {
        let [a, b, c] = self.surfaces;
        let angle = |other, sign| {
            let d = ray(a, other, uv.y, sign)?;
            Some(d.dot(a.y_dir()).atan2(d.dot(*a.ref_dir.as_ref())))
        };
        let start = angle(b, self.branches[0])?;
        let end = angle(c, self.branches[1])?;
        let delta = |d: f64| d.sin().atan2(d.cos());
        let sweep = delta(end - start);
        let fraction = delta(uv.x - start) / sweep;
        if !(-1e-8..=1. + 1e-8).contains(&fraction) {
            return None;
        }
        Some(frozen::TangentBand {
            faces: self.faces,
            branches: self.branches,
            uv,
            fraction,
            sweep,
        })
    }
}

pub(super) fn ray(a: &TorusSurface, b: &TorusSurface, v: f64, sign: i8) -> Option<Vec3> {
    let delta = b.center - a.center;
    let d = delta.norm();
    let u = a.major_radius + a.minor_radius * v.cos();
    let w = b.major_radius + b.minor_radius * v.cos();
    let tol = (16.0 * f64::EPSILON * a.center.coords().norm().max(b.center.coords().norm()))
        .min(1e-5)
        .max(1e-8);
    if d < 1e-8
        || u <= 0.
        || w <= 0.
        || (a.minor_radius - b.minor_radius).abs() > 1e-8
        || (*a.axis.as_ref() - *b.axis.as_ref()).norm() > 1e-9
        || a.axis.as_ref().dot(delta).abs() > tol
    {
        return None;
    }
    let c = (d * d + (u - w) * (u + w)) / (2. * d * u);
    if c.abs() >= 1. {
        return None;
    }
    let x = delta / d;
    Some(x * c + a.axis.as_ref().cross(x) * (f64::from(sign) * (1. - c * c).sqrt()))
}
