//! Bind the extrusion's native wall order to the authored sketch. Either
//! traversal may be chosen by the builder. Never infer it from a radius.
use super::{Linearization, Value};
use crate::{seed::extrude::same_point, Expr, ProfileSpec, SegmentSpec};
use solidgrad_brep::BRepSolid;
use solidgrad_geom::CylinderSurface;
use solidgrad_math::Vec3;
use solidgrad_topo::Orientation;

type Point = [Value; 2];
const TOL: f64 = 1e-10;

pub(super) enum Wall {
    Line(Point, Point),
    Circle {
        start: Point,
        center: Point,
        radial: Vec3,
    },
}

pub(super) struct Profile {
    pub origin: Point,
    pub depth: Value,
    pub walls: Vec<Wall>,
}

fn ends(segment: &SegmentSpec) -> (&[Expr; 2], &[Expr; 2]) {
    match segment {
        SegmentSpec::Line { start, end } | SegmentSpec::Arc { start, end, .. } => (start, end),
    }
}

// Validate both scalar constraints on the complete authored parameter
// space once, before seeing a load. A repeated input can cancel exactly.
fn compatible(map: &Linearization, a: Point, b: Point, c: Point, u: Vec3, v: Vec3, r: f64) -> bool {
    let agrees = |p: Vec3, q: Vec3, tol: f64| {
        map.reverse(&[
            (a[0], p.x),
            (a[1], p.y),
            (b[0], -q.x),
            (b[1], -q.y),
            (c[0], q.x - p.x),
            (c[1], q.y - p.y),
        ])
        .iter()
        .all(|x| x.abs() < tol)
    };
    agrees(u, v, TOL) && agrees(Vec3::z().cross(u) / r, Vec3::z().cross(v) / r, 1e-12)
}

impl Profile {
    // Both arcs already passed the fixed-sweep and endpoint checks.
    // At a shared endpoint, equal center motion then implies equal
    // radius and phase rates. Check every input before seeing a load.
    pub(super) fn check_join(&self, map: &Linearization, ids: [usize; 2]) -> Option<()> {
        let center = |i| match self.walls.get(i)? {
            Wall::Circle { center, .. } => Some(*center),
            _ => None,
        };
        let [a, b] = ids.map(center);
        for (x, y) in a?.into_iter().zip(b?) {
            if !map
                .reverse(&[(x, 1.), (y, -1.)])
                .iter()
                .all(|v| v.abs() < TOL)
            {
                return None;
            }
        }
        Some(())
    }

    pub fn bind(
        map: &mut Linearization,
        theta: &[f64],
        s: &ProfileSpec,
        dir: &[Expr; 3],
        b: &BRepSolid,
    ) -> Option<Self> {
        let n = s.segments.len();
        let t = &b.topology;
        let literal = |xs: &[Expr; 3], values: [f64; 3]| {
            xs.iter()
                .zip(values)
                .all(|(x, v)| x.eval(&[]).ok() == Some(v))
        };
        if n < 3
            || !literal(&s.x_dir, [1., 0., 0.])
            || !literal(&s.y_dir, [0., 1., 0.])
            || t.faces.len() != n + 2
            || b.geometry.surfaces.len() != n + 2
        {
            return None;
        }
        // The normal extrusion authoring path expands depth as (x × y)*d.
        // A variable shear or a changing frame needs a different rule.
        if s.variable_shear(dir) || dir[..2].iter().any(|d| d.eval(theta).ok() != Some(0.)) {
            return None;
        }
        let depth = map.expr(&dir[2], theta)?;
        if depth.value.abs() <= TOL {
            return None;
        }
        let axis = Vec3::z() * depth.value.signum();
        let origin = [
            map.expr(&s.origin[0], theta)?,
            map.expr(&s.origin[1], theta)?,
        ];
        let z = map.expr(&s.origin[2], theta)?.value;
        let point = |p: Point| {
            Vec3::new(
                origin[0].value + p[0].value,
                origin[1].value + p[1].value,
                z,
            )
        };
        let mut bind = |p: &[Expr; 2]| Some([map.expr(&p[0], theta)?, map.expr(&p[1], theta)?]);
        let mut corners = Vec::with_capacity(n);
        for (i, seg) in s.segments.iter().enumerate() {
            let (a, b) = ends(seg);
            if !same_point(b, ends(&s.segments[(i + 1) % n]).0) {
                return None;
            }
            let center = match seg {
                SegmentSpec::Line { .. } => None,
                SegmentSpec::Arc { center, ccw, .. } => Some((bind(center)?, *ccw)),
            };
            corners.push((bind(a)?, center));
        }
        let walk = |reverse: bool| {
            let mut walls = Vec::with_capacity(n);
            for (i, f) in t.faces.values().take(n).enumerate() {
                let j = if reverse { n - 1 - i } else { i };
                let (mut a, c) = corners[j];
                let mut end = corners[(j + 1) % n].0;
                if reverse {
                    std::mem::swap(&mut a, &mut end);
                }
                let ring = t.loop_vertices(f.outer_loop);
                let m = f.sketch_arc_steps.unwrap_or(1);
                let (u, v) = (point(a), point(end));
                let dz = Vec3::z() * depth.value;
                if f.surface_index != i
                    || f.orientation != Orientation::Forward
                    || ring.len() != 2 * (m + 1)
                    || ![0, m, m + 1, 2 * m + 1]
                        .into_iter()
                        .zip([u, v, v + dz, u + dz])
                        .all(|(k, q)| (t.vertices[ring[k]].point.coords() - q).norm() < TOL)
                {
                    return None;
                }
                walls.push(match c {
                    None if f.sketch_arc_steps.is_none() => Wall::Line(a, end),
                    Some((c, ccw)) if m >= 2 && (ccw ^ reverse ^ (depth.value < 0.)) => {
                        let cyl = b.geometry.surfaces[i]
                            .as_any()
                            .downcast_ref::<CylinderSurface>()?;
                        let center = point(c);
                        let r = cyl.radius;
                        let radial = |q: Vec3| ((q.norm() - r).abs() < TOL).then(|| q.normalize());
                        let x = radial(u - center)?;
                        let y = radial(v - center)?;
                        if (cyl.center.coords() - center).norm() >= TOL
                            || (*cyl.axis.as_ref() - axis).norm() >= TOL
                            || (*cyl.ref_dir.as_ref() - x).norm() >= TOL
                            || !compatible(map, a, end, c, x, y, r)
                        {
                            return None;
                        }
                        Wall::Circle {
                            start: a,
                            center: c,
                            radial: x,
                        }
                    }
                    _ => return None,
                });
            }
            Some(walls)
        };
        let walls = match (walk(false), walk(true)) {
            (Some(w), None) | (None, Some(w)) => w,
            _ => return None,
        };
        Some(Self {
            origin,
            depth,
            walls,
        })
    }
}
