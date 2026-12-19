//! Trim of two perpendicular cylinders with the smaller fully inside
//! the larger in transverse projection. Each sign gives a separate ring.
//! Use the topology to identify a monotone interval on ONE ring, then
//! approximate its analytic parametrization, never the chord polyline.

use crate::error::StepError;
use std::f64::consts::{FRAC_PI_2, PI, TAU};
use vcad_kernel_geom::CylinderSurface;
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_nurbs::{NurbsCurve, WeightedPoint};
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::FaceId;

pub(super) struct Ring<'a> {
    stock: &'a CylinderSurface,
    drill: &'a CylinderSurface,
    x: Vec3,
    y: Vec3,
    z: Vec3,
    center: Point3,
    offset: f64,
}

pub(super) fn intersection(solid: &BRepSolid, (a, b): (FaceId, FaceId)) -> Option<Ring<'_>> {
    let cylinder = |id: FaceId| {
        solid.geometry.surfaces[solid.topology.faces[id].surface_index]
            .as_any()
            .downcast_ref::<CylinderSurface>()
    };
    let (a, b) = (cylinder(a)?, cylinder(b)?);
    let (stock, drill) = if a.radius > b.radius { (a, b) } else { (b, a) };
    let x = *drill.axis.as_ref();
    let z = *stock.axis.as_ref();
    if x.dot(z).abs() > 1e-6 || drill.radius <= 0. {
        return None;
    }
    let y = z.cross(x);
    let d = drill.center - stock.center;
    let offset = d.dot(y);
    if offset.abs() + drill.radius > stock.radius * (1. - 1e-9) {
        return None;
    }
    Some(Ring {
        stock,
        drill,
        x,
        y,
        z,
        center: stock.center + d.dot(z) * z,
        offset,
    })
}

fn invalid() -> StepError {
    StepError::InvalidGeometry(
        "cannot verify transverse cylinder trim against both supports".into(),
    )
}

// For quintic Bezier p, the squared radial distance is degree ten.
// Bound it throughout the span using the convex hull of its Bernstein
// coefficients. |rho^2 - R^2| <= R*tol implies |rho - R| <= tol.
fn on_cylinder(points: &[Point3; 6], cylinder: &CylinderSurface) -> bool {
    const B5: [f64; 6] = [1., 5., 10., 10., 5., 1.];
    const B10: [f64; 11] = [1., 10., 45., 120., 210., 252., 210., 120., 45., 10., 1.];
    let axis = *cylinder.axis.as_ref();
    let v = points.map(|p| {
        let d = p - cylinder.center;
        d - d.dot(axis) * axis
    });
    let r = cylinder.radius;
    let mut error = [0.; 11];
    for i in 0..6 {
        for j in 0..6 {
            error[i + j] += B5[i] * B5[j] * (v[i].dot(v[j]) - r * r);
        }
    }
    error.iter().zip(B10).all(|(e, b)| e.abs() <= b * r * 1e-9)
}

impl Ring<'_> {
    fn jet(&self, theta: f64, sign: f64) -> (Point3, Vec3, Vec3) {
        let (s, c) = theta.sin_cos();
        let r = self.drill.radius;
        let big = self.stock.radius;
        let (y, dy, ddy) = (self.offset + r * s, r * c, -r * s);
        let x = sign * ((big - y) * (big + y)).sqrt();
        let dx = -y * dy / x;
        let ddx = -(dy * dy + y * ddy + dx * dx) / x;
        (
            self.center + x * self.x + y * self.y + r * c * self.z,
            dx * self.x + dy * self.y - r * s * self.z,
            ddx * self.x + ddy * self.y - r * c * self.z,
        )
    }

    pub(super) fn curve(&self, points: &[Point3]) -> Result<NurbsCurve, StepError> {
        // SSI also admits nearly perpendicular axes. The closed form
        // requires orthogonality, so never export those as chords.
        if self.x.dot(self.z).abs() > 1e-12 {
            return Err(invalid());
        }
        let sign = (points[0] - self.center).dot(self.x).signum();
        let angle = |p: Point3| {
            let d = p - self.drill.center;
            d.dot(self.y).atan2(d.dot(self.z))
        };
        let start = angle(points[0]);
        let mut sweep = 0.;
        for &p in points {
            let t = angle(p);
            if (self.jet(t, sign).0 - p).norm() > 1e-8 {
                return Err(invalid());
            }
        }
        for pair in points.windows(2) {
            let delta = (angle(pair[1]) - angle(pair[0]) + PI).rem_euclid(TAU) - PI;
            if delta.abs() > FRAC_PI_2 || delta.abs() < 1e-12 || delta * sweep < 0. {
                return Err(invalid());
            }
            sweep += delta;
        }
        if sweep.abs() > TAU + 1e-10 {
            return Err(invalid());
        }

        approximate(
            points[0],
            *points.last().unwrap(),
            sweep,
            |u| self.jet(start + u, sign),
            |span| {
                on_cylinder(span, self.stock)
                    && on_cylinder(span, self.drill)
                    && span
                        .iter()
                        .all(|p| (*p - self.center).dot(self.x) * sign > 0.)
            },
        )
    }
}

// split_cylindrical_face_by_patch connects each extremum of the
// intersection to an existing rim vertex. These are straight segments
// in unrolled (u,v), generally helices in 3D. Leave generators alone.
pub(super) fn partition(
    solid: &BRepSolid,
    (a, b): (FaceId, FaceId),
    p: Point3,
    q: Point3,
) -> Result<Option<NurbsCurve>, StepError> {
    let idx = solid.topology.faces[a].surface_index;
    if a == b || idx != solid.topology.faces[b].surface_index {
        return Ok(None);
    }
    let Some(cyl) = solid.geometry.surfaces[idx]
        .as_any()
        .downcast_ref::<CylinderSurface>()
    else {
        return Ok(None);
    };
    let z = *cyl.axis.as_ref();
    let radial = |pt: Point3| {
        let d = pt - cyl.center;
        d - d.dot(z) * z
    };
    let x = radial(p);
    let y = z.cross(x);
    let end = radial(q);
    let angle = end.dot(y).atan2(end.dot(x));
    let rise = (q - p).dot(z);
    if (x - end).norm() < 1e-10 || rise.abs() < 1e-10 {
        return Ok(None);
    }
    let jet = |t: f64| {
        let (s, c) = (angle * t).sin_cos();
        let v = x * c + y * s;
        (
            p + (v - x) + z * (rise * t),
            (y * c - x * s) * angle + z * rise,
            v * (-angle * angle),
        )
    };
    approximate(p, q, 1., jet, |span| on_cylinder(span, cyl)).map(Some)
}

fn approximate(
    first: Point3,
    last: Point3,
    sweep: f64,
    jet: impl Fn(f64) -> (Point3, Vec3, Vec3),
    accept: impl Fn(&[Point3; 6]) -> bool,
) -> Result<NurbsCurve, StepError> {
    // Each span matches position and two derivatives at both ends.
    // Dyadic subdivision keeps matching derivatives in knot space.
    let mut poles = vec![WeightedPoint::unweighted(first)];
    let mut knots = vec![0.; 6];
    let mut stack = vec![(0., 1.)];
    while let Some((lo, hi)) = stack.pop() {
        let h = (hi - lo) * sweep;
        let (mut a, da, dda) = jet(lo * sweep);
        let (mut b, db, ddb) = jet(hi * sweep);
        if lo == 0. {
            a = first;
        }
        if hi == 1. {
            b = last;
        }
        let span = [
            a,
            a + da * (h / 5.),
            a + da * (2. * h / 5.) + dda * (h * h / 20.),
            b - db * (2. * h / 5.) + ddb * (h * h / 20.),
            b - db * (h / 5.),
            b,
        ];
        if accept(&span) {
            poles.extend(span[1..].iter().copied().map(WeightedPoint::unweighted));
            knots.extend([hi; 5]);
        } else {
            if hi - lo <= 1. / 1048576. || poles.len() > 20480 {
                return Err(invalid());
            }
            let mid = (lo + hi) / 2.;
            stack.extend([(mid, hi), (lo, mid)]);
        }
    }
    knots.push(1.);
    Ok(NurbsCurve::new(poles, knots, 5))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn stock_partition_preserves_axial_generators() {
        let mut solid = vcad_kernel_primitives::make_cube(1., 1., 1.);
        let mut faces = solid.topology.faces.keys();
        let (a, b) = (faces.next().unwrap(), faces.next().unwrap());
        let idx = solid.topology.faces[a].surface_index;
        solid.topology.faces[b].surface_index = idx;
        solid.geometry.surfaces[idx] =
            Box::new(CylinderSurface::with_axis(Point3::origin(), Vec3::z(), 5.));
        let p = Point3::new(5., 0., 0.);
        let q = Point3::new(5., 0., 8.);
        assert!(partition(&solid, (a, b), p, q).unwrap().is_none());
        let angled = Point3::new(3., 4., 8.);
        assert!(partition(&solid, (a, b), p, angled).unwrap().is_some());
    }

    #[test]
    fn both_branches_follow_both_cylinders_through_wrap_and_reverse() {
        let mut solid = vcad_kernel_primitives::make_cube(1., 1., 1.);
        let mut faces = solid.topology.faces.keys();
        let (a, b) = (faces.next().unwrap(), faces.next().unwrap());
        let origin = Point3::new(-11., 5., -3.);
        let offset = 3.4999;
        let drill = origin + Vec3::new(8., -7., offset);
        solid.geometry.surfaces[solid.topology.faces[a].surface_index] =
            Box::new(CylinderSurface::with_axis(origin, Vec3::x(), 5.));
        solid.geometry.surfaces[solid.topology.faces[b].surface_index] =
            Box::new(CylinderSurface::with_axis(drill, Vec3::y(), 1.5));
        for sign in [-1., 1.] {
            let point = |t: f64| {
                let lateral = offset + 1.5 * t.sin();
                origin
                    + Vec3::new(
                        8. + 1.5 * t.cos(),
                        sign * (25. - lateral * lateral).sqrt(),
                        lateral,
                    )
            };
            for (pair, start, step) in [((a, b), 0.5, 0.25), ((b, a), 4., -0.25)] {
                let ring = intersection(&solid, pair).unwrap();
                let mut pts: Vec<_> = (0..=14).map(|i| point(start + step * i as f64)).collect();
                let curve = ring.curve(&pts).unwrap();
                for i in 0..=4096 {
                    let t = i as f64 / 4096.;
                    assert!((curve.eval(t) - point(start + 14. * step * t)).norm() < 1e-7);
                }
                pts.swap(1, 2);
                assert!(ring.curve(&pts).is_err());
                pts.swap(1, 2);
                pts[5].y = 2. * origin.y - pts[5].y;
                assert!(ring.curve(&pts).is_err());
                pts[5] = point(start + 5. * step) + Vec3::new(0., 1e-4, 0.);
                assert!(ring.curve(&pts).is_err());
            }
        }
    }
}
