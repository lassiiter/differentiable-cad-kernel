//! A regular single-loop intersection of two nonparallel cylinders.

use crate::CylinderSurface;
use vcad_kernel_math::{Point3, Vec3};

/// The common normal points from the first axis toward the second.
/// Each signed half-chord changes sign smoothly at its own two roots.
#[derive(Debug, Clone, Copy)]
pub struct CrossingLoop {
    origin: Point3,
    x: Vec3,
    y: Vec3,
    z: Vec3,
    project_x: Vec3,
    project_y: Vec3,
    a: f64,
    b: f64,
    width: f64,
}

impl CrossingLoop {
    /// Excludes disjoint walls, both tangencies, and two-ring crossings.
    /// The caller is responsible for certifying finite trims.
    pub fn new(first: &CylinderSurface, second: &CylinderSurface) -> Option<Self> {
        let x = *first.axis.as_ref();
        let y = *second.axis.as_ref();
        let delta = second.center - first.center;
        let a = first.radius;
        let b = second.radius;
        let scale = a + b + delta.norm();
        let cross = x.cross(y);
        let sine = cross.norm();
        if !(sine > 1e-4 && a > 0. && b > 0.) {
            return None;
        }
        // Coordinates are signed distances to the opposite axis in
        // each section. The inverse map follows the axes themselves,
        // scaled by the reciprocal of the sine of their included angle.
        let normal = cross / sine;
        let project_x = y.cross(normal);
        let project_y = normal.cross(x);
        let x = x / sine;
        let y = y / sine;
        let d = delta.dot(normal);
        let margin = 1e-8 * (a + b) + 128. * f64::EPSILON * scale / sine;
        if !(d.abs() > (a - b).abs() + margin && d.abs() < a + b - margin) {
            return None;
        }
        let z = normal * d.signum();
        let origin = first.center + x * delta.dot(project_x) + z * (d.abs() - b);
        Some(Self {
            origin,
            project_x,
            project_y,
            x,
            y,
            z,
            a,
            b,
            width: a + b - d.abs(),
        })
    }

    /// Recover the phase from a known point on this curve.
    pub fn angle(&self, p: Point3) -> f64 {
        let delta = p - self.origin;
        let h = delta.dot(self.z);
        let s = delta.dot(self.project_x) / (2. * self.b - h).sqrt();
        let c = delta.dot(self.project_y) / (2. * self.a - (self.width - h)).sqrt();
        s.atan2(c)
    }

    /// Position, tangent and second angular derivative. With h = w sin²(t)
    /// measured above the lower end of the vertical overlap, the squared
    /// half-chords are h(2b−h) and (w−h)(2a−w+h). Remove both square-root
    /// endpoint singularities by taking signed factors sin(t), cos(t).
    pub fn jet(&self, t: f64) -> (Point3, Vec3, Vec3) {
        let (s, c) = t.sin_cos();
        let w = self.width;
        let chord = |r: f64, u: f64, du: f64| {
            let f = 2. * r - w * u * u;
            let k = (w * f).sqrt();
            let first = k * (2. * r - 2. * w * u * u) / f;
            let second = k * w * u * (2. * w * u * u - 6. * r) / (f * f);
            (k * u, first * du, second * du * du - first * u)
        };
        let (x, dx, ddx) = chord(self.b, s, c);
        let (y, dy, ddy) = chord(self.a, c, -s);
        let vector = |u: f64, v: f64, h: f64| self.x * u + self.y * v + self.z * h;
        (
            self.origin + vector(x, y, w * s * s),
            vector(dx, dy, 2. * w * s * c),
            vector(ddx, ddy, 2. * w * (c * c - s * s)),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn signed_chords_survive_the_turns() {
        let a = CylinderSurface::with_axis(Point3::new(-7., 0.4, 0.), Vec3::x(), 1.25);
        let mut b = CylinderSurface::with_axis(Point3::new(0.1, -5., 0.), -Vec3::y(), 1.);
        assert!(CrossingLoop::new(&a, &a).is_none());
        for d in [0., 0.24, 0.25, 2.25, 3.] {
            b.center.z = d;
            assert!(CrossingLoop::new(&a, &b).is_none());
        }
        for radians in [0.65_f64, -std::f64::consts::FRAC_PI_2, 2.2] {
            let mut b = CylinderSurface::with_axis(
                b.center,
                Vec3::new(radians.cos(), radians.sin(), 0.),
                1.,
            );
            for d in [-1., 0.251, 1., 2.249] {
                b.center.z = d;
                for (u, v) in [(&a, &b), (&b, &a)] {
                    let path = CrossingLoop::new(u, v).unwrap();
                    for i in 0..128 {
                        let t = std::f64::consts::TAU * i as f64 / 128.;
                        let (p, dp, ddp) = path.jet(t);
                        assert!((path.jet(path.angle(p)).0 - p).norm() < 1e-12);
                        assert!(dp.norm() > 1e-3);
                        for c in [u, v] {
                            let n = *c.axis.as_ref();
                            let radial = n.cross(p - c.center);
                            assert!((radial.norm() - c.radius).abs() < 1e-12);
                            assert!(radial.dot(n.cross(dp)).abs() < 1e-11);
                            assert!(
                                (radial.dot(n.cross(ddp)) + n.cross(dp).norm_squared()).abs()
                                    < 1e-10
                            );
                        }
                    }
                }
            }
        }
    }
}
