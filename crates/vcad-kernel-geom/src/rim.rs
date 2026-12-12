use super::TorusSurface;
use std::f64::consts::FRAC_PI_2;
use vcad_kernel_math::{Point3, Vec3};

/// Intersection of two quarter-round rims with the same tube radius
/// and parallel axes. A transverse section cuts the rims in two circles.
/// Only the branch through the supplied wall junction is used.
pub struct RimIntersection {
    center: Point3,
    axis: Vec3,
    along: Vec3,
    across: Vec3,
    major: f64,
    minor: f64,
    x0: f64,
    rate: f64,
}

impl RimIntersection {
    /// Construct the branch from its endpoint on the cylindrical walls.
    /// The two centers must be in the same plane. Both section radii
    /// increase by the same amount between the cap and the wall, so
    /// strict intersection at the cap proves it for the full interval.
    pub fn new(a: &TorusSurface, b: &TorusSurface, wall: Point3) -> Option<Self> {
        let axis = *a.axis.as_ref();
        let delta = b.center - a.center;
        let d = delta.norm();
        let (u, v, r) = (a.major_radius, b.major_radius, a.minor_radius);
        if r <= 1e-7
            || u <= 0.
            || v <= 0.
            || (r - b.minor_radius).abs() > 1e-9
            || (axis - *b.axis.as_ref()).norm() > 1e-10
            || delta.dot(axis).abs() > 1e-9
            || d <= (u - v).abs() + 1e-7
            || d >= u + v - 1e-7
        {
            return None;
        }
        let along = delta / d;
        let mut across = axis.cross(along);
        if across.dot(wall - a.center) < 0. {
            across = -across;
        }
        let rate = (u - v) / d;
        let result = Self {
            center: a.center,
            axis,
            along,
            across,
            major: u,
            minor: r,
            x0: 0.5 * (d + (u + v) * rate),
            rate,
        };
        ((result.sample(0.).0 - wall).norm() < 1e-8).then_some(result)
    }

    /// Check both endpoints and return whether the edge starts on the cap.
    pub fn between(
        a: &TorusSurface,
        b: &TorusSurface,
        p: Point3,
        q: Point3,
    ) -> Option<(Self, bool)> {
        let reverse = (p - a.center).dot(a.axis.as_ref()) > a.minor_radius * 0.5;
        let (wall, cap) = if reverse { (q, p) } else { (p, q) };
        let curve = Self::new(a, b, wall)?;
        ((curve.sample(1.).0 - cap).norm() < 1e-8).then_some((curve, reverse))
    }

    /// Position and derivative for a normalized tube angle from wall (0)
    /// to cap (1). The signed transverse coordinate chooses the branch.
    pub fn sample(&self, t: f64) -> (Point3, Vec3) {
        let (s, c) = (FRAC_PI_2 * t).sin_cos();
        let w = self.minor * c;
        let rho = self.major + w;
        // Subtracting the two circle equations cancels w squared.
        let x = self.x0 + self.rate * w;
        let y = ((rho - x) * (rho + x)).sqrt();
        let p = self.center + self.along * x + self.across * y + self.axis * (self.minor * s);
        let tangent = self.along * self.rate + self.across * ((rho - x * self.rate) / y);
        (p, (self.axis * c - tangent * s) * (FRAC_PI_2 * self.minor))
    }
}
