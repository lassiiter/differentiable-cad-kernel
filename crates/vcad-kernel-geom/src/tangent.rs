//! Tangent basis of a parametric surface in independently scaled coordinates.
use vcad_kernel_math::Vec3;

/// Unit normal and reciprocal tangent vectors on a regular patch.
/// The reciprocal vectors project world velocities onto the U and V axes.
#[derive(Clone, Copy, Debug)]
pub struct TangentFrame {
    /// Unit vector along Su × Sv.
    pub normal: Vec3,
    /// Tangent perpendicular to Sv with dot product one against Su.
    pub reciprocal_u: Vec3,
    /// Tangent perpendicular to Su with dot product one against Sv.
    pub reciprocal_v: Vec3,
}

impl TangentFrame {
    /// Normalize the columns independently before taking the cross product.
    /// The rank test depends on their angle, independent of parameter units.
    #[inline]
    pub fn new(su: Vec3, sv: Vec3) -> Option<Self> {
        let scale = |v: Vec3| v.x.abs().max(v.y.abs()).max(v.z.abs());
        let (a, b) = (scale(su), scale(sv));
        if a == 0. || b == 0. {
            return None;
        }
        let (u, v) = (su / a, sv / b);
        let cross = u.cross(v);
        let length = cross.norm();
        if !length.is_finite() || length <= 16. * f64::EPSILON {
            return None;
        }
        let normal = cross / length;
        Some(Self {
            normal,
            reciprocal_u: v.cross(normal) / length / a,
            reciprocal_v: normal.cross(u) / length / b,
        })
    }

    /// Parameter rates of the orthogonal projection onto the tangent plane.
    #[inline]
    pub fn rates(self, velocity: Vec3) -> (f64, f64) {
        (
            self.reciprocal_u.dot(velocity),
            self.reciprocal_v.dot(velocity),
        )
    }

    /// Differentiate n·Su = n·Sv = 0 and n·n = 1.
    pub fn normal_velocity(self, dsu: Vec3, dsv: Vec3) -> Vec3 {
        -self.reciprocal_u * self.normal.dot(dsu) - self.reciprocal_v * self.normal.dot(dsv)
    }

    /// Transpose of the normal velocity with respect to Su and Sv.
    pub fn normal_pullback(self, force: Vec3) -> (Vec3, Vec3) {
        let (u, v) = self.rates(force);
        (-self.normal * u, -self.normal * v)
    }
}
