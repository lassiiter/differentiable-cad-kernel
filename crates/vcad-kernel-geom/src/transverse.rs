use crate::CylinderSurface;

/// Angular ordering for a perpendicular through-drill inside a stock cylinder.
/// Only for discrete decisions on a locally refined grid. Never use the
/// reference angles to evaluate points, normals, or derivatives.
#[derive(Clone, Copy)]
pub struct TransverseGuide {
    phase: f64,
    offset: f64,
    radius: f64,
    ratio: f64,
}

impl TransverseGuide {
    /// Build the guide in stock coordinates.
    pub fn new(stock: &CylinderSurface, drill: &CylinderSurface) -> Option<Self> {
        let axis = *stock.axis.as_ref();
        if axis.dot(drill.axis.as_ref()).abs() > 1e-12 {
            return None;
        }
        let side = axis.cross(*drill.axis.as_ref());
        let offset = (drill.center - stock.center).dot(side) / stock.radius;
        let r = drill.radius / stock.radius;
        let gap = 1. - offset.abs() - r;
        if !(gap > 0. && r > 0.) {
            return None;
        }
        let x = *stock.ref_dir.as_ref();
        Some(Self {
            phase: side.dot(axis.cross(x)).atan2(side.dot(x)),
            offset,
            radius: r,
            ratio: 1.,
        })
    }

    /// When midpoint refinement stops at pitch p the nearest tip is
    /// normally 4p to 8p from the thin section. The 4p opening contains
    /// the actual opening. If the depth limit intervened, use the true
    /// extent whenever it extends farther.
    pub fn envelope(self, pitch: f64) -> Self {
        let radius = (4. * pitch).cos() - self.offset.abs();
        Self {
            ratio: (radius / self.radius).max(1.),
            ..self
        }
    }

    /// Use the center of the lower or upper half of this range.
    /// This bounds the angular mismatch of the tip by one cap pitch
    /// while preserving the same envelope for patch ownership.
    /// Keep the actual chart when no positive reference radius exists.
    pub fn midpoint(self, pitch: f64) -> Self {
        let tip = (self.offset.abs() + self.radius).acos();
        let factor = if tip < 6. * pitch { 5. } else { 7. };
        let radius = (factor * pitch).cos() - self.offset.abs();
        if radius > 0. {
            Self {
                ratio: radius / self.radius,
                ..self
            }
        } else {
            self
        }
    }

    /// Map an unwrapped stock angle to the same material angle on the
    /// reference drill. The signed sine distinguishes the two branches.
    pub fn order(self, u: f64) -> f64 {
        let (s, c) = (u - self.phase).sin_cos();
        let projected = self.offset + self.ratio * (c - self.offset);
        u + s.signum() * (projected.clamp(-1., 1.).acos() - c.acos())
    }
}
