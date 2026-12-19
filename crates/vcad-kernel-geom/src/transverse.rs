use crate::CylinderSurface;
use vcad_kernel_math::{Point3, Vec3};

/// Frame of the two intersection branches of a smaller cylinder crossing
/// a larger one. The axes need not intersect or be perpendicular.
/// This describes infinite surfaces. Check both finite spans separately.
#[derive(Clone, Copy, Debug)]
pub struct DrillFrame {
    /// Closest point on the stock axis.
    pub origin: Point3,
    /// Projected drill direction in the stock cross-section.
    pub x: Vec3,
    /// Signed common normal, stock axis crossed with drill axis.
    pub y: Vec3,
    /// Stock axis projected onto the plane normal to the drill.
    pub meridian: Vec3,
    /// Signed lateral distance from stock to drill.
    pub offset: f64,
    z: Vec3,
    cosine: f64,
    sine: f64,
    stock_radius: f64,
    tool_radius: f64,
    stock_station: f64,
    tool_station: f64,
}

impl DrillFrame {
    /// Require distinct branches with strict positive lateral clearance.
    pub fn new(stock: &CylinderSurface, tool: &CylinderSurface) -> Option<Self> {
        let z = *stock.axis.as_ref();
        let axis = *tool.axis.as_ref();
        let cosine = z.dot(axis);
        let normal = z.cross(axis);
        let sine = normal.norm();
        // Use the same parallel-axis exclusion as cylinder SSI.
        if !(1. - cosine.abs() >= 1e-9 && stock.radius > tool.radius && tool.radius > 0.) {
            return None;
        }
        let y = normal / sine;
        let x = y.cross(z);
        let meridian = axis.cross(y);
        let delta = tool.center - stock.center;
        let offset = delta.dot(y);
        if !(offset.abs() + tool.radius < stock.radius * (1. - 1e-9)) {
            return None;
        }
        let tool_station = -delta.dot(x) / sine;
        let stock_station = delta.dot(z) + tool_station * cosine;
        Some(Self {
            origin: stock.center + z * stock_station,
            x,
            y,
            meridian,
            offset,
            z,
            cosine,
            sine,
            stock_radius: stock.radius,
            tool_radius: tool.radius,
            stock_station,
            tool_station,
        })
    }

    /// Bound the entire overlap of the two infinite solids along each
    /// axis. With |x| ≤ R and |w| ≤ r, sz = w + μx and st = x + μw.
    pub fn spans(&self, stock: [f64; 2], tool: [f64; 2]) -> bool {
        let dz = (self.tool_radius + self.cosine.abs() * self.stock_radius) / self.sine;
        let dt = (self.stock_radius + self.cosine.abs() * self.tool_radius) / self.sine;
        self.stock_station - dz > stock[0]
            && self.stock_station + dz < stock[1]
            && self.tool_station - dt > tool[0]
            && self.tool_station + dt < tool[1]
    }

    /// Position and first two angular derivatives at one material
    /// angle on a branch. The sign selects the stock half-cylinder.
    pub fn jet(&self, theta: f64, sign: f64) -> (Point3, Vec3, Vec3) {
        let (s, c) = theta.sin_cos();
        let r = self.tool_radius;
        let big = self.stock_radius;
        let (y, dy, ddy) = (self.offset + r * s, r * c, -r * s);
        let x = sign * ((big - y) * (big + y)).sqrt();
        let dx = -y * dy / x;
        let ddx = -(dy * dy + y * ddy + dx * dx) / x;
        let vector =
            |x, y, w| self.x * x + self.y * y + self.z * ((w + self.cosine * x) / self.sine);
        (
            self.origin + vector(x, y, r * c),
            vector(dx, dy, -r * s),
            vector(ddx, ddy, -r * c),
        )
    }
}

/// Angular ordering for a through-drill inside a stock cylinder.
/// Only for discrete decisions on the stock grid. Never use the
/// reference angles to evaluate points, normals, or derivatives.
#[derive(Clone, Copy)]
pub struct TransverseGuide {
    phase: f64,
    offset: f64,
    radius: f64,
    ratio: f64,
    reference: f64,
}

impl TransverseGuide {
    /// Build the guide in stock coordinates.
    pub fn new(stock: &CylinderSurface, drill: &CylinderSurface) -> Option<Self> {
        let axis = *stock.axis.as_ref();
        let frame = DrillFrame::new(stock, drill)?;
        let side = frame.y;
        let offset = frame.offset / stock.radius;
        let r = drill.radius / stock.radius;
        let x = *stock.ref_dir.as_ref();
        Some(Self {
            phase: side.dot(axis.cross(x)).atan2(side.dot(x)),
            offset,
            radius: r,
            ratio: 1.,
            reference: offset,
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

    /// A single reference at the center of the refinement level keeps
    /// the triangle layout tied to the cap grid for the full level.
    pub fn midpoint(self, pitch: f64) -> Self {
        let radius = (6. * pitch).cos() - self.offset.abs();
        if radius > 0. {
            Self {
                ratio: radius / self.radius,
                ..self
            }
        } else {
            self
        }
    }

    /// On a uniform cap the first and last rail vertices bracket
    /// the opening. Its actual extrema can move within the adjacent
    /// cap intervals. Use their centers to define a fixed ordering
    /// cylinder while the cap anchors and material angles are unchanged.
    pub fn bracket(self, start: f64, end: f64, trim: [f64; 2]) -> Option<Self> {
        // A side panel also has a flat cap and a non-flat rail. It
        // does not run between opposite extrema of the same branch.
        let [lo, hi] = trim.map(|u| (u - self.phase).sin_cos());
        let extremum = |y: f64| (y - self.offset) / self.radius;
        let a_tip = extremum(lo.1);
        let b_tip = extremum(hi.1);
        if lo.0 * hi.0 <= 0. || (a_tip.abs() - 1.).abs() > 1e-8 || (a_tip + b_tip).abs() > 1e-8 {
            return None;
        }
        let a = (start - self.phase).cos();
        let b = (end - self.phase).cos();
        Some(Self {
            reference: (a + b) * 0.5,
            ratio: (a - b).abs() * 0.5 / self.radius,
            ..self
        })
    }

    /// Map an unwrapped stock angle to the same material angle on the
    /// reference drill. The signed sine distinguishes the two branches.
    pub fn order(self, u: f64) -> f64 {
        let (s, c) = (u - self.phase).sin_cos();
        let projected = self.reference + self.ratio * (c - self.offset);
        u + s.signum() * (projected.clamp(-1., 1.).acos() - c.acos())
    }
}
