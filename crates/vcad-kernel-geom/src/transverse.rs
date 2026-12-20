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
    span_guard: f64,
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
        // Allow for coordinate subtraction, normalization of the
        // common normal and projection of both axial stations. Work
        // in sine-scaled axial units and keep a relative contact band
        // even when the entire model is close to the origin.
        let scale = (stock.center - Point3::origin()).norm()
            + (tool.center - Point3::origin()).norm()
            + stock.radius;
        let span_guard = 1e-9 * stock.radius + 128. * f64::EPSILON * scale / sine;
        Some(Self {
            span_guard,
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

    /// Prove that the entire overlap of the infinite cylinders is
    /// interior to both finite axial intervals. Relative to the closest
    /// points, sz = w + μx and st = x + μw. Both signs have the same
    /// bound, so compare the nearer end in each direction.
    pub fn spans(&self, stock: [f64; 2], tool: [f64; 2]) -> bool {
        if !stock.iter().chain(&tool).all(|x| x.is_finite()) {
            return false;
        }
        let inside = |a, b, station: f64, [lo, hi]: [f64; 2]| {
            let room = self.sine * (station - lo).min(hi - station);
            self.fits(a, b, room)
        };
        let mu = self.cosine.abs();
        inside(mu, 1., self.stock_station, stock) && inside(1., mu, self.tool_station, tool)
    }

    /// For a single opening, return the index of the interior tool end.
    /// The other end must clear the entire infinite-cylinder overlap.
    /// At each fixed transverse disk coordinate, the line parallel to
    /// the tool cuts the stock in one interval. If the whole floor lies
    /// inside, exactly one of the two roots lies on the finite tool.
    pub fn blind_end(&self, stock: [f64; 2], tool: [f64; 2]) -> Option<usize> {
        if !stock.iter().chain(&tool).all(|x| x.is_finite()) || tool[0] >= tool[1] {
            return None;
        }
        let mu = self.cosine.abs();
        let room = self.sine * (self.stock_station - stock[0]).min(stock[1] - self.stock_station);
        if !self.fits(mu, 1., room) {
            return None;
        }
        let [a, b] = tool.map(|p| p - self.tool_station);
        let (end, floor) = if self.fits(1., mu, -self.sine * a) {
            (1, b)
        } else if self.fits(1., mu, self.sine * b) {
            (0, a)
        } else {
            return None;
        };
        self.contains_disk(floor).then_some(end)
    }

    /// Within the stock span, each tool end must either clear the
    /// overlap or lie wholly inside the stock. If neither can be
    /// certified, the wall may clip the disk. The general perpendicular
    /// splitter cannot safely assume complete rings in that case.
    pub fn unresolved_cap(&self, stock: [f64; 2], tool: [f64; 2]) -> bool {
        let room = self.sine * (self.stock_station - stock[0]).min(stock[1] - self.stock_station);
        self.fits(self.cosine.abs(), 1., room)
            && tool.into_iter().any(|t| {
                let floor = t - self.tool_station;
                !self.fits(1., self.cosine.abs(), self.sine * floor.abs())
                    && !self.contains_disk(floor)
            })
    }

    fn contains_disk(&self, floor: f64) -> bool {
        let (big, mu) = (self.stock_radius, self.cosine.abs());
        let a = self.sine * floor.abs() / big;
        let r = self.tool_radius / big;
        let d = self.offset.abs() / big;
        let room = 1. - self.span_guard / big;
        // Fast sufficient bound using the disk's projected rectangle.
        if (a + mu * r).hypot(d + r) < room {
            return true;
        }
        if !(a.hypot(d) < room && r > 0.) {
            return false;
        }

        // Maximize (a + mu*u)^2 + (d + v)^2 on u²+v² <= r².
        // Adding (1+k)(r²-u²-v²) for k>0 and completing the
        // squares bounds every point of the disk. Write 1-mu²
        // as sin² to retain precision near parallel axes.
        let h = self.sine * self.sine;
        let m = mu * a;
        let base = a * a + d * d + r * r;
        let inside = |k: f64| {
            let lateral = if d == 0. { 0. } else { d * (d / k) };
            base + k * r * r + m * (m / (k + h)) + lateral < room * room
        };
        // When d=0, the limiting bound at k=0 is finite.
        if d == 0. {
            return inside((m / r - h).max(0.));
        }
        // The derivative is r² - (m/(k+h))² - (d/k)². Its root
        // lies in [0, hypot(m,d)/r]. Each trial must independently
        // certify containment; the derivative only guides the search.
        let (mut lo, mut hi) = (0., m.hypot(d) / r);
        for _ in 0..48 {
            let k = (lo + hi) * 0.5;
            if inside(k) {
                return true;
            }
            if (m / (k + h)).hypot(d / k) > r {
                lo = k;
            } else {
                hi = k;
            }
        }
        false
    }

    fn fits(&self, a: f64, b: f64, room: f64) -> bool {
        let (big, r, d) = (self.stock_radius, self.tool_radius, self.offset.abs());
        let guard = self.span_guard;
        if !(room.is_finite() && room > guard) {
            return false;
        }
        if a * big + b * r + guard < room {
            return true;
        }
        if d == 0. {
            return false;
        }

        // Reflect the common normal so d >= 0. At any lateral y the
        // two disks give x²+y² <= R² and w²+(d-y)² <= r². For ANY
        // k >= 0, Cauchy-Schwarz then bounds a|x| + b|w| above by
        // R hypot(a,k) + r hypot(b,k) - k d. The minimum of this
        // convex function occurs no later than d/sqrt((R+r)²-d²)
        // since a,b <= 1. The derivative only guides the search.
        // Each admission must pass a guarded upper bound on its own.
        let fraction = d / (big + r);
        let mut hi = fraction / ((1. - fraction) * (1. + fraction)).sqrt();
        let mut lo = 0.;
        for _ in 0..32 {
            let k = (lo + hi) * 0.5;
            let h = a.hypot(k);
            let g = b.hypot(k);
            if big * h + r * g + guard * (1. + k) < room + k * d {
                return true;
            }
            if big * (k / h) + r * (k / g) < d {
                lo = k;
            } else {
                hi = k;
            }
        }
        false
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
#[derive(Debug, Clone, Copy)]
pub struct TransverseGuide {
    phase: f64,
    orientation: f64,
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
        // Choose one of two equivalent meridians just once. Prefer
        // the positive dominant coordinate, independent of stock spin.
        let orientation = [frame.x.x, frame.x.y, frame.x.z].into_iter()
            .max_by(|a, b| a.abs().total_cmp(&b.abs()))?.signum();
        Some(Self {
            orientation,
            phase: side.dot(axis.cross(x)).atan2(side.dot(x)),
            offset,
            radius: r,
            ratio: 1.,
            reference: offset,
        })
    }

    /// Align a circular blank with the projected tool axis. Keep
    /// the original sign even if the dominant coordinate changes.
    pub fn aligned(self, frame: &DrillFrame) -> (Vec3, Self) {
        let phase = self.orientation * std::f64::consts::FRAC_PI_2;
        (frame.x * self.orientation, Self { phase, ..self })
    }

    /// Bracket a small interval of lateral edits around the authored
    /// offset. Only discrete cap partition choices use this envelope.
    /// Fall back to a fresh physical partition outside its bounds.
    pub fn local_envelope(self, initial: Self, pitch: f64) -> Option<Self> {
        let margin = pitch / 32.;
        let extent = initial.radius + margin;
        if (self.phase - initial.phase).abs() > 1e-12
            || (self.offset - initial.offset).abs() + (self.radius - initial.radius).abs() > margin
            || initial.offset.abs() + extent >= 1.
        {
            return None;
        }
        Some(Self {
            reference: initial.offset,
            ratio: extent / self.radius,
            ..self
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
