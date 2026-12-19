//! Material coordinates for an explicitly constructed rounded box.
//! The local plan lives at zero pose. Tool changes move the two loops,
//! while stock changes translate or scale corner patches and lift the top.
use super::*;
use vcad_kernel_fillet::{BlendKey, BlendSection, EdgeQuery};
use vcad_kernel_math::Transform;
use vcad_kernel_tessellate::canonical_arc::arc_segments;

/// Edge family, fixed over the life of a capture.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Rounds {
    /// Sharp box with no radius parameter.
    Plain,
    /// The vertical edge through the origin.
    Origin,
    /// All four vertical edges.
    Vertical,
    /// All twelve edges including spherical corner patches.
    All,
}

/// Box dimensions in mm, or corresponding tangent or cotangent.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct Stock {
    /// X, Y, Z lengths measured from a fixed lower corner.
    pub lengths: [f64; 3],
    /// Common radius. Always zero for sharp stock.
    pub radius: f64,
}

/// Complete set of stock, drill and placement parameters.
#[derive(Clone, Copy, Debug, Default, PartialEq)]
pub struct StockInputs {
    /// Local box dimensions.
    pub stock: Stock,
    /// Drill and placement inputs.
    pub operation: Parameters,
}

/// An immutable construction. No caller-provided solid or inferred edge query.
pub struct StockProgram {
    pub(super) kind: Rounds,
    stock: Stock,
    pub(super) local: Arc<Program>,
}

/// The sampling schedule, split normals and vertex identities of this program.
pub struct StockPlan<'a> {
    kind: Rounds,
    pub(super) stock: Stock,
    pub(super) plan: Arc<Plan<'a>>,
    coordinates: Vec<Coordinate>,
}

/// Checked mesh at one full parameter vector.
pub struct StockState<'a> {
    pub(super) placed: Placed<'a>,
    stock: Stock,
    rotation: Transform,
}

impl StockState<'_> {
    /// Unrounded world positions in retained order.
    pub fn positions(&self) -> &[Point3] {
        self.placed.positions()
    }
    /// Display vertices, indices and split normals.
    pub fn sample(&self) -> &Sample {
        self.placed.sample()
    }
}

impl Stock {
    fn finite(self, kind: Rounds) -> bool {
        self.lengths.iter().all(|v| v.is_finite())
            && self.radius.is_finite()
            && (kind != Rounds::Plain || self.radius == 0.)
    }

    pub(super) fn check(self, kind: Rounds, tools: Tools) -> Result<(), Refusal> {
        let r = self.radius;
        let [w, d, h] = self.lengths;
        // Conservative admission: keep both disks inside the flat core.
        // This excludes some clear drills near an unrounded side.
        if !self.finite(kind)
            || (kind != Rounds::Plain && r <= 0.)
            || w <= 2. * r
            || d <= 2. * r
            || h <= 0.
            || (kind == Rounds::All && h <= 2. * r)
            || tools.iter().any(|&[b, x, y]| {
                ![b, x, y].iter().all(|v| v.is_finite())
                    || b <= 0.
                    || x - b <= r
                    || y - b <= r
                    || x + b >= w - r
                    || y + b >= d - r
            })
        {
            return Err(Refusal::Opening);
        }
        Ok(())
    }

    fn subdivisions(self, kind: Rounds, n: u32) -> Result<u32, Refusal> {
        if !matches!(kind, Rounds::Origin | Rounds::Vertical) {
            return Ok(0);
        }
        let steps = |r| arc_segments(r, n).div_ceil(4);
        let r = self.radius;
        // Never differentiate right on a discrete quarter-arc change.
        let eps = 1e-10 * r.max(1.);
        if steps(r - eps) != steps(r + eps) {
            return Err(Refusal::Layout);
        }
        Ok(steps(r))
    }

    pub(super) fn build(self, kind: Rounds) -> Result<Solid, Refusal> {
        let [w, d, h] = self.lengths;
        let cube = Solid::cube(w, d, h);
        let (query, count) = match kind {
            Rounds::Plain => return Ok(cube),
            Rounds::Origin => (
                EdgeQuery::Endpoints {
                    a: Point3::origin(),
                    b: Point3::new(0., 0., h),
                },
                1,
            ),
            Rounds::Vertical => (
                EdgeQuery::Direction {
                    axis: Vec3::z(),
                    tol_deg: 0.01,
                },
                4,
            ),
            Rounds::All => (EdgeQuery::All, 12),
        };
        let (out, report) = cube.edge_blend_reported(
            &query,
            &[BlendKey {
                t: 0.,
                section: BlendSection {
                    size: self.radius,
                    shape: 1.,
                },
            }],
        );
        if report.declined() || report.applied != count || report.requested != count {
            return Err(Refusal::Opening);
        }
        out.map_err(|_| Refusal::Opening)
    }
}

struct Coordinate {
    high: [bool; 3],
    radial: Vec3,
}

impl Coordinate {
    fn rate(&self, d: Stock) -> Vec3 {
        let step = |i: usize| if self.high[i] { d.lengths[i] } else { 0. };
        self.radial * d.radius + Vec3::new(step(0), step(1), step(2))
    }
}

impl StockProgram {
    /// Build the original box in the local frame and bind its edge selection.
    pub fn new(kind: Rounds, stock: Stock, tools: Tools) -> Result<Self, Refusal> {
        stock.check(kind, tools)?;
        let local = Program {
            stock: stock.build(kind)?,
            height: stock.lengths[2],
            base: tools,
            angles: [0.; 2],
            shift: [0.; 3],
        };
        Ok(Self {
            kind,
            stock,
            local: Arc::new(local),
        })
    }

    /// Capture unrounded coordinates of the two rails and each outer patch.
    pub fn capture(&self, segments: u32) -> Result<StockPlan<'_>, Refusal> {
        self.bind(self.local.capture(segments)?)
    }

    pub(super) fn bind<'a>(&self, plan: Plan<'a>) -> Result<StockPlan<'a>, Refusal> {
        let stock = self.stock;
        let steps = stock.subdivisions(self.kind, plan.segments)?;
        let rail: HashSet<_> = plan.stations.iter().copied().collect();
        if steps > 0 {
            let arcs = if self.kind == Rounds::Origin { 1 } else { 4 };
            let expected = 8 + 2 * arcs * steps as usize;
            if plan.precise.len() != rail.len() + expected {
                return Err(Refusal::Layout);
            }
        }
        let mut coordinates = Vec::with_capacity(plan.precise.len());
        for (k, p) in plan.precise.iter().enumerate() {
            let mut high = [false; 3];
            let mut radial = [0.; 3];
            let p = [p.x, p.y, p.z];
            let wall = rail.contains(&k);
            for i in 0..3 {
                if wall && i < 2 {
                    continue;
                }
                let length = stock.lengths[i];
                high[i] = p[i] > length / 2.;
                let offset = if high[i] { p[i] - length } else { p[i] };
                let round =
                    !wall && self.kind != Rounds::Plain && (i < 2 || self.kind == Rounds::All);
                if offset.abs() <= 1e-10 {
                    continue;
                }
                if !round || offset.abs() > stock.radius + 1e-9 {
                    return Err(Refusal::Layout);
                }
                radial[i] = offset / stock.radius;
            }
            coordinates.push(Coordinate {
                high,
                radial: Vec3::new(radial[0], radial[1], radial[2]),
            });
        }
        Ok(StockPlan {
            stock,
            kind: self.kind,
            plan: Arc::new(plan),
            coordinates,
        })
    }
}

impl StockPlan<'_> {
    /// Prepare a guarded local tool edit. Reuse this evaluation for stock and pose trials.
    pub fn tools(&self, tools: Tools) -> Result<Evaluation<'_>, Refusal> {
        self.stock.check(self.kind, tools)?;
        self.plan
            .evaluate(&self.plan.program, self.plan.segments, tools)
    }

    /// Apply a stock edit and pose. Corner normals at constant material angle
    /// and axial wall normals have zero partial derivative in all stock inputs.
    pub fn evaluate<'a>(
        &'a self,
        eval: &'a Evaluation<'a>,
        x: StockInputs,
    ) -> Result<StockState<'a>, Refusal> {
        self.evaluate_from(Source::Borrowed(eval), x)
    }

    pub(super) fn evaluate_from<'a>(
        &self,
        eval: Source<'a, Evaluation<'a>>,
        x: StockInputs,
    ) -> Result<StockState<'a>, Refusal> {
        let kind = self.kind;
        let old = self.stock;
        x.stock.check(kind, x.operation.tools)?;
        if x.stock.subdivisions(kind, self.plan.segments)?
            != old.subdivisions(kind, self.plan.segments)?
        {
            return Err(Refusal::Layout);
        }
        let delta = Stock {
            lengths: std::array::from_fn(|i| x.stock.lengths[i] - old.lengths[i]),
            radius: x.stock.radius - old.radius,
        };
        let placed = self.plan.place_with(eval, x.operation, |i, p| {
            p + self.coordinates[i].rate(delta)
        })?;
        let [rx, rz] = x.operation.pose.angles.map(f64::to_radians);
        let rotation = Transform::rotation_z(rz).then(&Transform::rotation_x(rx));
        Ok(StockState {
            placed,
            stock: x.stock,
            rotation,
        })
    }

    /// Apply the full material Jacobian at the specified state.
    pub fn push(
        &self,
        state: &StockState<'_>,
        x: StockInputs,
        d: StockInputs,
    ) -> Result<Fields, Refusal> {
        if x.stock != state.stock {
            return Err(Refusal::Context);
        }
        if !d.stock.finite(self.kind) {
            return Err(Refusal::Seed);
        }
        let mut out = self
            .plan
            .push_placed(&state.placed, x.operation, d.operation)?;
        for (v, c) in out.positions.iter_mut().zip(&self.coordinates) {
            *v += state.rotation.apply_vec(&c.rate(d.stock));
            if !motion::finite(v) {
                return Err(Refusal::Seed);
            }
        }
        Ok(out)
    }

    /// Transpose all stock, drill and placement columns in one pullback.
    pub fn pull(
        &self,
        state: &StockState<'_>,
        x: StockInputs,
        f: &Fields,
    ) -> Result<StockInputs, Refusal> {
        if x.stock != state.stock {
            return Err(Refusal::Context);
        }
        let operation = self.plan.pull_placed(&state.placed, x.operation, f)?;
        let inverse = state.rotation.inverse().ok_or(Refusal::Context)?;
        let mut stock = Stock::default();
        for (force, c) in f.positions.iter().zip(&self.coordinates) {
            let local = inverse.apply_vec(force);
            for (i, value) in [local.x, local.y, local.z].into_iter().enumerate() {
                if c.high[i] {
                    stock.lengths[i] += value;
                }
            }
            stock.radius += c.radial.dot(local);
        }
        if !stock.finite(self.kind) {
            return Err(Refusal::Seed);
        }
        Ok(StockInputs { stock, operation })
    }
}
