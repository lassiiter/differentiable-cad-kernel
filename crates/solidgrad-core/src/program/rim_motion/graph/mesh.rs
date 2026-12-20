//! Frozen position observation for a rectangular plate with independent
//! bores. Only a freshly captured plan can be bound. Edited builds can
//! replay the plan but cannot supply gradients for the original build.
mod binding;
use super::super::finite;
use super::{
    HistoryError, Moments, NodeOp, ParameterPullback, Point3, RecordedBuild, Result, Rim, RimError,
    RimGraph, RimRule, Rotation, State, Vec3,
};
use binding::Binding;
use solidgrad::solidgrad_booleans::history::StationKind;
use solidgrad_diff::DiffError;
use solidgrad_tessellate::{
    frozen::{
        canonical_index, capture_plan, topology_signature, FrozenPlan, NodeRecipe, RimSample,
    },
    TessellationParams,
};

/// A fixed connectivity and its construction records. Node order is the
/// order of the captured plan, including interior samples of walls.
pub struct MeshGraph<'a> {
    build: &'a RecordedBuild<'a>,
    output: usize,
    rims: RimGraph<'a>,
    sections: Moments,
    plan: FrozenPlan,
    binding: Binding,
}

/// A combined position and continuous loss on one evaluation.
pub struct MeshWithMoments<'a> {
    mesh: &'a MeshGraph<'a>,
    values: [f64; 4],
}

impl RecordedBuild<'_> {
    /// Capture all frozen positions on the verified fixed-axis through-cut
    /// branch. Refuse any unsupported sample recipe, even at zero load.
    pub fn mesh_graph(&self, output: usize, params: &TessellationParams) -> Result<MeshGraph<'_>> {
        if params.circle_segments < 3 || params.height_segments == 0 {
            return Err(RimError::InvalidMesh("invalid tessellation dimensions"));
        }
        let rules = self.rim_rules(output)?;
        let mut sections = Moments::default();
        let graph = self.traversal(output, Some(&rules), Some(&mut sections))?;
        let body = self.solids()[output]
            .as_brep()
            .ok_or(HistoryError::InvalidResult)?;
        let plan = capture_plan(body, params).map_err(DiffError::from)?;
        let binding = Binding::new(self, output, &rules, &plan)?;
        let mesh = MeshGraph {
            build: self,
            output,
            rims: RimGraph { rules, graph },
            sections,
            plan,
            binding,
        };
        mesh.verify()?;
        Ok(mesh)
    }
}

// Corner number encodes the positive sides x, y, z in bits 0, 1, 2.
// The derivative of the arm is the rotated half-size variation plus
// rotation about the moving center. Cap heights are already world values.
struct Corner {
    x: Vec3,
    y: Vec3,
    arm: Vec3,
    cap: usize,
}
impl Corner {
    fn new(stock: State, k: usize) -> Self {
        let (sin, cos) = stock.yaw.sin_cos();
        let rotation = Rotation { sin, cos };
        let x = rotation.apply(Vec3::x()) * if k & 1 == 0 { -0.5 } else { 0.5 };
        let y = rotation.apply(Vec3::y()) * if k & 2 == 0 { -0.5 } else { 0.5 };
        Self {
            x,
            y,
            arm: x * stock.span[0] + y * stock.span[1],
            cap: k >> 2,
        }
    }
    fn rate(&self, s: State) -> Vec3 {
        s.center
            + self.x * s.span[0]
            + self.y * s.span[1]
            + Vec3::z().cross(self.arm) * s.yaw
            + Vec3::z() * s.caps[self.cap]
    }
    fn scatter(&self, w: Vec3, g: &mut State) {
        g.center += xy(w);
        g.span[0] += self.x.dot(w);
        g.span[1] += self.y.dot(w);
        g.yaw += Vec3::z().cross(self.arm).dot(w);
        g.caps[self.cap] += w.z;
    }
}

fn xy(v: Vec3) -> Vec3 {
    Vec3::new(v.x, v.y, 0.)
}

// Differential of RimSample::point on a fixed vertical axis. The height
// and radius come from endpoint a. The angle interpolates the two endpoint
// angles relative to the moving axis. Both endpoints can move.
struct Arc {
    radial: Vec3,
    tangent: Vec3,
    radius_a: Vec3,
    angle_a: Vec3,
    angle_b: Vec3,
}
impl Arc {
    fn new(s: RimSample, p: &[Point3], center: Point3) -> Result<Self> {
        let [u, v] = s.ends.map(|i| xy(p[i] - center));
        let q = xy(p[s.node] - center);
        let (uu, vv) = (u.dot(u), v.dot(v));
        if !(uu > 0. && vv > 0. && u.dot(v) > 0.) {
            return Err(RimError::InvalidMesh("singular or nonlocal arc sample"));
        }
        Ok(Self {
            radial: q,
            tangent: Vec3::z().cross(q),
            radius_a: u / uu,
            angle_a: Vec3::z().cross(u) * ((1. - s.fraction) / uu),
            angle_b: Vec3::z().cross(v) * (s.fraction / vv),
        })
    }
    fn rate(&self, [a, b]: [Vec3; 2], axis: Vec3) -> Vec3 {
        let (da, db) = (a - axis, b - axis);
        xy(axis)
            + Vec3::z() * a.z
            + self.radial * self.radius_a.dot(da)
            + self.tangent * (self.angle_a.dot(da) + self.angle_b.dot(db))
    }
    fn scatter(&self, w: Vec3) -> [Vec3; 3] {
        let dq = self.tangent.dot(w);
        let da = self.radius_a * self.radial.dot(w) + self.angle_a * dq + Vec3::z() * w.z;
        let db = self.angle_b * dq;
        [da, db, xy(w - da - db)]
    }
}

impl MeshGraph<'_> {
    pub fn plan(&self) -> &FrozenPlan {
        &self.plan
    }

    /// Continuous integration has its own check. Mesh-only queries never
    /// run the integrator or depend on a successful integration.
    pub fn with_moments(&self) -> Result<MeshWithMoments<'_>> {
        let body = self.build.solids()[self.output]
            .as_brep()
            .ok_or(HistoryError::InvalidResult)?;
        Ok(MeshWithMoments {
            mesh: self,
            values: self.sections.values(body)?,
        })
    }

    fn corners(&self) -> impl Iterator<Item = (usize, Corner)> + '_ {
        self.binding
            .corners
            .into_iter()
            .enumerate()
            .map(|(k, i)| (i, Corner::new(self.sections.stock, k)))
    }

    fn arcs(&self) -> impl Iterator<Item = Result<(RimSample, usize, Arc)>> + '_ {
        self.plan
            .rim_samples()
            .zip(&self.binding.owners)
            .map(|(sample, &r)| {
                let s = sample.map_err(DiffError::from)?;
                let arc = Arc::new(
                    s,
                    &self.plan.base_positions,
                    self.rims.rules[r].cylinder.center,
                )?;
                Ok((s, self.sections.tool(r), arc))
            })
    }

    fn verify(&self) -> Result<()> {
        let stock = self.sections.stock;
        let invalid = RimError::InvalidMesh("captured positions disagree with construction");
        for (i, c) in self.corners() {
            let expected = Point3::new(stock.center.x, stock.center.y, stock.caps[c.cap]) + c.arm;
            if !near(expected, self.plan.base_positions[i]) {
                return Err(invalid);
            }
        }
        // Binding checked the primary points against the owning topology.
        // Replay only the dependent samples here, without duplicating the
        // construction records, face walk or signature.
        let mut positions = self.plan.base_positions.clone();
        self.interpolate(&mut positions, &self.rims.rules)?;
        if positions
            .iter()
            .zip(&self.plan.base_positions)
            .any(|(&a, &b)| !near(a, b))
        {
            return Err(invalid);
        }
        Ok(())
    }

    /// Replay via the same program's stock incidences and ordered splitting
    /// witnesses. A matching topology signature alone cannot certify a seam.
    pub fn replay(&self, edited: &RecordedBuild<'_>) -> Result<Vec<Point3>> {
        if !std::ptr::eq(self.build.program, edited.program) {
            return Err(RimError::StaleBuild);
        }
        let invalid = RimError::InvalidMesh("changed grid, seam or connectivity");
        let body = edited.solids()[self.output]
            .as_brep()
            .ok_or(HistoryError::InvalidResult)?;
        if topology_signature(body) != self.plan.signature {
            return Err(invalid);
        }
        let v = &body.topology.vertices;
        let mut p = vec![Point3::origin(); self.plan.nodes.len()];
        for (i, key) in self
            .binding
            .corners
            .into_iter()
            .zip(binding::corners(edited, self.output)?)
        {
            p[i] = v[key].point;
        }
        let rules = edited.rim_rules(self.output)?;
        if rules.len() != self.rims.rules.len() {
            return Err(invalid);
        }
        for ((base, new), indices) in self.rims.rules.iter().zip(&rules).zip(&self.binding.rims) {
            let (a, b) = (base.rim(), new.rim());
            if a.created_at != b.created_at || b.stations.len() != indices.len() {
                return Err(invalid);
            }
            for ((s, t), &i) in a.stations.iter().zip(&b.stations).zip(indices) {
                if s.kind != t.kind {
                    return Err(invalid);
                }
                p[i] = v[t.vertex].point;
                if s.kind != StationKind::Seam {
                    let before = (self.plan.base_positions[i] - a.original.circle.center)
                        / a.original.circle.radius;
                    let after = (p[i] - b.original.circle.center) / b.original.circle.radius;
                    if (before - after).norm() > Rim::MERIDIAN_TOLERANCE {
                        return Err(invalid);
                    }
                }
            }
        }
        self.interpolate(&mut p, &rules)?;
        Ok(p)
    }

    fn interpolate(&self, p: &mut [Point3], rules: &[RimRule<'_>]) -> Result<()> {
        for (row, &r) in self.plan.rim_samples().zip(&self.binding.owners) {
            let s = row.map_err(DiffError::from)?;
            p[s.node] = s.point(rules[r].cylinder, s.ends.map(|i| p[i]));
            Arc::new(s, p, rules[r].cylinder.center)?;
        }
        for row in self.plan.rulings() {
            let (i, a, b, t) = row.map_err(DiffError::from)?;
            p[i] = p[a] + (p[b] - p[a]) * t;
        }
        for tri in &self.plan.triangles {
            let area = |points: &[Point3]| {
                let [a, b, c] = tri.map(|i| points[i as usize]);
                (b - a).cross(c - a)
            };
            let dot = area(&self.plan.base_positions).dot(area(p));
            if !dot.is_finite() || dot <= 0. {
                return Err(RimError::InvalidMesh(
                    "collapsed or reversed frozen triangle",
                ));
            }
        }
        Ok(())
    }

    fn forward(&self, dir: &[f64]) -> Result<(Vec<State>, Vec<Vec3>)> {
        let (states, rates) = self.rims.graph.forward(dir, &self.rims.rules)?;
        let mut values = vec![Vec3::default(); self.plan.nodes.len()];
        for (i, c) in self.corners() {
            values[i] = c.rate(states[states.len() - 1]);
        }
        for (indices, rim) in self.binding.rims.iter().zip(rates) {
            for (&i, v) in indices.iter().zip(rim) {
                values[i] = v;
            }
        }
        for arc in self.arcs() {
            let (s, tool, arc) = arc?;
            values[s.node] = arc.rate(s.ends.map(|i| values[i]), states[tool].center);
        }
        for row in self.plan.rulings() {
            let (i, a, b, t) = row.map_err(DiffError::from)?;
            values[i] = values[a] * (1. - t) + values[b] * t;
        }
        if !values.iter().all(|&v| finite(v)) {
            return Err(RimError::NonFinite);
        }
        Ok((states, values))
    }

    pub fn jvp(&self, dir: &[f64]) -> Result<Vec<Vec3>> {
        Ok(self.forward(dir)?.1)
    }

    pub fn vjp(&self, weights: &[Vec3]) -> Result<ParameterPullback<'_>> {
        self.reverse(weights, None)
    }

    fn reverse(&self, weights: &[Vec3], load: Option<[f64; 4]>) -> Result<ParameterPullback<'_>> {
        if weights.len() != self.plan.nodes.len() {
            return Err(RimError::Length {
                expected: self.plan.nodes.len(),
                got: weights.len(),
            });
        }
        if !weights.iter().all(|&v| finite(v)) {
            return Err(RimError::NonFinite);
        }
        let mut adj = self.rims.graph.adjoints();
        if let Some(load) = load {
            self.sections.seed(load, &mut adj)?;
        }
        let mut g = weights.to_vec();
        for row in self.plan.rulings() {
            let (i, a, b, t) = row.map_err(DiffError::from)?;
            let w = g[i];
            g[a] += w * (1. - t);
            g[b] += w * t;
        }
        for arc in self.arcs() {
            let (s, tool, arc) = arc?;
            let [a, b, axis] = arc.scatter(g[s.node]);
            g[s.ends[0]] += a;
            g[s.ends[1]] += b;
            adj[tool].center += axis;
        }
        let output = adj.len() - 1;
        for (i, c) in self.corners() {
            c.scatter(g[i], &mut adj[output]);
        }
        let loads: Vec<_> = self
            .binding
            .rims
            .iter()
            .map(|rim| rim.iter().map(|&i| g[i]).collect())
            .collect();
        self.rims.graph.reverse(&self.rims.rules, &loads, adj)
    }
}

fn near(a: Point3, b: Point3) -> bool {
    (a - b).norm() <= Rim::POSITION_TOLERANCE
}

impl MeshWithMoments<'_> {
    pub fn values(&self) -> [f64; 4] {
        self.values
    }
    pub fn jvp(&self, dir: &[f64]) -> Result<([f64; 4], Vec<Vec3>)> {
        let (states, mesh) = self.mesh.forward(dir)?;
        Ok((self.mesh.sections.rates(&states)?, mesh))
    }
    pub fn vjp(&self, weights: &[Vec3], load: [f64; 4]) -> Result<ParameterPullback<'_>> {
        self.mesh.reverse(weights, Some(load))
    }
}
