//! A signed sum of perpendicular prisms. Value comes from the final B-rep.
//! Derivatives use the certified stock and actual cut operands and require
//! neither a mesh plan nor correspondence between successive samplings.
use super::{
    HistoryError, ParameterPullback, Point3, RecordedBuild, Result, Rim, RimError, RimRule, State,
    Traversal, Vec3,
};
use std::f64::consts::PI;

/// Continuous `[volume, integral x, integral y, integral z]` of a rectangular
/// plate with independent vertical bores. All four outputs are in world space.
pub struct PlateGraph<'a> {
    build: &'a RecordedBuild<'a>,
    output: usize,
    graph: Traversal,
    moments: Moments,
    values: [f64; 4],
}

/// A joint query adds the correspondence constraints of every rim, even
/// for a zero position load. The underlying continuous query stays available.
pub struct PlateWithRims<'a> {
    plate: &'a PlateGraph<'a>,
    rules: Vec<RimRule<'a>>,
}

impl RecordedBuild<'_> {
    /// Require a certified Boolean at every difference. This first domain
    /// still excludes builds with ambiguous construction history.
    pub fn plate_graph(&self, output: usize) -> Result<PlateGraph<'_>> {
        let mut moments = Moments::default();
        let graph = self.traversal(output, None, Some(&mut moments))?;
        let body = self.solids()[output]
            .as_brep()
            .ok_or(HistoryError::InvalidResult)?;
        let values = moments.values(body)?;
        Ok(PlateGraph {
            build: self,
            output,
            graph,
            moments,
            values,
        })
    }
}

impl PlateGraph<'_> {
    pub fn values(&self) -> [f64; 4] {
        self.values
    }

    pub fn jvp(&self, direction: &[f64]) -> Result<[f64; 4]> {
        let (states, _) = self.graph.forward(direction, &[])?;
        self.moments.rates(&states)
    }

    pub fn vjp(&self, load: [f64; 4]) -> Result<ParameterPullback<'_>> {
        let mut adj = self.graph.adjoints();
        self.moments.seed(load, &mut adj)?;
        self.graph.reverse(&[], &[], adj)
    }

    /// Only bind final rim stations when the objective needs them.
    pub fn with_rims(&self) -> Result<PlateWithRims<'_>> {
        let rules = self.build.rim_rules(self.output)?;
        if rules.len() != 2 * self.moments.holes.len()
            || rules
                .iter()
                .enumerate()
                .any(|(i, r)| r.rim().created_at != self.moments.holes[i / 2].cut)
        {
            return Err(HistoryError::IncompleteLineage.into());
        }
        Ok(PlateWithRims { plate: self, rules })
    }
}

impl<'a> PlateWithRims<'a> {
    pub fn rules(&self) -> &[RimRule<'a>] {
        &self.rules
    }

    pub fn jvp(&self, direction: &[f64]) -> Result<([f64; 4], Vec<Vec<Vec3>>)> {
        let (states, velocities) = self.plate.graph.forward(direction, &self.rules)?;
        Ok((self.plate.moments.rates(&states)?, velocities))
    }

    pub fn vjp(&self, load: [f64; 4], weights: &[Vec<Vec3>]) -> Result<ParameterPullback<'_>> {
        let mut adj = self.plate.graph.adjoints();
        self.plate.moments.seed(load, &mut adj)?;
        self.plate.graph.reverse(&self.rules, weights, adj)
    }
}

struct Hole {
    cut: usize,
    tool: usize,
    state: State,
}

#[derive(Default)]
pub(super) struct Moments {
    pub(super) stock: State,
    holes: Vec<Hole>,
}

impl Moments {
    pub(super) fn tool(&self, rim: usize) -> usize {
        self.holes[rim / 2].tool
    }

    pub(super) fn values(&self, body: &solidgrad_brep::BRepSolid) -> Result<[f64; 4]> {
        let values = crate::seed::plate::moments(body, None, None)
            .map_err(|_| RimError::UnverifiedMoments)?
            .map(|x| x.real);
        self.verify(values)?;
        Ok(values)
    }
    pub(super) fn cut(
        &mut self,
        build: &RecordedBuild<'_>,
        node: usize,
        parent: usize,
        stock: State,
        tool: (usize, State),
    ) -> Result<()> {
        let (tool, cutter) = tool;
        if let Some(last) = self.holes.last() {
            // A placement between cuts would have to move all prior bores.
            if last.cut != parent {
                return Err(RimError::UnsupportedNode(parent));
            }
        } else {
            self.stock = stock;
        }
        let cut = build.cut(node)?;
        for (rim, z) in cut.rims().iter().zip(stock.caps) {
            let circle = &rim.circle;
            let center = Point3::new(cutter.center.x, cutter.center.y, z);
            if !((circle.center - center).norm() <= Rim::POSITION_TOLERANCE
                && (rim.axial - (z - cutter.center.z)).abs() <= Rim::POSITION_TOLERANCE
                && (circle.radius - cutter.radius).abs() <= Rim::POSITION_TOLERANCE)
            {
                return Err(HistoryError::IncompleteLineage.into());
            }
        }
        self.holes.push(Hole {
            cut: node,
            tool,
            state: cutter,
        });
        Ok(())
    }

    // Each term has volume A h and first moments A h c. The centers
    // share the same midplane. Axial motion of a through tool is free.
    fn sections(&self) -> impl Iterator<Item = (Option<usize>, State, f64)> + '_ {
        std::iter::once((None, self.stock, self.stock.span[0] * self.stock.span[1])).chain(
            self.holes
                .iter()
                .map(|h| (Some(h.tool), h.state, -PI * h.state.radius * h.state.radius)),
        )
    }

    fn center(&self, s: State) -> Vec3 {
        let [lo, hi] = self.stock.caps;
        Vec3::new(s.center.x, s.center.y, lo + (hi - lo) / 2.)
    }

    fn verify(&self, values: [f64; 4]) -> Result<()> {
        let [lo, hi] = self.stock.caps;
        let mut expected = [0.; 4];
        let mut scale = [0.; 4];
        for (_, s, area) in self.sections() {
            let c = self.center(s);
            let v = area * (hi - lo);
            for (k, x) in [v, v * c.x, v * c.y, v * c.z].into_iter().enumerate() {
                expected[k] += x;
                scale[k] += x.abs();
            }
        }
        if !(hi > lo
            && (0..4).all(|i| {
                scale[i].is_finite() && (expected[i] - values[i]).abs() <= 1e-10 * (1. + scale[i])
            }))
        {
            return Err(RimError::UnverifiedMoments);
        }
        Ok(())
    }

    pub(super) fn rates(&self, states: &[State]) -> Result<[f64; 4]> {
        let stock = states[states.len() - 1];
        let [lo, hi] = self.stock.caps;
        let [dl, dh] = stock.caps;
        let mut volume = 0.;
        let mut first = Vec3::default();
        for (tool, s, area) in self.sections() {
            let ds = tool.map_or(stock, |id| states[id]);
            let da = if tool.is_some() {
                -2. * PI * s.radius * ds.radius
            } else {
                ds.span[0] * s.span[1] + ds.span[1] * s.span[0]
            };
            let dc = Vec3::new(ds.center.x, ds.center.y, (dl + dh) / 2.);
            let dv = da * (hi - lo) + area * (dh - dl);
            volume += dv;
            first += self.center(s) * dv + dc * (area * (hi - lo));
        }
        let rates = [volume, first.x, first.y, first.z];
        rates
            .iter()
            .all(|v| v.is_finite())
            .then_some(rates)
            .ok_or(RimError::NonFinite)
    }

    pub(super) fn seed(&self, load: [f64; 4], adj: &mut [State]) -> Result<()> {
        if !load.iter().all(|v| v.is_finite()) {
            return Err(RimError::NonFinite);
        }
        let [w, x, y, z] = load;
        let [lo, hi] = self.stock.caps;
        let output = adj.len() - 1;
        for (tool, s, area) in self.sections() {
            let q = w + Vec3::new(x, y, z).dot(self.center(s));
            let v = area * (hi - lo);
            adj[output].caps[0] += v * z / 2. - area * q;
            adj[output].caps[1] += v * z / 2. + area * q;
            let g = &mut adj[tool.unwrap_or(output)];
            g.center += Vec3::new(x * v, y * v, 0.);
            let da = (hi - lo) * q;
            if tool.is_some() {
                g.radius -= 2. * PI * s.radius * da;
            } else {
                g.span[0] += da * s.span[1];
                g.span[1] += da * s.span[0];
            }
        }
        Ok(())
    }
}
