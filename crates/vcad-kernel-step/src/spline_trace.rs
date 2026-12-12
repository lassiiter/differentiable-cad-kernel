//! Exact spline carriers for sampled STEP edges.
use crate::entities::curves::StepCurve;
use crate::reconstruct::{ChainGeom, ChainPlan, SegEnd, Segment};
use vcad_kernel_geom::{Curve3d, CurveKind, GeometryStore};
use vcad_kernel_math::{Point3, Transform, Vec3};
use vcad_kernel_nurbs::{NurbsCurve, WeightedPoint};
use vcad_kernel_topo::{HalfEdgeId, Topology};

/// The half-edges follow the loop, which can traverse the curve backwards.
#[derive(Debug, Clone)]
pub(crate) struct SplineTrace {
    pub curve: NurbsCurve,
    pub range: (f64, f64),
    pub chain: Vec<HalfEdgeId>,
}

impl Curve3d for SplineTrace {
    fn evaluate(&self, t: f64) -> Point3 {
        self.curve.eval(t)
    }
    fn tangent(&self, t: f64) -> Vec3 {
        self.curve.tangent(t)
    }
    fn domain(&self) -> (f64, f64) {
        (
            self.range.0.min(self.range.1),
            self.range.0.max(self.range.1),
        )
    }
    fn curve_type(&self) -> CurveKind {
        CurveKind::BSpline
    }
    fn clone_box(&self) -> Box<dyn Curve3d> {
        Box::new(self.clone())
    }
}

/// Transform the exact curves behind the STEP reader's sampled edges
/// together with the vertices and surfaces of a copied solid.
pub fn transform_step_curves(store: &mut GeometryStore, transform: &Transform) {
    for curve in &mut store.curves_3d {
        if let Some(trace) =
            (curve.as_mut() as &mut dyn std::any::Any).downcast_mut::<SplineTrace>()
        {
            for pole in &mut trace.curve.control_points {
                pole.point = transform.apply_point(&pole.point);
            }
        }
    }
}

impl SplineTrace {
    pub fn from_curve(
        source: &StepCurve,
        start: Point3,
        end: Point3,
        forward: bool,
    ) -> Option<Self> {
        let curve = match source.resolve() {
            StepCurve::BSpline(c) => NurbsCurve::new(
                c.control_points
                    .iter()
                    .map(|&p| WeightedPoint::new(p, 1.))
                    .collect(),
                c.knots.clone(),
                c.degree,
            ),
            StepCurve::Nurbs(c) => c.clone(),
            _ => return None,
        };
        let (a, b) = source.domain();
        let forward = match source {
            StepCurve::Trimmed(tc) => forward == tc.sense_agreement,
            _ => forward,
        };
        let (a, b) = if forward { (a, b) } else { (b, a) };
        // A STEP EDGE_CURVE often uses a proper subinterval of the
        // spline. Prefer the declared ends, then localize the vertices
        // on the basis instead of walking beyond the trimmed edge.
        let parameter = |p: Point3, guess: f64| {
            let dist = |t| (curve.eval(t) - p).norm();
            if dist(guess) < 1e-8 {
                return Some(guess);
            }
            let (lo, hi) = curve.domain();
            let mut t = (0..=64)
                .map(|i| lo + (hi - lo) * (i as f64 / 64.))
                .min_by(|&x, &y| dist(x).total_cmp(&dist(y)))?;
            for _ in 0..24 {
                let d = curve.tangent(t);
                let r = curve.eval(t) - p;
                if r.norm() < 1e-11 || d.dot(d) <= 1e-28 {
                    break;
                }
                let next = (t - r.dot(d) / d.dot(d)).clamp(lo, hi);
                if next == t {
                    break;
                }
                t = next;
            }
            (dist(t) < 1e-7).then_some(t)
        };
        let range = (parameter(start, a)?, parameter(end, b)?);
        if range.0 == range.1 {
            return None;
        }
        Some(Self {
            curve,
            range,
            chain: Vec::new(),
        })
    }

    // The topology still represents a curved boundary by chords.
    // Keep the lower bound for short arcs and refine strongly curved
    // trims, including closed splines with coincident endpoints.
    pub fn segments(&self, minimum: usize) -> usize {
        let start = self.sample(0, minimum);
        let scale = (1..=minimum)
            .map(|i| (self.sample(i, minimum) - start).norm())
            .fold(0., f64::max);
        let mut n = minimum;
        while n < 144 {
            let mut a = start;
            let mut split = false;
            for i in 1..=n {
                let b = self.sample(i, n);
                let chord = b - a;
                let len2 = chord.dot(chord);
                if len2 > 0. {
                    let offset = self.sample(2 * i - 1, 2 * n) - a;
                    let error = offset - chord * (offset.dot(chord) / len2).clamp(0., 1.);
                    if error.norm() > 1e-4 * scale {
                        split = true;
                        break;
                    }
                }
                a = b;
            }
            if !split {
                break;
            }
            n = (2 * n).min(144);
        }
        n
    }

    pub fn sample(&self, i: usize, n: usize) -> Point3 {
        self.curve
            .eval(self.range.0 + (self.range.1 - self.range.0) * (i as f64 / n as f64))
    }

    // A tool may have edited or replaced vertices since import. Never
    // merge a partial, broken or stale trace, even when slot IDs survive.
    pub fn plan(&self, topo: &Topology) -> Option<ChainPlan> {
        let n = self.chain.len();
        let mut edges = Vec::with_capacity(n);
        let mut vertices = Vec::with_capacity(n + 1);
        let first = topo.half_edges.get(*self.chain.first()?)?;
        let mut prev = None;
        let mut mate = None;
        let mut end = None;
        for &id in &self.chain {
            let h = topo.half_edges.get(id)?;
            let twin = topo.half_edges.get(h.twin?)?;
            if h.loop_id? != first.loop_id? || twin.twin != Some(id) {
                return None;
            }
            if let Some(last) = prev {
                if h.prev != Some(last) || twin.next != mate {
                    return None;
                }
            }
            let dest = topo.half_edges.get(h.next?)?.origin;
            if twin.origin != dest || topo.half_edges.get(twin.next?)?.origin != h.origin {
                return None;
            }
            edges.push(h.edge?);
            vertices.push(h.origin);
            end = Some(dest);
            prev = Some(id);
            mate = h.twin;
        }
        let start = vertices[0];
        let end = end?;
        vertices.push(end);
        for (i, v) in vertices.iter().enumerate() {
            let delta = (topo.vertices.get(*v)?.point - self.sample(i, n)).norm();
            if !delta.is_finite() || delta > 1e-7 {
                return None;
            }
        }
        let closed = start == end;
        if closed {
            vertices.pop();
        }
        Some(ChainPlan {
            edges,
            vertices,
            closed,
            geom: ChainGeom::Spline(Box::new(self.curve.clone()), self.range.1 > self.range.0),
            segments: vec![Segment {
                start: SegEnd::Topo(start),
                end: SegEnd::Topo(end),
            }],
            synth_points: vec![],
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::entities::{parse_edge_curve, parse_vertex_point, write_cartesian_point};
    use crate::{read_step_from_buffer_with_report, write_step_to_buffer};
    use vcad_kernel_primitives::make_cube;

    #[test]
    fn shared_trim_survives_reexport_and_rejects_stale_samples() {
        let data = write_step_to_buffer(&make_cube(10., 10., 10.)).unwrap();
        let file = stepperoni::Parser::parse(&data).unwrap();
        let id = file
            .entities_of_type("EDGE_CURVE")
            .iter()
            .map(|e| e.id)
            .min()
            .unwrap();
        let edge = parse_edge_curve(&file, id).unwrap();
        let a = parse_vertex_point(&file, edge.start_vertex_id)
            .unwrap()
            .point;
        let b = parse_vertex_point(&file, edge.end_vertex_id).unwrap().point;
        let prefix = format!("#{} = LINE(", edge.curve_id);
        let input = String::from_utf8(data).unwrap();
        let old = input.lines().find(|s| s.starts_with(&prefix)).unwrap();
        // The edge occupies just the central third of a degree-one spline.
        let step=input.replace(old,&format!(
      "#10001 = {};\n#10002 = {};\n#{} = B_SPLINE_CURVE_WITH_KNOTS('',1,(#10001,#10002),.UNSPECIFIED.,.F.,.F.,(2,2),(-1.,2.),.UNSPECIFIED.);",
      write_cartesian_point(&(a-(b-a)),""),write_cartesian_point(&(b+(b-a)),""),edge.curve_id));
        let mut bytes = step.into_bytes();
        for _ in 0..3 {
            let mut r = read_step_from_buffer_with_report(&bytes).unwrap();
            assert!(r.report.is_clean());
            let mut solid = r.solids.pop().unwrap();
            let t = &solid.topology;
            assert_eq!(t.edges.len(), 20);
            assert_eq!(t.vertices.len(), 16);
            assert!(t.half_edges.values().all(|h| h.loop_id.is_some()));
            assert_eq!(solid.geometry.curves_3d.len(), 1);
            let trace = (solid.geometry.curves_3d[0].as_ref() as &dyn std::any::Any)
                .downcast_ref::<SplineTrace>()
                .unwrap();
            let (l, h) = trace.domain();
            assert!(l.abs() < 1e-10 && (h - 1.).abs() < 1e-10);
            assert!(trace.plan(t).is_some());
            for k in 0..=9 {
                let p = trace.sample(k, 9);
                assert!((p - a).norm() <= 10. + 1e-9 && (p - b).norm() <= 10. + 1e-9);
            }
            bytes = write_step_to_buffer(&solid).unwrap();
            assert_eq!(
                String::from_utf8_lossy(&bytes)
                    .matches("B_SPLINE_CURVE_WITH_KNOTS")
                    .count(),
                1
            );
            let vertex = t.half_edges[trace.chain[1]].origin;
            solid.topology.vertices[vertex].point.z += 0.125;
            assert!(trace.plan(&solid.topology).is_none());
            let edited = write_step_to_buffer(&solid).unwrap();
            assert!(!String::from_utf8_lossy(&edited).contains("B_SPLINE_CURVE_WITH_KNOTS"));
        }
    }

    #[test]
    fn rational_subinterval_in_both_directions() {
        let c = NurbsCurve::new(
            vec![
                WeightedPoint::new(Point3::new(1., 0., 0.), 1.),
                WeightedPoint::new(Point3::new(1., 1., 0.), 0.5_f64.sqrt()),
                WeightedPoint::new(Point3::new(0., 1., 0.), 1.),
            ],
            vec![0., 0., 0., 1., 1., 1.],
            2,
        );
        assert_eq!(c.curve_type(), CurveKind::BSpline);
        let source = StepCurve::Nurbs(c.clone());
        for (a, b) in [(0.15, 0.77), (0.77, 0.15)] {
            let trace = SplineTrace::from_curve(&source, c.eval(a), c.eval(b), a < b).unwrap();
            assert!((trace.range.0 - a).abs() < 1e-9 && (trace.range.1 - b).abs() < 1e-9);
            let n = trace.segments(9);
            assert!(n > 9 && n <= 144);
            for i in 0..=n {
                let t = a + (b - a) * i as f64 / n as f64;
                assert!((trace.sample(i, n) - c.eval(t)).norm() < 1e-9);
            }
        }
    }
}
