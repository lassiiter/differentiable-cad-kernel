//! Limit the change in area lost to chords when an intersection moves.
//! Only a transverse wall on an open circular cut has the large angular
//! rate near tangency. Keep the projected fan on sub-tolerance arcs.
use std::f64::consts::{PI, TAU};
use solidgrad_geom::{CylinderSurface, GeometryStore, Plane};
use solidgrad_math::{Point3, Vec3};
use solidgrad_topo::{FaceId, HalfEdgeId, Orientation, Topology};

/// A single topology interval normally has a projected fan center.
/// At a shallow opening that fan inherits the high angular velocity
/// of its endpoint. Keep both caps aligned with enough stations for
/// a ruled strip, without changing the underlying topology or STEP.
pub(crate) fn refine_single(t: &Topology, geom: &GeometryStore, wall: FaceId) -> bool {
    let face = &t.faces[wall];
    if !t.split_arc_opening || face.sketch_arc_steps != Some(1) {
        return false;
    }
    let Some(c) = geom.surfaces[face.surface_index]
        .as_any()
        .downcast_ref::<CylinderSurface>()
    else {
        return false;
    };
    let mut edges = t.loop_half_edges(face.outer_loop);
    let (Some(a), Some(b)) = (edges.next(), edges.next()) else {
        return false;
    };
    let point = |e: HalfEdgeId| t.vertices[t.half_edges[e].origin].point;
    let chord = (point(a) - point(b)).norm();
    // Sagitta >= chord²/(8r). Resolve the bend above 10⁻⁷ mm and
    // keep the smallest of four subintervals above the strip builder's
    // 10⁻⁵ rad direction threshold, even at maximum displacement.
    if chord * chord <= 8e-7 * c.radius || chord <= 2e-4 * c.radius {
        return false;
    }
    let neighbor = |e: HalfEdgeId| t.loops[t.half_edges[t.half_edges[e].twin?].loop_id?].face;
    let upright = |e: HalfEdgeId| {
        let id = neighbor(e)?;
        let side = &t.faces[id];
        if side.orientation != Orientation::Forward {
            return None;
        }
        let plane = geom.surfaces[side.surface_index]
            .as_any()
            .downcast_ref::<Plane>()?;
        let d = (plane.origin - c.center).dot(*plane.normal_dir.as_ref());
        if d >= c.radius * (PI / 32.).cos() {
            return Some(true);
        }

        // For sweep u <= π/16 the coarsest projected fan loses area
        // at rate r²/6 * (1-cos(u) + 2*(1-cos(u/2))) <= .501*chord²/4.
        // Translation changes u at 1/s, while the true area changes
        // at the full mouth width. Budget both end fans together to
        // keep their relative contribution below .501*.076/4 < 1%.
        let s = ((c.radius - d) * (c.radius + d)).max(0.).sqrt();
        // The split builder shares one stock plane between the two
        // pieces of the wall. Each has one reversed cutter neighbor.
        let (_, opposite) = t.faces.iter().find(|(i, f)| {
            *i != id
                && f.surface_index == side.surface_index
                && f.orientation == Orientation::Forward
        })?;
        for edge in t.loop_half_edges(opposite.outer_loop) {
            let other = &t.faces[neighbor(edge)?];
            if other.orientation != Orientation::Reversed {
                continue;
            }
            let width = (point(edge) - point(e)).cross(*c.axis.as_ref()).norm();
            let mut sum = chord * chord;
            if other.sketch_arc_steps == Some(1) {
                let mut rail = t.loop_half_edges(other.outer_loop);
                sum += (point(rail.next()?) - point(rail.next()?)).norm_squared();
            }
            return Some(sum > 0.076 * s * width);
        }
        None
    };
    upright(b)
        .or_else(|| upright(edges.nth(1)?))
        .unwrap_or(false)
}

pub(crate) fn crossing(
    t: &Topology,
    geom: &GeometryStore,
    wall: FaceId,
    cap: FaceId,
) -> Option<f64> {
    if !t.split_arc_opening || !t.faces[cap].inner_loops.is_empty() {
        return None;
    }
    let face = &t.faces[wall];
    let n = face.sketch_arc_steps?;
    if t.faces[cap].orientation != Orientation::Forward || (n < 2 && !refine_single(t, geom, wall))
    {
        return None;
    }
    // An intersection walks the retained rim counterclockwise. Both
    // the tool and stock face out, so use the recorded stock face
    // to identify which upright moves along the circle.
    if face.orientation == Orientation::Forward {
        let clip = t.arc_clip?;
        let mut edges = t.loop_half_edges(face.outer_loop);
        let clipped = |e: HalfEdgeId| {
            t.half_edges[e]
                .twin
                .and_then(|p| t.half_edges[p].loop_id)
                .and_then(|l| t.loops[l].face)
                == Some(clip)
        };
        return match (clipped(edges.nth(n)?), clipped(edges.nth(n)?)) {
            (true, false) => Some(1.),
            (false, true) => Some(-1.),
            _ => None,
        };
    }
    // The split construction orders the lower rail, an upright, the
    // upper rail and the other upright. The stock wall is forward,
    // the cutter chord and neighboring sketch walls are reversed.
    let mut edges = t.loop_half_edges(face.outer_loop);
    let forward = |e: HalfEdgeId| {
        t.half_edges[e]
            .twin
            .and_then(|p| t.half_edges[p].loop_id)
            .and_then(|l| t.loops[l].face)
            .is_some_and(|id| t.faces[id].orientation == Orientation::Forward)
    };
    // The lower rail runs clockwise. Displace each midpoint toward
    // the stock end to limit its speed as the opening widens.
    match (forward(edges.nth(n)?), forward(edges.nth(n)?)) {
        (true, false) => Some(-1.),
        (false, true) => Some(1.),
        _ => None,
    }
}

/// Discrete sampling choices for an interior station on a cylinder.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct ChordPair {
    spans: usize,
    upper: f64,
    direction: f64,
}

impl ChordPair {
    fn ceiling(sweep: f64) -> f64 {
        // Consecutive ceilings differ by 5/4. For an original arc with
        // five or more spans the grid rounding alone never crosses a bin.
        let grid = PI / 32.;
        let bin = ((sweep.abs() / grid).log(1.25) - 1e-9).ceil();
        grid * 1.25_f64.powf(bin)
    }

    pub(crate) fn accepts(self, sweep: f64) -> bool {
        Self::ceiling(sweep) == self.upper
    }

    pub(crate) fn for_rail(
        t: &Topology,
        wall: FaceId,
        sweep: f64,
        segments: u32,
        direction: f64,
    ) -> Self {
        let mut pair = Self::new(sweep, segments, direction);
        if t.faces[wall].sketch_arc_steps == Some(1) {
            // Five stations per cap select the two-chain tessellator.
            pair.spans = pair.spans.max(4);
        }
        pair
    }

    pub(crate) fn new(sweep: f64, segments: u32, direction: f64) -> Self {
        let upper = Self::ceiling(sweep);
        // |x| < 0.64 h throughout the bin, so even the longer chord
        // subtends less than one requested angular step.
        let pairs = (0.82 * upper * segments.max(3) as f64 / TAU).ceil() as usize;
        Self {
            spans: 2 * pairs.max(1),
            upper,
            direction,
        }
    }

    // Two angular intervals h+x and h-x miss r²(h - sin h cos x)
    // in area. Hold the parenthesized factor fixed within each bin.
    // Half-angle inversion and a series for h - sin h preserve small
    // displacements and differentiate through the same rule as capture.
    pub(crate) fn offset<S: tang::Scalar>(self, sweep: S) -> S {
        let h = sweep.abs() / S::from_f64(self.spans as f64);
        let h2 = h * h;
        let loss = h
            * h2
            * (S::from_f64(1. / 6.)
                - h2 * (S::from_f64(1. / 120.)
                    - h2 * (S::from_f64(1. / 5040.) - h2 * S::from_f64(1. / 362880.))));
        let limit = self.upper / self.spans as f64;
        let target = S::from_f64(1.125 * limit.powi(3) / 6.);
        let two = S::from_f64(2.);
        S::from_f64(self.direction) * two * ((target - loss) / (two * h.sin())).sqrt().asin()
    }

    pub(crate) fn points(self, center: Point3, axis: Vec3, u: Vec3, sweep: f64) -> Vec<Point3> {
        // Use the same offset on both caps. Reversing an
        // even subdivision preserves the parity of every station.
        let offset = self.offset(sweep);
        (1..self.spans)
            .map(|i| {
                let angle =
                    sweep * (i as f64 / self.spans as f64) + if i % 2 == 1 { offset } else { 0. };
                center + u * angle.cos() + axis.cross(u) * angle.sin()
            })
            .collect()
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn paired_stations_keep_area_and_reverse_with_the_edge() {
        let center = Point3::new(1., -3., 2.);
        for segments in [48, 128, 512] {
            for direction in [-1., 1.] {
                let upper = PI / 32.;
                let rule = ChordPair::new(upper, segments, direction);
                let mut previous = None;
                for f in [0.800001, 0.89, 0.96, 1.] {
                    let theta = upper * f;
                    assert!(rule.accepts(theta));
                    let start = Vec3::x();
                    let end = Vec3::new(theta.cos(), theta.sin(), 0.);
                    let mut points = rule.points(center, Vec3::z(), start, theta);
                    let reverse = rule.points(center, Vec3::z(), end, -theta);
                    for (a, b) in points.iter().zip(reverse.iter().rev()) {
                        assert!((a - b).norm() < 1e-13);
                    }
                    points.insert(0, center + start);
                    points.push(center + end);
                    let mut loss = 0.;
                    for pair in points.windows(2) {
                        let a = pair[0] - center;
                        let b = pair[1] - center;
                        let angle = a.cross(b).z.atan2(a.dot(b));
                        assert!(angle > 0. && angle < TAU / segments as f64);
                        loss += angle - angle.sin();
                    }
                    assert!((loss - previous.unwrap_or(loss)).abs() < 1e-15);
                    previous = Some(loss);
                }
                assert!(!rule.accepts(upper * 0.79999));
                assert!(!rule.accepts(upper * 1.00001));
            }
        }
    }
}
