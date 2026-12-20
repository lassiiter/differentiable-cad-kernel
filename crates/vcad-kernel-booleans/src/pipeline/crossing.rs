//! Interior crossing between two through holes on a round bar.

use super::{BRepSolid, BooleanOp, FaceId};
use vcad_kernel_geom::{CrossingLoop, CylinderSurface, DrillFrame};
use vcad_kernel_math::Point3;

pub(super) struct Cut {
    pub faces: (FaceId, FaceId),
    samples: Vec<Point3>,
    pub oblique: bool,
}

fn cylinder(body: &BRepSolid, i: usize) -> Option<&CylinderSurface> {
    body.geometry.surfaces.get(i)?.as_any().downcast_ref()
}

pub(super) fn classify(a: &BRepSolid, b: &BRepSolid, op: BooleanOp) -> Option<Cut> {
    let [stock, first] = a.topology.transverse_drill?;
    if op != BooleanOp::Difference || a.topology.second_drill.is_some() || a.topology.shallow_drill
    {
        return None;
    }
    let bar = cylinder(a, stock)?;
    let old = cylinder(a, first)?;
    let (new, start, end, drill) = crate::cyl_cyl::detect_simple_cylinder(b)?;
    let mut faces = a
        .topology
        .faces
        .iter()
        .filter(|(_, f)| f.surface_index == first);
    let wall = faces.next()?.0;
    if faces.next().is_some()
        || a.topology.faces.values().any(|f| {
            f.surface_index != first
                && f.surface_index != stock
                && a.geometry.surfaces[f.surface_index]
                    .as_any()
                    .downcast_ref::<vcad_kernel_geom::Plane>()
                    .is_none_or(|p| p.normal_dir.as_ref().cross(*bar.axis.as_ref()).norm() > 1e-12)
        })
    {
        return None;
    }
    let [(lo, _), (hi, _)] = super::bands::caps(a, bar)?;
    let [u, v] = super::transverse::cap_interval(b, drill, &new)?;
    let frame = DrillFrame::new(bar, &new)?;
    if !frame.spans([lo, hi], [start.max(u), end.min(v)]) {
        return None;
    }
    // Both axes lie in sections normal to the bar. The parallelogram of
    // possible overlap must lie wholly inside the outer wall.
    let axis = *bar.axis.as_ref();
    let bound = |c: &CylinderSurface| {
        if c.axis.as_ref().dot(axis).abs() > 1e-14 {
            return None;
        }
        Some(DrillFrame::new(bar, c)?.offset.abs() + c.radius)
    };
    // The distances to both axis lines in the bar section are
    // bounded by the offsets plus the tool radii. Inverting those
    // two projections bounds the farthest corner of the overlap.
    let a = bound(old)?;
    let b = bound(&new)?;
    let cosine = old.axis.as_ref().dot(*new.axis.as_ref()).abs();
    let sine = old.axis.as_ref().cross(*new.axis.as_ref()).norm();
    if !(sine > 1e-4 && a.hypot((b + cosine * a) / sine) < bar.radius - 1e-5) {
        return None;
    }
    let samples = if let Some(path) = CrossingLoop::new(old, &new) {
        let n = super::ssi::ellipse_samples(old.radius.max(new.radius))
            .next_multiple_of(4)
            .max(128);
        (0..n)
            .map(|i| path.jet(std::f64::consts::TAU * i as f64 / n as f64).0)
            .collect()
    } else {
        // Two disjoint rings already go through the ordinary splitter.
        // We can still verify their stations for material transport.
        super::ssi::crossing_cylinders(old, &new)?;
        Vec::new()
    };
    Some(Cut {
        faces: (wall, drill),
        oblique: cosine > 1e-14,
        samples,
    })
}

impl Cut {
    pub fn single(&self) -> bool {
        !self.samples.is_empty()
    }

    pub fn split(&self, body: &mut BRepSolid, surface: usize) -> Option<()> {
        let wall = body.topology.faces.iter().find_map(|(id, f)| {
            if f.surface_index != surface {
                return None;
            }
            let (c, band) = crate::cyl_band::parse_band(body, id)?;
            let heights = |chain: &[(f64, f64)]| {
                chain
                    .iter()
                    .map(|p| p.1)
                    .fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), v| {
                        (l.min(v), h.max(v))
                    })
            };
            let lo = heights(&band.lo).1;
            let hi = heights(&band.hi).0;
            (band.full_wrap
                && self.samples.iter().all(|p| {
                    let z = (*p - c.center).dot(*c.axis.as_ref());
                    lo < z && z < hi
                }))
            .then_some(id)
        })?;
        let patches = crate::cyl_band::split_crossing(body, wall, &self.samples)?;
        (patches.sub_faces.len() == 4).then_some(())
    }
}

impl Cut {
    // Require every adjacent pair of analytic stations to survive as
    // one shared, opposite-use edge. A closed shell alone could have
    // lost a complete ring, or a seam sample during coarse repair.
    pub fn verify(&self, body: &mut BRepSolid) -> Option<()> {
        use super::ssi::IntersectionCurve;
        use crate::split::VertexLookup;
        use std::collections::BTreeSet;

        let t = &body.topology;
        if t.vertices.len() + t.faces.len() + 4 != t.edges.len()
            || t.shells.len() != 1
            || t.faces.values().any(|f| !f.inner_loops.is_empty())
        {
            return None;
        }
        let walls: BTreeSet<_> = t
            .faces
            .values()
            .filter_map(|f| cylinder(body, f.surface_index).map(|_| f.surface_index))
            .collect();
        if walls.len() != 3 {
            return None;
        }
        let mut ids: Vec<_> = walls.iter().copied().collect();
        ids.sort_by(|&i, &j| {
            cylinder(body, j)
                .unwrap()
                .radius
                .total_cmp(&cylinder(body, i).unwrap().radius)
        });
        let (stock, large, small) = (ids[0], ids[1], ids[2]);
        let surface = |h: vcad_kernel_topo::HalfEdgeId| {
            Some(t.faces[t.loops[t.half_edges[h].loop_id?].face?].surface_index)
        };
        let mut edges = BTreeSet::new();
        for (h, e) in &t.half_edges {
            let k = e.twin?;
            let twin = &t.half_edges[k];
            if twin.twin != Some(h) || e.edge? != twin.edge? || t.half_edge_dest(h) != twin.origin {
                return None;
            }
            let (a, b) = (surface(h)?, surface(k)?);
            if a < b && walls.contains(&a) && walls.contains(&b) {
                let (u, v) = (e.origin, twin.origin);
                if !edges.insert((a, b, u.min(v), u.max(v))) {
                    return None;
                }
            }
        }
        for (a, b) in [(stock, large), (stock, small), (large, small)] {
            let mut check = |points: &[Point3]| {
                let lookup = VertexLookup::near(body, 1e-8, points);
                let vertices: Vec<_> = points
                    .iter()
                    .map(|p| lookup.find(body, p))
                    .collect::<Option<_>>()?;
                for (&u, &v) in vertices.iter().zip(vertices.iter().cycle().skip(1)) {
                    if !edges.remove(&(a.min(b), a.max(b), u.min(v), u.max(v))) {
                        return None;
                    }
                }
                Some(())
            };
            if a == large && self.single() {
                check(&self.samples)?;
            } else {
                let IntersectionCurve::TwoSampled(p, q) =
                    super::ssi::crossing_cylinders(cylinder(body, a)?, cylinder(body, b)?)?
                else {
                    return None;
                };
                for ring in [p, q] {
                    check(&ring[..ring.len() - 1])?;
                }
            }
        }
        if !edges.is_empty() {
            return None;
        }
        let t = &mut body.topology;
        t.transverse_drill = Some([stock, large]);
        t.second_drill = Some([stock, small]);
        Some(())
    }
}
