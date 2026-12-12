//! Transverse sections of extrusions with complete ruled spline walls.
//!
//! Projecting a control row along the rulings is affine and exact. A convex
//! planar operand can bound that depth interval if all other planes strictly
//! contain the section hull. Never approximate a cut across a panel here.
use vcad_kernel_geom::{GeometryStore, Plane};
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_nurbs::BSplineSurface;
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{FaceId, HalfEdgeId, Orientation, ShellType, Topology};

use crate::{sew::copy_faces, BooleanOp};

const EPS: f64 = 1e-8;
const CLEAR: f64 = 1e-6;

fn plane(s: &BRepSolid, id: FaceId) -> Option<(Point3, Vec3)> {
    let f = &s.topology.faces[id];
    let p = s.geometry.surfaces[f.surface_index]
        .as_any()
        .downcast_ref::<Plane>()?;
    let mut n = *p.normal_dir.as_ref();
    if f.orientation == Orientation::Reversed {
        n = -n;
    }
    Some((p.origin, n))
}

fn across(t: &Topology, he: HalfEdgeId) -> Option<FaceId> {
    t.loops[t.half_edges[t.half_edges[he].twin?].loop_id?].face
}

#[derive(Clone, Copy)]
struct Cut {
    face: FaceId,
    origin: Point3,
    normal: Vec3,
}

impl Cut {
    fn distance(self, p: Point3) -> f64 {
        (p - self.origin).dot(self.normal)
    }

    fn project(self, p: Point3, delta: Vec3) -> Point3 {
        p - delta * (self.distance(p) / self.normal.dot(delta))
    }

    fn tangent(self, v: Vec3, delta: Vec3) -> Vec3 {
        v - delta * (v.dot(self.normal) / self.normal.dot(delta))
    }
}

struct Prism<'a> {
    source: &'a BRepSolid,
    caps: [FaceId; 2],
    planes: [Cut; 2],
    direction: Vec3,
    hull: Vec<[Point3; 2]>,
}

impl<'a> Prism<'a> {
    fn recognize(s: &'a BRepSolid) -> Option<Self> {
        let t = &s.topology;
        let first = t.faces.values().find(|f| f.bezier_grid.is_some())?;
        let edge = |i| across(t, t.loop_half_edges(first.outer_loop).nth(i)?);
        let caps = [edge(0)?, edge(2)?];
        let (base, bottom) = plane(s, caps[0])?;
        let (end, normal) = plane(s, caps[1])?;
        let patch = s.geometry.surfaces[first.surface_index]
            .as_any()
            .downcast_ref::<BSplineSurface>()?;
        let delta = *patch.control_points.get(patch.n_u)? - patch.control_points[0];
        if delta.norm() <= CLEAR {
            return None;
        }
        let direction = delta.normalize();
        let planes = [
            Cut {
                face: caps[0],
                origin: base,
                normal: bottom,
            },
            Cut {
                face: caps[1],
                origin: end,
                normal,
            },
        ];
        if direction.dot(bottom) >= -1e-12 || direction.dot(normal) <= 1e-12 {
            return None;
        }
        // A previous transverse cut may have shortened every ruling
        // differently. Verify support incidence and parallelism instead
        // of assuming identical offsets between the two control rows.
        let generator = |a: Point3, b: Point3| {
            planes[0].distance(a).abs() <= EPS
                && planes[1].distance(b).abs() <= EPS
                && planes[1].distance(a) < -CLEAR
                && planes[0].distance(b) < -CLEAR
                && (b - a).cross(direction).norm() <= EPS
        };
        let mut hull = Vec::new();
        let mut used = std::collections::HashSet::new();
        for (id, f) in &t.faces {
            // Each changed support must belong to just one patch or cap.
            if !used.insert(f.surface_index) {
                return None;
            }
            if caps.contains(&id) {
                continue;
            }
            if !f.inner_loops.is_empty() || t.loop_len(f.outer_loop) != 4 {
                return None;
            }
            let mut hs: Vec<_> = t.loop_half_edges(f.outer_loop).collect();
            let start = hs.iter().position(|&h| across(t, h) == Some(caps[0]))?;
            hs.rotate_left(start);
            if across(t, hs[2])? != caps[1] {
                return None;
            }
            let p = |i: usize| t.vertices[t.half_edges[hs[i]].origin].point;
            if !generator(p(0), p(3)) || !generator(p(1), p(2)) {
                return None;
            }
            if f.bezier_grid.is_some() {
                let b = s.geometry.surfaces[f.surface_index]
                    .as_any()
                    .downcast_ref::<BSplineSurface>()?;
                if start != 0
                    || b.degree_v != 1
                    || b.n_v != 2
                    || b.n_u < 2
                    || b.knots_v != [0., 0., 1., 1.]
                {
                    return None;
                }
                let (a, c) = b.control_points.split_at(b.n_u);
                if (a[0] - p(0)).norm() > EPS
                    || (a[b.n_u - 1] - p(1)).norm() > EPS
                    || (c[0] - p(3)).norm() > EPS
                    || (c[b.n_u - 1] - p(2)).norm() > EPS
                    || a.iter().zip(c).any(|(&u, &v)| !generator(u, v))
                {
                    return None;
                }
                hull.extend(a.iter().zip(c).map(|(&u, &v)| [u, v]));
            } else {
                let (origin, n) = plane(s, id)?;
                if (0..4).any(|i| (p(i) - origin).dot(n).abs() > EPS) {
                    return None;
                }
                hull.push([p(0), p(3)]);
                hull.push([p(1), p(2)]);
            }
        }
        Some(Self {
            source: s,
            caps,
            planes,
            direction,
            hull,
        })
    }

    // Intersect one generator with the convex stock to find the candidate
    // entering and leaving faces. Then certify the same interval ordering
    // for every control point. Each half-space test is affine in the
    // starting point, so the entire profile satisfies the same constraints.
    fn overlap(&self, stock: &BRepSolid) -> Option<[Option<Cut>; 2]> {
        let t = &stock.topology;
        let mut planes = Vec::new();
        let mut cuts = [None, None];
        let [seed, end] = *self.hull.first()?;
        let mut range = [0., (end - seed).dot(self.direction)];
        for (id, f) in &t.faces {
            let (origin, normal) = plane(stock, id)?;
            let cut = Cut {
                face: id,
                origin,
                normal,
            };
            if !f.inner_loops.is_empty() || t.vertices.values().any(|v| cut.distance(v.point) > EPS)
            {
                return None;
            }
            planes.push(cut);
            let rate = self.direction.dot(normal);
            if rate.abs() <= 1e-12 {
                continue;
            }
            let at = -cut.distance(seed) / rate;
            if rate < 0. && at > range[0] {
                range[0] = at;
                cuts[0] = Some(cut);
            } else if rate > 0. && at < range[1] {
                range[1] = at;
                cuts[1] = Some(cut);
            }
        }
        if cuts.iter().all(Option::is_none) || range[1] <= range[0] {
            return None;
        }
        for &ends in &self.hull {
            let mut clipped = ends;
            for i in 0..2 {
                if let Some(cut) = cuts[i] {
                    if cut.distance(ends[i]) < CLEAR {
                        return None;
                    }
                    clipped[i] = cut.project(ends[i], self.direction);
                }
                if planes.iter().any(|q| {
                    cuts[i].map(|c| c.face) != Some(q.face) && q.distance(clipped[i]) >= -CLEAR
                }) {
                    return None;
                }
            }
            if (clipped[1] - clipped[0]).dot(self.direction) < CLEAR {
                return None;
            }
        }
        Some(cuts)
    }

    fn section(&self, cuts: [Option<Cut>; 2]) -> Option<BRepSolid> {
        let mut s = self.source.clone();
        for v in s.topology.vertices.values_mut() {
            let j = match self
                .planes
                .map(|plane| plane.distance(v.point).abs() <= EPS)
            {
                [true, false] => 0,
                [false, true] => 1,
                _ => return None,
            };
            if let Some(cut) = cuts[j] {
                v.point = cut.project(v.point, self.direction);
            }
        }
        for (id, f) in &s.topology.faces {
            let surface = &mut s.geometry.surfaces[f.surface_index];
            if let Some(i) = self.caps.iter().position(|&c| c == id) {
                if let Some(cut) = cuts[i] {
                    // Project the old cap axes too. Their cross product
                    // keeps the original winding, even on a mirrored cut.
                    let cap = surface.as_any().downcast_ref::<Plane>()?;
                    *surface = Box::new(Plane::new(
                        cut.project(cap.origin, self.direction),
                        cut.tangent(*cap.x_dir.as_ref(), self.direction),
                        cut.tangent(*cap.y_dir.as_ref(), self.direction),
                    ));
                }
            } else if f.bezier_grid.is_some() {
                let mut b = surface.as_any().downcast_ref::<BSplineSurface>()?.clone();
                for (row, cut) in b.control_points.chunks_mut(b.n_u).zip(cuts) {
                    if let Some(c) = cut {
                        for p in row {
                            *p = c.project(*p, self.direction);
                        }
                    }
                }
                *surface = Box::new(b);
            }
        }
        Some(s)
    }
}

// Move the cut cap's loops onto the planar stock face. Its outer loop
// is the opening. Any inner loops bound islands of the stock plane.
// Keeping all original twins preserves the chart of every patch edge.
fn assemble(
    stock: Option<&BRepSolid>,
    parts: Vec<(BRepSolid, Vec<(FaceId, FaceId)>)>,
    reverse: bool,
) -> Option<BRepSolid> {
    let mut t = Topology::new();
    let mut g = GeometryStore::new();
    let ids = |s: &BRepSolid| s.topology.faces.keys().collect::<Vec<_>>();
    let stock_faces = stock.map(|s| copy_faces(s, &ids(s), false, &mut t, &mut g));
    for (part, joins) in parts {
        let map = copy_faces(&part, &ids(&part), reverse, &mut t, &mut g);
        for (end, host) in joins {
            let cap = t.faces.remove(map[&end])?;
            let face = stock_faces.as_ref()?[&host];
            t.add_inner_loop(face, cap.outer_loop);
            if !cap.inner_loops.is_empty() {
                // These rings ran backwards around the removed cap. Reverse
                // the cap frame to follow their winding as outer boundaries.
                // Retain its orientation flag, including a cutter reversal.
                let surface = &mut g.surfaces[cap.surface_index];
                let p = surface.as_any().downcast_ref::<Plane>()?;
                *surface = Box::new(Plane::new(p.origin, *p.x_dir.as_ref(), -*p.y_dir.as_ref()));
                for island in cap.inner_loops {
                    t.add_face(island, cap.surface_index, cap.orientation);
                }
            }
        }
    }
    let faces = t.faces.keys().collect();
    let shell = t.add_shell(faces, ShellType::Outer);
    let solid_id = t.add_solid(shell);
    Some(BRepSolid {
        topology: t,
        geometry: g,
        solid_id,
    })
}

pub(crate) fn transverse_cut(a: &BRepSolid, b: &BRepSolid, op: BooleanOp) -> Option<BRepSolid> {
    let (prism, stock, first) = if let Some(p) = Prism::recognize(a) {
        (p, b, true)
    } else {
        (Prism::recognize(b)?, a, false)
    };
    let cuts = prism.overlap(stock)?;
    if op == BooleanOp::Intersection {
        return prism.section(cuts);
    }
    if op == BooleanOp::Difference && !first {
        let joins = prism
            .caps
            .into_iter()
            .zip(cuts)
            .filter_map(|(id, cut)| Some((id, cut?.face)))
            .collect();
        return assemble(Some(stock), vec![(prism.section(cuts)?, joins)], true);
    }
    let union = op == BooleanOp::Union;
    let mut parts = Vec::new();
    for (i, cut) in cuts.into_iter().enumerate() {
        if let Some(c) = cut {
            let joins = if union {
                vec![(prism.caps[1 - i], c.face)]
            } else {
                Vec::new()
            };
            let mut ends = [None, None];
            ends[1 - i] = Some(c);
            parts.push((prism.section(ends)?, joins));
        }
    }
    if !union && parts.len() == 1 {
        return Some(parts.pop()?.0);
    }
    assemble(union.then_some(stock), parts, false)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::boolean_op_reported_exact;
    use vcad_kernel_primitives::make_cube;
    use vcad_kernel_sketch::{extrude, SketchProfile};

    #[test]
    fn parallel_sections_keep_panel_twins_and_reject_side_crossings() {
        let profile = SketchProfile::circle(Point3::new(12., 10., -2.), Vec3::z(), 4., 2);
        let p = extrude(&profile, Vec3::new(4., 3., 12.)).unwrap();
        let stock = make_cube(30., 25., 7.);
        for op in [
            BooleanOp::Intersection,
            BooleanOp::Difference,
            BooleanOp::Union,
        ] {
            for (a, b) in [(&p, &stock), (&stock, &p)] {
                let (crate::BooleanResult::BRep(s), report) =
                    boolean_op_reported_exact(a, b, op, 64).unwrap();
                assert!(report.reason.is_none());
                let t = &s.topology;
                assert!(t.half_edges.values().all(|h| h.twin.is_some()));
                assert!(t.faces.values().any(|f| f.bezier_grid.is_some()));
                for (id, f) in &t.faces {
                    if f.bezier_grid.is_some() {
                        for (i, he) in t.loop_half_edges(f.outer_loop).enumerate() {
                            assert_eq!(t.bezier_side(he), Some((id, i, false)));
                        }
                    }
                }
            }
        }
        let narrow = make_cube(15., 25., 7.);
        assert!(transverse_cut(&p, &narrow, BooleanOp::Intersection).is_none());
        assert!(boolean_op_reported_exact(&p, &narrow, BooleanOp::Intersection, 64).is_err());
    }

    #[test]
    fn annular_cutter_leaves_consistently_wound_islands() {
        use std::collections::HashSet;
        use vcad_kernel_sketch::extrude_with_holes;
        use vcad_kernel_tessellate::{frozen::capture_plan, TessellationParams};
        let ring = |r| SketchProfile::circle(Point3::new(12., 10., -2.), Vec3::z(), r, 2);
        let tool =
            extrude_with_holes(&ring(6.), &[ring(3.).segments], Vec3::new(4., 3., 12.)).unwrap();
        for h in [7., 18.] {
            let stock = make_cube(30., 25., h);
            let s = transverse_cut(&stock, &tool, BooleanOp::Difference).unwrap();
            let plan = capture_plan(&s, &TessellationParams::default()).unwrap();
            let mut directed = HashSet::new();
            for &[a, b, c] in &plan.triangles {
                for edge in [(a, b), (b, c), (c, a)] {
                    assert!(directed.insert(edge));
                }
            }
            assert!(!directed.is_empty());
            assert!(directed.iter().all(|&(a, b)| directed.contains(&(b, a))));
        }
    }

    #[test]
    fn transverse_caps_follow_the_stock_plane_over_the_whole_rim() {
        use vcad_kernel_math::Transform;
        let profile = SketchProfile::circle(Point3::new(12., 10., -6.), Vec3::z(), 4., 2);
        let p = extrude(&profile, Vec3::new(4., 3., 22.)).unwrap();
        let mut stock = make_cube(30., 25., 7.);
        let transform = Transform::rotation_y(0.16);
        for v in stock.topology.vertices.values_mut() {
            v.point = transform.apply_point(&v.point);
        }
        for s in &mut stock.geometry.surfaces {
            *s = s.transform(&transform);
        }
        let (crate::BooleanResult::BRep(s), report) =
            boolean_op_reported_exact(&stock, &p, BooleanOp::Intersection, 64).unwrap();
        assert!(report.reason.is_none());
        let n = Vec3::new(0.16_f64.sin(), 0., 0.16_f64.cos());
        let mut panels = 0;
        for f in s
            .topology
            .faces
            .values()
            .filter(|f| f.bezier_grid.is_some())
        {
            let b = s.geometry.surfaces[f.surface_index]
                .as_any()
                .downcast_ref::<BSplineSurface>()
                .unwrap();
            for (j, row) in b.control_points.chunks(b.n_u).enumerate() {
                for point in row {
                    assert!(((*point - Point3::origin()).dot(n) - 7. * j as f64).abs() < 1e-10);
                }
            }
            panels += 1;
        }
        assert!(panels > 0);
    }

    #[test]
    fn clip_again_after_cutting_the_rulings_to_unequal_lengths() {
        use vcad_kernel_math::Transform;
        let profile = SketchProfile::circle(Point3::new(12., 10., -6.), Vec3::z(), 4., 2);
        let p = extrude(&profile, Vec3::new(4., 3., 22.)).unwrap();
        let mut tilted = make_cube(30., 25., 9.);
        let rotate = Transform::rotation_y(0.16);
        for v in tilted.topology.vertices.values_mut() {
            v.point = rotate.apply_point(&v.point);
        }
        for s in &mut tilted.geometry.surfaces {
            *s = s.transform(&rotate);
        }
        // The second stock raises the lower rim to z=0 and retains the sloping top.
        let first = transverse_cut(&p, &tilted, BooleanOp::Intersection).unwrap();
        let upright = make_cube(30., 25., 12.);
        let mut second = transverse_cut(&first, &upright, BooleanOp::Intersection).unwrap();
        let prism = Prism::recognize(&second).unwrap();
        assert!(prism
            .hull
            .iter()
            .all(|[a, b]| a.z.abs() < EPS && b.z > 4. && b.z < 10.));
        let stock = make_cube(30., 25., 3.);
        // Flush lower contact is deliberately outside the strict section path.
        assert!(transverse_cut(&second, &stock, BooleanOp::Intersection).is_none());
        // Perturb just one interior control within the lower plane. The
        // corners still match, but this wall is no longer prismatic.
        let f = second
            .topology
            .faces
            .values()
            .find(|f| f.bezier_grid.is_some())
            .unwrap();
        let surface = &mut second.geometry.surfaces[f.surface_index];
        let mut b = surface
            .as_any()
            .downcast_ref::<BSplineSurface>()
            .unwrap()
            .clone();
        b.control_points[2].x += 1e-3;
        *surface = Box::new(b);
        assert!(Prism::recognize(&second).is_none());
    }
}
