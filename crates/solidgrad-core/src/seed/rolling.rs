//! Planar fillet motion by automatic differentiation of the builder.
//!
//! The stock's vertex rates come from its moving planes by an implicit
//! solve. [`solidgrad_fillet`] then runs the construction that produced the
//! solid on dual numbers. No blend formula is repeated here. Every replayed
//! surface must reproduce the stored one, so a different builder branch or
//! a later rewrite of the solid is refused instead of mislabeled.

use super::{surfaces_identical, BRepSolid, Plane, SurfDeriv, Vec3, D};
use solidgrad_diff::{solve_vertex_velocity, ConstraintRow};
use solidgrad_fillet::{BlendSurface, EdgeQuery, FilletResult, Stock};
use solidgrad_topo::VertexId;
use std::collections::HashMap;

/// A planar solid whose vertices and walls carry first-order rates.
struct MovingStock {
    points: HashMap<VertexId, tang::Point3<D>>,
    planes: Vec<Plane<D>>,
}

impl Stock<D> for MovingStock {
    fn point(&self, vertex: VertexId) -> tang::Point3<D> {
        self.points[&vertex]
    }
    fn plane(&self, surface: usize) -> Option<Plane<D>> {
        self.planes.get(surface).cloned()
    }
}

fn dual(value: Vec3, rate: Vec3) -> tang::Vec3<D> {
    tang::Vec3::new(
        D::new(value.x, rate.x),
        D::new(value.y, rate.y),
        D::new(value.z, rate.z),
    )
}

fn split(v: tang::Vec3<D>) -> (Vec3, Vec3) {
    (
        Vec3::new(v.x.real, v.y.real, v.z.real),
        Vec3::new(v.x.dual, v.y.dual, v.z.dual),
    )
}

impl MovingStock {
    fn new(stock: &BRepSolid, previous: Option<&[SurfDeriv]>) -> Option<Self> {
        let t = &stock.topology;
        let fixed = SurfDeriv::default();
        let mut walls = Vec::with_capacity(stock.geometry.surfaces.len());
        for (i, surface) in stock.geometry.surfaces.iter().enumerate() {
            let rate = match previous {
                Some(ds) => ds.get(i)?,
                None => &fixed,
            };
            walls.push((surface.as_any().downcast_ref::<Plane>()?, rate));
        }
        let planes = walls
            .iter()
            .map(|(p, rate)| {
                let turn = |d: solidgrad_math::Dir3| {
                    let e = *d.as_ref();
                    tang::Dir3::new_unchecked(dual(e, rate.omega.cross(e)))
                };
                Plane {
                    origin: tang::Point3::from(dual(p.origin.to_vec(), rate.vel)),
                    x_dir: turn(p.x_dir),
                    y_dir: turn(p.y_dir),
                    normal_dir: turn(p.normal_dir),
                }
            })
            .collect();

        // Each corner stays on every wall that meets there.
        let mut rows: HashMap<VertexId, Vec<ConstraintRow>> = HashMap::new();
        for face in t.faces.values() {
            if !face.inner_loops.is_empty() {
                return None;
            }
            let (plane, rate) = walls[face.surface_index];
            let n = *plane.normal_dir.as_ref();
            for v in t.loop_vertices(face.outer_loop) {
                let p = t.vertices[v].point;
                let arm = p - plane.origin;
                let scale = 1. + p.to_vec().norm() + plane.origin.to_vec().norm();
                if n.dot(arm).abs() > 1e-8 * scale {
                    return None;
                }
                rows.entry(v).or_default().push(ConstraintRow {
                    gradient: n,
                    rhs: n.dot(rate.vel + rate.omega.cross(arm)),
                });
            }
        }
        let mut points = HashMap::with_capacity(t.vertices.len());
        for (v, rows) in rows {
            // Walls that separate at a shared corner change the topology.
            let rate = solve_vertex_velocity(&rows).ok()?;
            let p = t.vertices[v].point.to_vec();
            points.insert(v, tang::Point3::from(dual(p, rate)));
        }
        Some(Self { points, planes })
    }

    /// The box builder places its axis with perpendicular walls. That
    /// branch is only differentiable while the walls stay perpendicular.
    fn keeps_wall_angles(&self) -> bool {
        self.planes.iter().enumerate().all(|(i, a)| {
            self.planes[..i]
                .iter()
                .all(|b| a.normal_dir.dot(b.normal_dir).dual.abs() < 1e-10)
        })
    }
}

/// Angular velocity of an orthonormal frame.
fn spin(frame: [tang::Vec3<D>; 3]) -> Vec3 {
    frame.into_iter().fold(Vec3::zeros(), |sum, e| {
        let (e, rate) = split(e);
        sum + e.cross(rate) * 0.5
    })
}

fn rates(surface: &BlendSurface<D>) -> SurfDeriv {
    let mut out = SurfDeriv::default();
    let (origin, a, b) = match surface {
        BlendSurface::Plane(p) => (p.origin, p.x_dir, p.y_dir),
        BlendSurface::Cylinder(c) => {
            out.cyl_r = c.radius.dual;
            (c.center, c.axis, c.ref_dir)
        }
        BlendSurface::Sphere(s) => {
            out.sph_r = s.radius.dual;
            (s.center, s.axis, s.ref_dir)
        }
    };
    let (a, b) = (*a.as_ref(), *b.as_ref());
    out.vel = split(origin.to_vec()).1;
    out.omega = spin([a, b, a.cross(b)]);
    out
}

/// Replay the planar builder that rounds `query` on `stock`. The caller has
/// established that the selection is stable and carries no rate itself.
pub(super) fn derivatives(
    stock: &BRepSolid,
    result: &BRepSolid,
    previous: Option<&[SurfDeriv]>,
    radius: D,
    query: &EdgeQuery,
) -> Option<Vec<SurfDeriv>> {
    #[cfg(feature = "architecture-trace")]
    crate::trace::FILLET_REPLAYS.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    let moving = MovingStock::new(stock, previous)?;
    let blend = if matches!(query, EdgeQuery::All) {
        solidgrad_fillet::fillet_all_edges_of(stock, &moving, radius).ok()?
    } else if let Some(ids) = crate::program::chain_fillet_edges(stock, query, 1., radius.real) {
        let (blend, outcomes) =
            solidgrad_fillet::fillet_plane_chain_edges_of(stock, &moving, &ids, radius);
        if !outcomes.iter().all(FilletResult::is_success) {
            return None;
        }
        blend
    } else {
        let resolved = solidgrad_fillet::resolve_edge_query(stock, query);
        let blend = solidgrad_fillet::fillet_box_edges_of(stock, &moving, &resolved, radius)?;
        if !moving.keeps_wall_angles() {
            return None;
        }
        blend.ok()?
    };
    let stored = &result.geometry.surfaces;
    if stored.len() != blend.surfaces.len()
        || !stored
            .iter()
            .zip(&blend.body.geometry.surfaces)
            .all(|(a, b)| surfaces_identical(a.as_ref(), b.as_ref()))
    {
        return None;
    }
    let out: Vec<_> = blend.surfaces.iter().map(rates).collect();
    out.iter()
        .all(|d| (d.vel + d.omega).norm().is_finite() && (d.cyl_r + d.sph_r).is_finite())
        .then_some(out)
}

#[cfg(test)]
mod tests {
    use super::super::{fillet, local_node_probe, synthesize_param_analytical, Observation};
    use super::*;
    use crate::program::EdgeQuerySpec;
    use crate::{Expr, NodeOp, ProfileSpec, Program, ProgramSpec};
    use std::sync::OnceLock;

    fn p(i: usize) -> Expr {
        Expr::param(i)
    }
    fn c(value: f64) -> Expr {
        Expr::constant(value)
    }
    fn program(nodes: Vec<NodeOp>, num_params: usize) -> Program {
        Program::from_spec(ProgramSpec {
            num_params,
            param_names: vec![],
            output: nodes.len() - 1,
            nodes,
        })
        .unwrap()
    }
    fn round(target: usize, query: EdgeQuerySpec, radius: usize) -> NodeOp {
        NodeOp::EdgeBlend { target, query, size: p(radius), shape: c(1.) }
    }
    fn near(x: f64, y: f64, z: f64) -> EdgeQuerySpec {
        EdgeQuerySpec::Near { point: [c(x), c(y), c(z)] }
    }
    fn along(axis: [f64; 3], tol_deg: f64) -> EdgeQuerySpec {
        EdgeQuerySpec::Direction { axis: axis.map(c), tol_deg: c(tol_deg) }
    }
    fn cube() -> NodeOp {
        NodeOp::Cube { sx: p(0), sy: p(1), sz: p(2) }
    }
    fn seeds(program: &Program, theta: &[f64], k: usize) -> (Vec<crate::seed::Solid>, Vec<SurfDeriv>) {
        let solids = program.build_all_solids(theta).unwrap();
        let cache: Vec<_> = (0..solids.len()).map(|_| OnceLock::new()).collect();
        let (seeding, stats) = synthesize_param_analytical(
            program, theta, &solids, &cache, k, Observation::Output(None), None,
        )
        .unwrap();
        assert_eq!((stats.local_probe_steps, stats.full_fallback_params), (0, 0));
        let body = solids[solids.len() - 1].as_brep().unwrap();
        let rates = super::super::seeding_to_derivs(body, &seeding);
        (solids, rates)
    }
    fn assert_same(a: &[SurfDeriv], b: &[SurfDeriv], tol: f64, label: &str) {
        assert_eq!(a.len(), b.len());
        for (i, (a, b)) in a.iter().zip(b).enumerate() {
            assert!(a.approx_eq(b, tol), "{label} surface {i}: {a:?} {b:?}");
        }
    }

    #[test]
    fn automatic_rates_match_the_closed_forms_on_placed_boxes() {
        for (query, cylinders) in [
            (EdgeQuerySpec::All, 12),
            (along([0., 0., 1.], 5.), 4),
            (near(0., 0., 4.), 1),
        ] {
            let theta = [12., 7., 9., 1.1, 0.3];
            let program = program(
                vec![
                    cube(),
                    NodeOp::Rotate { target: 0, x_deg: c(0.), y_deg: c(0.), z_deg: p(4) },
                    round(1, query, 3),
                ],
                5,
            );
            let solids = program.build_all_solids(&theta).unwrap();
            let [stock, result] = [1, 2].map(|i| solids[i].as_brep().unwrap());
            for k in 0..5 {
                // Rates of the rotated stock, before gauge projection.
                let mut previous = vec![SurfDeriv::default(); 6];
                for (d, s) in previous.iter_mut().zip(&stock.geometry.surfaces) {
                    let plane = s.as_any().downcast_ref::<Plane>().unwrap();
                    let n = *plane.normal_dir.as_ref();
                    if k == 4 {
                        d.omega = Vec3::z() * 1_f64.to_radians();
                        d.vel = d.omega.cross(plane.origin.to_vec());
                    } else if k < 3 && n.dot(plane.origin.to_vec()) > 1e-6 {
                        let (sin, cos) = theta[4].to_radians().sin_cos();
                        let local = [n.x * cos + n.y * sin, n.y * cos - n.x * sin, n.z][k];
                        d.vel = n * local;
                    }
                }
                let radius = D::new(theta[3], if k == 3 { 1. } else { 0. });
                let NodeOp::EdgeBlend { query, .. } = &program.spec().nodes[2] else { unreachable!() };
                let query = query.resolve(&solids[1], &theta, 2).unwrap();
                let closed =
                    fillet::derivatives(stock, result, Some(&previous), radius, cylinders).unwrap();
                let auto = derivatives(stock, result, Some(&previous), radius, &query).unwrap();
                // Compare full material frames, except the plane gauge.
                for (i, (a, b)) in auto.iter().zip(&closed).enumerate() {
                    let surface = result.geometry.surfaces[i].as_any();
                    let n = surface.downcast_ref::<Plane>().map(|p| *p.normal_dir.as_ref());
                    let vel = match n {
                        Some(n) => n.dot(a.vel - b.vel).abs(),
                        None => (a.vel - b.vel).norm(),
                    };
                    let error = vel
                        + (a.omega - b.omega).norm()
                        + (a.cyl_r - b.cyl_r).abs()
                        + (a.sph_r - b.sph_r).abs();
                    assert!(error < 1e-11, "{cylinders} param {k} surface {i}: {error}");
                }
            }
        }
    }

    fn triangle() -> NodeOp {
        NodeOp::Extrude {
            profile: ProfileSpec {
                points: vec![[c(0.), c(0.)], [p(0), c(0.)], [p(1), c(9.)]],
                origin: [c(0.), c(0.), c(0.)],
                x_dir: [c(1.), c(0.), c(0.)],
                y_dir: [c(0.), c(1.), c(0.)],
                segments: vec![],
            },
            direction: [c(0.), c(0.), p(2)],
            holes: vec![],
        }
    }
    fn bracket(query: EdgeQuerySpec) -> Program {
        let t = || p(0);
        program(
            vec![
                NodeOp::Cube { sx: c(40.), sy: c(20.), sz: t() },
                NodeOp::Cube { sx: t(), sy: c(20.), sz: p(1) },
                NodeOp::Union { a: 0, b: 1 },
                round(2, query, 2),
            ],
            3,
        )
    }

    /// These builds had no closed form and used a finite-difference probe.
    #[test]
    fn automatic_rates_match_probes_on_general_planar_stock() {
        let cases = [
            ("mitred rims", program(vec![cube(), round(0, along([1., 1., 0.], 50.), 3)], 4), vec![12., 10., 8., 1.5]),
            ("acute prism", program(vec![triangle(), round(0, along([0., 0., 1.], 5.), 3)], 4), vec![12., 4., 8., 1.]),
            ("all prism edges", program(vec![triangle(), round(0, EdgeQuerySpec::All, 3)], 4), vec![12., 4., 8., 1.]),
            ("outer edge", bracket(near(40., 10., 5.)), vec![5., 30., 2.]),
            ("inner edge", bracket(near(5., 10., 5.)), vec![5., 30., 3.]),
        ];
        for (label, program, theta) in &cases {
            for k in 0..theta.len() {
                let (solids, auto) = seeds(program, theta, k);
                let cache: Vec<_> = (0..solids.len()).map(|_| OnceLock::new()).collect();
                let probe =
                    local_node_probe(program, theta, &solids, &cache, solids.len() - 1, k, 1e-5)
                        .unwrap();
                assert_same(&auto, &probe, 2e-7, &format!("{label} param {k}"));
            }
        }
    }

    /// The box branch assumes right angles. Its value is correct here but a
    /// shear would change the axis offset, so its derivative is refused.
    #[test]
    fn a_box_branch_does_not_differentiate_a_shear() {
        let body = solidgrad_primitives::make_cube(4., 5., 6.);
        let rounded = |query: &EdgeQuery| {
            let resolved = solidgrad_fillet::resolve_edge_query(&body, query);
            solidgrad_fillet::fillet_box_edges_of(&body, &body, &resolved, 1.).unwrap().unwrap().body
        };
        let query = EdgeQuery::Direction { axis: Vec3::z(), tol_deg: 5. };
        let result = rounded(&query);
        let mut rates = vec![SurfDeriv::default(); 6];
        assert!(derivatives(&body, &result, Some(&rates), D::new(1., 1.), &query).is_some());
        for (d, s) in rates.iter_mut().zip(&body.geometry.surfaces) {
            let plane = s.as_any().downcast_ref::<Plane>().unwrap();
            if plane.normal_dir.x.abs() > 0.5 {
                d.omega = Vec3::z();
                d.vel = Vec3::z().cross(plane.origin.to_vec());
            }
        }
        assert!(derivatives(&body, &result, Some(&rates), D::new(1., 0.), &query).is_none());
    }
}
