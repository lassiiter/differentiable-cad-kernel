//! Circular section swept in the normal plane of a helix.
mod clearance;

use crate::SweepError;
use rustc_hash::FxHashMap;
use std::f64::consts::TAU;
use tang::{Dual, Scalar};
use vcad_kernel_geom::{GeometryStore, Plane};
use vcad_kernel_math::{Point3, Vec3};
use vcad_kernel_nurbs::BSplineSurface;
use vcad_kernel_primitives::BRepSolid;
use vcad_kernel_topo::{HalfEdgeId, Orientation, ShellType, Topology, VertexId};

type D = Dual<f64>;
const N: usize = 8;
const DEG: usize = 9;

fn d(x: f64) -> D {
    D::new(x, 0.)
}

// Degree-nine Hermite interpolant of (cos, sin). Match derivatives 0..4
// at each end by inverting the forward differences of Bezier controls.
// The scalar interpolation error on a span <= pi/4 is <= (pi/8)^10 / 10!.
fn arc(angle: D, span: D) -> [(D, D); DEG + 1] {
    std::array::from_fn(|i| {
        let (k, start, step) = if i <= DEG / 2 {
            (i, angle, span)
        } else {
            (DEG - i, angle + span, -span)
        };
        let (mut y, mut x) = start.sin_cos();
        let (mut cx, mut cy) = (x, y);
        for j in 0..k {
            let a = step * d((k - j) as f64 / ((j + 1) * (DEG - j)) as f64);
            (x, y) = (-a * y, a * x);
            cx += x;
            cy += y;
        }
        (cx, cy)
    })
}

/// Shared dual construction for the primal solid and the Jacobian of
/// its spline control nets. The discrete panel count is locally frozen.
pub struct TubePanels {
    r: D,
    radius: D,
    q: D,
    height: D,
    s: D,
    b: D,
    count: usize,
}

impl TubePanels {
    /// Use height and signed turn count as the independent path parameters.
    pub fn new(r: D, radius: D, height: D, turns: D) -> Result<Self, SweepError> {
        let q = d(TAU) * turns;
        let run = radius * q;
        let length = (run * run + height * height).sqrt();
        if ![r, radius, height, turns, length]
            .iter()
            .all(|x| x.real.is_finite())
            || r.real <= 0.
            || radius.real <= 0.
            || length.real <= 0.
            || r.real * radius.real * q.real * q.real >= length.real * length.real
            || (height.real == 0. && turns.real.abs() >= 1.)
        {
            return Err(SweepError::InvalidProfile(
                "invalid helix dimensions or singular tube".into(),
            ));
        }
        // Local regularity does not rule out two distinct sections
        // meeting on adjacent turns. Leave a relative margin for the
        // degree-nine approximation (see arc) and roundoff near contact.
        if let Some(limit) = clearance::turn_limit(radius.real, height.real, turns.real) {
            let ratio = r.real / radius.real;
            if ratio + 1e-8 * (1. + ratio) >= limit {
                return Err(SweepError::InvalidProfile(
                    "helical tube sections intersect or lack clearance".into(),
                ));
            }
        }
        // Extra span keeps ordinary whole and half turns away from a
        // topology change without exceeding the interpolation bound.
        let count = (turns.real.abs() * N as f64).round() as usize;
        if count >= (u32::MAX as usize / (4 * N)) {
            return Err(SweepError::InvalidProfile("too many helix panels".into()));
        }
        Ok(Self {
            r,
            radius,
            height,
            q,
            s: run / length,
            b: height / length,
            count: count + 1,
        })
    }

    /// Control points in B-rep surface order, u varying fastest.
    pub fn nets(&self) -> impl Iterator<Item = Vec<[D; 3]>> + '_ {
        let span = self.q / d(self.count as f64);
        let du = d(TAU / N as f64);
        (0..self.count).flat_map(move |j| {
            let path = arc(span * d(j as f64), span);
            (0..N).map(move |i| {
                let section = arc(du * d(i as f64), du);
                let mut net = Vec::with_capacity((DEG + 1).pow(2));
                for (k, (cv, sv)) in path.into_iter().enumerate() {
                    let t = d((j * DEG + k) as f64 / (DEG * self.count) as f64);
                    for (cu, su) in section {
                        // C(t) + r(cos(u) e_radial + sin(u) T x e_radial).
                        let a = self.radius + self.r * cu;
                        let b = self.b * self.r * su;
                        net.push([
                            a * cv - b * sv,
                            a * sv + b * cv,
                            self.height * t - self.s * self.r * su,
                        ]);
                    }
                }
                net
            })
        })
    }

    /// Centers and unit tangents at the two caps, in surface order.
    pub fn ends(&self) -> [([D; 3], [D; 3]); 2] {
        [d(0.), d(1.)].map(|t| {
            let (sn, cs) = (self.q * t).sin_cos();
            (
                [self.radius * cs, self.radius * sn, self.height * t],
                [-self.s * sn, self.s * cs, self.b],
            )
        })
    }
}

/// Construct a circular tube with clamped spline panels and planar caps.
/// Segment hints refine the mesh independently of the exported surface.
pub fn helical_tube(
    r: f64,
    radius: f64,
    height: f64,
    turns: f64,
    profile_segments: u32,
    path_segments: u32,
) -> Result<BRepSolid, SweepError> {
    let p = TubePanels::new(d(r), d(radius), d(height), d(turns))?;
    let mut topo = Topology::new();
    let mut geom = GeometryStore::new();
    let mut faces = Vec::new();
    let mut edges = FxHashMap::<(VertexId, VertexId), HalfEdgeId>::default();
    let mut add = |topo: &mut Topology, verts: &[VertexId], surface, grid| {
        let hes: Vec<_> = verts.iter().map(|&v| topo.add_half_edge(v)).collect();
        let ring = topo.add_loop(&hes);
        let face = topo.add_face(ring, surface, Orientation::Forward);
        topo.faces[face].bezier_grid = grid;
        topo.faces[face].helical_panel = grid.is_some();
        faces.push(face);
        for he in hes {
            let a = topo.half_edges[he].origin;
            let b = topo.half_edge_dest(he);
            if let Some(twin) = edges.remove(&(b, a)) {
                topo.add_edge(he, twin);
            } else {
                edges.insert((a, b), he);
            }
        }
    };
    let grid = [
        (profile_segments.div_ceil(N as u32), N as u32),
        (path_segments.div_ceil(p.count as u32), N as u32),
    ];
    let knots = [vec![0.; DEG + 1], vec![1.; DEG + 1]].concat();
    let mut rings = Vec::new();
    for (k, net) in p.nets().enumerate() {
        let (j, i) = (k / N, k % N);
        let cp: Vec<_> = net
            .into_iter()
            .map(|[x, y, z]| Point3::new(x.real, y.real, z.real))
            .collect();
        if i == 0 {
            rings.push(Vec::with_capacity(N));
        }
        rings[j].push(topo.add_vertex(cp[0]));
        if j + 1 == p.count {
            if i == 0 {
                rings.push(Vec::with_capacity(N));
            }
            rings[j + 1].push(topo.add_vertex(cp[DEG * (DEG + 1)]));
        }
        geom.add_surface(Box::new(BSplineSurface::new(
            cp,
            DEG + 1,
            DEG + 1,
            knots.clone(),
            knots.clone(),
            DEG,
            DEG,
        )));
    }
    for j in 0..p.count {
        for i in 0..N {
            let next = (i + 1) % N;
            let verts = [
                rings[j][i],
                rings[j][next],
                rings[j + 1][next],
                rings[j + 1][i],
            ];
            add(&mut topo, &verts, j * N + i, Some(grid));
        }
    }
    for (i, ([x, y, z], [tx, ty, tz])) in p.ends().into_iter().enumerate() {
        let radial = Vec3::new(x.real / radius, y.real / radius, 0.);
        let tangent = Vec3::new(tx.real, ty.real, tz.real);
        let mut verts = rings[i * p.count].clone();
        let normal = if i == 0 {
            verts.reverse();
            -tangent
        } else {
            tangent
        };
        let cap = Plane::new(
            Point3::new(x.real, y.real, z.real),
            radial,
            normal.cross(radial),
        );
        add(&mut topo, &verts, geom.add_surface(Box::new(cap)), None);
    }
    debug_assert!(edges.is_empty());
    let shell = topo.add_shell(faces, ShellType::Outer);
    let solid_id = topo.add_solid(shell);
    Ok(BRepSolid {
        topology: topo,
        geometry: geom,
        solid_id,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use vcad_kernel_tessellate::frozen::{capture_plan, evaluate_plan, NodeRecipe};
    use vcad_kernel_tessellate::TessellationParams;

    #[test]
    fn signed_helix_and_straight_limit_close_and_track_disk_integral() {
        for (height, turns) in [(12., 2.), (7., -1.25), (-3., 0.)] {
            let body = helical_tube(1., 8., height, turns, 6, 16).unwrap();
            assert!(body.topology.half_edges.values().all(|h| h.twin.is_some()));
            let plan = capture_plan(&body, &TessellationParams::from_segments(64)).unwrap();
            assert!(plan
                .nodes
                .iter()
                .all(|r| matches!(r, NodeRecipe::SurfaceUv { .. })));
            let mesh = evaluate_plan(&body, &plan).unwrap();
            assert_eq!(mesh.open_edge_count(), 0);
            let volume = std::f64::consts::PI * height.hypot(TAU * turns * 8.);
            assert!((mesh.volume() / volume - 1.).abs() < 0.004);
        }
    }

    #[test]
    fn singular_or_collapsed_tube_is_rejected() {
        for (r, height, turns) in [(0., 12., 2.), (1., 0., 0.), (10., 6., 1.), (1., 0., 2.)] {
            assert!(helical_tube(r, 8., height, turns, 6, 16).is_err());
        }
    }
}
