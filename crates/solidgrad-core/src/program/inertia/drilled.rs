//! One O(nodes) weighted reverse pass for continuous centroidal inertia of
//! certified rectangular and vertically rounded plates with independent
//! cylindrical through bores, blind/stepped coaxial cavities, bore rim
//! finishes, single-edge exterior blends and eight-segment perimeter cap
//! chains, under arbitrary 3D `Rotate` / `RotateAxis` poses and distant
//! translations (`InertiaFrame`).
//!
//! Binding validates all scalar expressions and motion-admissibility
//! constraints (parallelism, rigid stock triad, equal vertical corner rates,
//! coplanar tie safety) independently of downstream inertia weights, then
//! precomputes compact local partial derivatives so each `reverse(weights)`
//! call performs one reverse DAG traversal and one scalar pullback.

use super::super::{
    linear::{Linearization, Value},
    rotation::{euler, Columns},
    traversal::Traversal,
    EdgeQuerySpec, NodeOp, Program,
};
use crate::diff::inertia_frame::CenteredSection;
use crate::seed::{
    chamfer,
    plate::drilled_inertia::{
        piece_bore, piece_bore_rim, piece_box, piece_corners, piece_drilled_chain,
        piece_exterior_blend, LocalPiece,
    },
    rodrigues_frame, surface_ref_point, surfaces_identical,
};
use solidgrad::Solid;
use solidgrad_brep::BRepSolid;
use solidgrad_geom::{ConeSurface, CylinderSurface, Plane, SurfaceKind, TorusSurface};
use solidgrad_math::{Point3, Vec3};
use std::collections::HashSet;
use tang::Dual;

const EPS: f64 = 1e-10;
type D = Dual<f64>;
type Triple = [Value; 3];

#[derive(Clone, Copy, Default)]
struct SurfCot {
    vel: Vec3,
    omega: Vec3,
    cyl_r: f64,
    torus_min: f64,
}

impl SurfCot {
    #[inline]
    fn accumulate(&mut self, other: Self) {
        self.vel += other.vel;
        self.omega += other.omega;
        self.cyl_r += other.cyl_r;
        self.torus_min += other.torus_min;
    }

    #[inline]
    fn finite(self) -> bool {
        [self.vel.x, self.vel.y, self.vel.z, self.omega.x, self.omega.y, self.omega.z, self.cyl_r, self.torus_min]
            .into_iter()
            .all(f64::is_finite)
    }
}

#[inline]
fn push3(seeds: &mut Vec<(Value, f64)>, slots: Triple, g: Vec3) {
    seeds.extend(slots.into_iter().zip([g.x, g.y, g.z]));
}

#[inline]
fn c_dual(x: f64) -> D {
    D::new(x, 0.0)
}

#[inline]
fn d_dual(x: f64) -> D {
    D::new(x, 1.0)
}

#[inline]
fn add10(acc: &mut [f64; 10], v: [f64; 10], sign: f64) {
    for (a, x) in acc.iter_mut().zip(v) {
        *a += sign * x;
    }
}

#[inline]
fn dot10(a: &[f64; 10], b: &[f64; 10]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

/// Symbolic linear combination helper over `Linearization`.
fn lin_scale(scalars: &mut Linearization, v: Value, coeff: f64) -> Value {
    if v.slot == 0 || coeff == 0.0 {
        Value::constant(0.0)
    } else if coeff == 1.0 {
        v
    } else {
        scalars.mul(v, Value::constant(coeff))
    }
}

fn lin_add3(scalars: &mut Linearization, a: Value, b: Value, c: Value) -> Value {
    let ab = if a.slot == 0 {
        b
    } else if b.slot == 0 {
        a
    } else {
        scalars.add(a, b)
    };
    if ab.slot == 0 {
        c
    } else if c.slot == 0 {
        ab
    } else {
        scalars.add(ab, c)
    }
}

fn lin_dot(scalars: &mut Linearization, v: Triple, n: Vec3) -> Value {
    let x = lin_scale(scalars, v[0], n.x);
    let y = lin_scale(scalars, v[1], n.y);
    let z = lin_scale(scalars, v[2], n.z);
    lin_add3(scalars, x, y, z)
}

fn lin_vec_add(scalars: &mut Linearization, a: Triple, b: Triple) -> Triple {
    [0, 1, 2].map(|k| {
        if a[k].slot == 0 {
            b[k]
        } else if b[k].slot == 0 {
            a[k]
        } else {
            scalars.add(a[k], b[k])
        }
    })
}

fn lin_vec_sub(scalars: &mut Linearization, a: Triple, b: Triple) -> Triple {
    [0, 1, 2].map(|k| {
        if a[k].slot == b[k].slot {
            Value::constant(0.0)
        } else if b[k].slot == 0 {
            a[k]
        } else {
            scalars.sub(a[k], b[k])
        }
    })
}

fn lin_vec_scale(scalars: &mut Linearization, s: Value, n: Vec3) -> Triple {
    [
        lin_scale(scalars, s, n.x),
        lin_scale(scalars, s, n.y),
        lin_scale(scalars, s, n.z),
    ]
}

fn lin_cross_const(scalars: &mut Linearization, v: Triple, n: Vec3) -> Triple {
    // v × n = (v.y n.z - v.z n.y, v.z n.x - v.x n.z, v.x n.y - v.y n.x)
    let pair = |scalars: &mut Linearization, a: Value, ca: f64, b: Value, cb: f64| {
        let ta = lin_scale(scalars, a, ca);
        let tb = lin_scale(scalars, b, cb);
        if ta.slot == 0 && tb.slot == 0 {
            Value::constant(0.0)
        } else if tb.slot == 0 {
            ta
        } else if ta.slot == 0 {
            scalars.sub(Value::constant(0.0), tb)
        } else {
            scalars.sub(ta, tb)
        }
    };
    [
        pair(scalars, v[1], n.z, v[2], n.y),
        pair(scalars, v[2], n.x, v[0], n.z),
        pair(scalars, v[0], n.y, v[1], n.x),
    ]
}

fn lin_cols_apply(scalars: &mut Linearization, cols: Columns, v: Triple) -> Triple {
    // R * v = cols[0]*v[0] + cols[1]*v[1] + cols[2]*v[2]
    let [c0, c1, c2] = cols.0;
    let r0 = [c0.x, c1.x, c2.x];
    let r1 = [c0.y, c1.y, c2.y];
    let r2 = [c0.z, c1.z, c2.z];
    [
        lin_dot(scalars, v, Vec3::new(r0[0], r0[1], r0[2])),
        lin_dot(scalars, v, Vec3::new(r1[0], r1[1], r1[2])),
        lin_dot(scalars, v, Vec3::new(r2[0], r2[1], r2[2])),
    ]
}

/// True iff scalar `v` has identically zero gradient across all parameters.
/// Zero-cost when `v.slot == 0` (the common structural case).
fn scalar_zero_grad(scalars: &Linearization, v: Value) -> bool {
    v.slot == 0 || scalars.reverse(&[(v, 1.0)]).iter().all(|g| g.abs() <= EPS)
}

fn vec3_zero_grad(scalars: &Linearization, v: Triple) -> bool {
    v.into_iter().all(|c| scalar_zero_grad(scalars, c))
}

fn cross_zero_grad(scalars: &mut Linearization, a: Triple, b: Triple, n: Vec3) -> bool {
    let diff = lin_vec_sub(scalars, a, b);
    if diff.iter().all(|c| c.slot == 0) {
        return true;
    }
    let cr = lin_cross_const(scalars, diff, n);
    vec3_zero_grad(scalars, cr)
}

/// Plane speed propagation helper: `speed = (vel + omega × delta) · normal`.
#[inline]
fn plane_speed_adj(cot: &mut SurfCot, normal: Vec3, delta: Vec3, g_speed: f64) {
    cot.vel += normal * g_speed;
    cot.omega += delta.cross(normal) * g_speed;
}

struct StraightStrip {
    a: usize,
    b: usize,
    u: Vec3,
    v: Vec3,
    axis: Vec3,
    delta_a: Vec3,
    delta_b: Vec3,
    ends: Option<[(usize, Vec3); 2]>, // Some for cylindrical fillet, None for planar bevel
}

struct CornerStrip {
    cap: usize,
    side: usize,
    n: Vec3,
    delta_cyl: Vec3,
    delta_cap: Vec3,
    rise_real: f64,
    round: bool,
}

enum ChainSegment {
    Straight(StraightStrip),
    Corner(CornerStrip),
}

enum FilletPatch {
    Plane {
        wall: usize,
        normal: Vec3,
        delta: Vec3,
    },
    Strip {
        walls: [(usize, Vec3, Vec3); 2],
        caps: [(usize, Vec3, Vec3); 2],
    },
}

enum DrilledOp {
    Cube {
        size: Triple,
        // Per output surface: which cube axis (0,1,2) moves with `size[axis]`.
        axes: Vec<Option<usize>>,
    },
    Cylinder {
        radius: Value,
        height: Value,
        cyl_surfaces: Vec<usize>,
        top_planes: Vec<usize>,
    },
    Translate {
        target: usize,
        offset: Triple,
        active: bool,
        propagate: bool,
    },
    Rotate {
        target: usize,
        angles: Triple,
        rotation: Columns,
        axes: Columns,
        p_out: Vec<Vec3>,
        propagate: bool,
    },
    RotateAxis {
        target: usize,
        axis: Triple,
        angle: Value,
        origin: Triple,
        rotation: Columns,
        omega_jac: [Vec3; 4],
        arms: Vec<Vec3>,
        use_origin: bool,
        propagate: bool,
    },
    Boolean {
        a: usize,
        b: usize,
        // (out_sidx, is_b, src_sidx)
        sources: Vec<(usize, bool, usize)>,
        propagate: bool,
    },
    BoxFillet {
        target: usize,
        radius: Value,
        patches: Vec<FilletPatch>,
        propagate: bool,
    },
    BoreFinish {
        target: usize,
        size: Value,
        cap: usize,
        wall: usize,
        band: usize,
        axis: Vec3,
        delta_cyl: Vec3,
        delta_cap: Vec3,
        offset: f64,
        round: bool,
        propagate: bool,
    },
    EdgeStrip {
        target: usize,
        size: Value,
        base: usize,
        segments: Vec<ChainSegment>,
        propagate: bool,
    },
}

enum TreatmentCot {
    Fillet {
        strip: usize,
    },
    Bevel {
        a_idx: usize,
        b_idx: usize,
        strip: usize,
        j: usize,
        na: Vec3,
        nb: Vec3,
        v_na: Vec3,
        v_nb: Vec3,
    },
}

enum BoreRimCot {
    Torus {
        band: usize,
    },
    Cone {
        band: usize,
        n: Vec3,
    },
}

struct BoreEndCot {
    lo_idx: usize,
    hi_idx: usize,
    delta_lo: Vec3,
    delta_hi: Vec3,
}

struct BoreModel {
    wall: usize,
    axis: Vec3,
    rel_center: Vec3, // p - center
    rel_cyl: Vec3,    // p - c.center
    span: Option<BoreEndCot>,
    rim: Option<BoreRimCot>,
    dp_u0: [f64; 10],
    dp_v0: [f64; 10],
    dp_r: [f64; 10],
    dp_w0: [f64; 10],
    dp_len: [f64; 10],
    dp_rim_size: [f64; 10],
}

struct OutputModel {
    n_surfaces: usize,
    axes: [Vec3; 3],
    // Per axis i in 0..3: (lo_sidx, delta_lo = center - p_lo.origin, hi_sidx, delta_hi)
    pairs: [(usize, Vec3, usize, Vec3); 3],
    corners: Vec<usize>,
    treatment: Option<TreatmentCot>,
    bores: Vec<BoreModel>,
    // Local centroidal state for converting `weights` -> `(g_omega, g_acc[0..10])`
    c_loc: [f64; 3],
    q_world: [[f64; 3]; 3],
    // Precomputed `∂acc / ∂local_scalar` (already signed for subtraction).
    dp_width: [f64; 10],
    dp_depth: [f64; 10],
    dp_height: [f64; 10],
    dp_corner: [f64; 10],
    dp_treat_c: [f64; 10],
}

impl OutputModel {
    fn seed(&self, weights: [f64; 6]) -> Option<Vec<SurfCot>> {
        let [w0, w1, w2, w3, w4, w5] = weights;
        // Sym 3x3 cotangent on world centroidal covariance Q_world:
        // I = [Q_yy+Q_zz, Q_xx+Q_zz, Q_xx+Q_yy, -Q_xy, -Q_xz, -Q_yz].
        let wq = [
            [w1 + w2, -0.5 * w3, -0.5 * w4],
            [-0.5 * w3, w0 + w2, -0.5 * w5],
            [-0.5 * w4, -0.5 * w5, w0 + w1],
        ];

        // Rotation cotangent: tr(W_Q * ([ω]_× Q - Q [ω]_×)) = tr((Q W_Q - W_Q Q) [ω]_×).
        let mut qw = [[0.0; 3]; 3];
        for i in 0..3 {
            for j in 0..3 {
                qw[i][j] = self.q_world[i][0] * wq[0][j]
                    + self.q_world[i][1] * wq[1][j]
                    + self.q_world[i][2] * wq[2][j];
            }
        }
        // A = Q W - W Q is skew-symmetric (since Q and W are symmetric, W Q = (Q W)^T).
        let mut g_omega = Vec3::new(
            2.0 * (qw[1][2] - qw[2][1]),
            2.0 * (qw[2][0] - qw[0][2]),
            2.0 * (qw[0][1] - qw[1][0]),
        );

        // Rotate cotangent into local frame: W_loc = R^T W_Q R (R columns are `axes`).
        let r_cols = [
            [self.axes[0].x, self.axes[0].y, self.axes[0].z],
            [self.axes[1].x, self.axes[1].y, self.axes[1].z],
            [self.axes[2].x, self.axes[2].y, self.axes[2].z],
        ];
        let mut wr = [[0.0; 3]; 3];
        for i in 0..3 {
            for b in 0..3 {
                wr[i][b] = wq[i][0] * r_cols[b][0]
                    + wq[i][1] * r_cols[b][1]
                    + wq[i][2] * r_cols[b][2];
            }
        }
        let mut w_loc = [[0.0; 3]; 3];
        for a in 0..3 {
            for b in 0..3 {
                w_loc[a][b] = r_cols[a][0] * wr[0][b]
                    + r_cols[a][1] * wr[1][b]
                    + r_cols[a][2] * wr[2][b];
            }
        }

        // Parallel-axis reverse: Q_loc[a][b] = S[a][b] - M[a] M[b] / V.
        let mut g_v = 0.0;
        let mut g_m = [0.0; 3];
        for a in 0..3 {
            for b in 0..3 {
                g_v += w_loc[a][b] * self.c_loc[a] * self.c_loc[b];
                g_m[a] -= 2.0 * w_loc[a][b] * self.c_loc[b];
            }
        }
        let g_acc = [
            g_v,
            g_m[0],
            g_m[1],
            g_m[2],
            w_loc[0][0],
            w_loc[1][1],
            w_loc[2][2],
            2.0 * w_loc[0][1],
            2.0 * w_loc[0][2],
            2.0 * w_loc[1][2],
        ];

        let mut g_extents = [
            dot10(&g_acc, &self.dp_width),
            dot10(&g_acc, &self.dp_depth),
            dot10(&g_acc, &self.dp_height),
        ];
        let g_corner = dot10(&g_acc, &self.dp_corner);
        let g_treat_c = dot10(&g_acc, &self.dp_treat_c);
        let mut g_velocity = Vec3::zeros();
        let mut cot = vec![SurfCot::default(); self.n_surfaces];
        let [x, y, z] = self.axes;

        // Reverse Pieces 3 & 4: bores and bore rim finishes.
        for bore in &self.bores {
            let g_u0 = dot10(&g_acc, &bore.dp_u0);
            let g_v0 = dot10(&g_acc, &bore.dp_v0);
            let mut g_r = dot10(&g_acc, &bore.dp_r);
            let g_w0 = dot10(&g_acc, &bore.dp_w0);
            let g_len = dot10(&g_acc, &bore.dp_len);
            let g_rim_size = dot10(&g_acc, &bore.dp_rim_size);
            let mut g_dp = Vec3::zeros();

            if let Some(rim) = &bore.rim {
                match *rim {
                    BoreRimCot::Torus { band } => {
                        cot[band].torus_min += g_rim_size;
                    }
                    BoreRimCot::Cone { band, n } => {
                        g_dp += n * g_rim_size;
                        cot[band].vel -= n * g_rim_size;
                        g_extents[2] += 0.5 * g_rim_size;
                        g_r -= g_rim_size;
                    }
                }
            }

            if let Some(span) = &bore.span {
                let g_a = 0.5 * g_w0 - g_len;
                let g_b = 0.5 * g_w0 + g_len;
                plane_speed_adj(&mut cot[span.lo_idx], z, span.delta_lo, g_a);
                plane_speed_adj(&mut cot[span.hi_idx], z, span.delta_hi, g_b);
                g_dp -= z * (g_a + g_b);
            }

            cot[bore.wall].cyl_r += g_r;
            let g_rel = x * g_u0 + y * g_v0;
            g_dp += g_rel;
            g_velocity -= g_rel;
            g_omega += x.cross(bore.rel_center) * g_u0 + y.cross(bore.rel_center) * g_v0;

            let g_dp_par = g_dp.dot(bore.axis);
            let g_dp_perp = g_dp - bore.axis * g_dp_par;
            cot[bore.wall].vel += g_dp_perp;
            cot[bore.wall].omega += bore.rel_cyl.cross(g_dp_perp);
            g_velocity += bore.axis * g_dp_par;
            cot[bore.wall].omega += bore.rel_center.cross(bore.axis) * g_dp_par;
        }

        // Reverse Pieces 5 & 6: exterior single-edge blend or 8-segment perimeter chain.
        if let Some(treat) = &self.treatment {
            match *treat {
                TreatmentCot::Fillet { strip } => {
                    cot[strip].cyl_r += g_treat_c;
                }
                TreatmentCot::Bevel {
                    a_idx,
                    b_idx,
                    strip,
                    j,
                    na,
                    nb,
                    v_na,
                    v_nb,
                } => {
                    let bisector = na + nb;
                    g_extents[2] += 0.5 * g_treat_c;
                    g_extents[j] += 0.5 * g_treat_c;
                    g_velocity += bisector * g_treat_c;
                    cot[strip].vel -= bisector * g_treat_c;
                    cot[a_idx].omega += na.cross(v_na * g_treat_c);
                    cot[b_idx].omega += nb.cross(v_nb * g_treat_c);
                }
            }
        }

        // Reverse Piece 2: four identical vertical corner fillets.
        if !self.corners.is_empty() {
            let share = g_corner / (self.corners.len() as f64);
            for &c_idx in &self.corners {
                cot[c_idx].cyl_r += share;
            }
        }

        // Reverse Piece 1: stock box extents, midpoint velocity and frame rotation.
        for (i, &(lo, delta_lo, hi, delta_hi)) in self.pairs.iter().enumerate() {
            let n = self.axes[i];
            let v_n = 0.5 * g_velocity.dot(n);
            let g_a = -g_extents[i] + v_n;
            let g_b = g_extents[i] + v_n;
            plane_speed_adj(&mut cot[lo], n, delta_lo, g_a);
            plane_speed_adj(&mut cot[hi], n, delta_hi, g_b);
            cot[lo].omega += (g_omega - n * g_omega.dot(n)) * 0.5;
        }

        cot.iter().all(|c| c.finite()).then_some(cot)
    }
}

pub(crate) struct DrilledGraph {
    path: Traversal<usize>,
    ops: Vec<DrilledOp>,
    surface_counts: Vec<usize>,
    obs_slot: usize,
    output: OutputModel,
}

impl DrilledGraph {
    pub(crate) fn bind(
        program: &Program,
        theta: &[f64],
        solids: &[Solid],
        section: &BRepSolid,
        obs_node: usize,
        centered: Option<&CenteredSection>,
    ) -> Option<Self> {
        let spec = program.spec();
        let mut scalars = Linearization::shared(theta.len());
        let mut dag_to_slot = vec![usize::MAX; spec.nodes.len()];
        let mut nodes: Vec<(usize, usize)> = Vec::new();
        let mut ops: Vec<DrilledOp> = Vec::new();
        let mut surface_counts: Vec<usize> = Vec::new();
        // Symbolic per-surface angular velocity & cylinder radius rates for
        // weight-independent motion admissibility verification.
        let mut sym_omega: Vec<Vec<Triple>> = Vec::new();
        let mut sym_cyl_r: Vec<Vec<Value>> = Vec::new();
        let mut node_active: Vec<bool> = Vec::new();
        let zero = Value::constant(0.0);
        let zero3 = [zero; 3];

        for (i, op) in spec
            .nodes
            .iter()
            .enumerate()
            .filter(|(i, _)| program.is_reachable(*i))
        {
            let brep = solids[i].as_brep()?;
            let n_s = brep.geometry.surfaces.len();
            let propagate = i <= obs_node;
            let mut triple = |a, b, c| {
                Some([
                    scalars.expr(a, theta)?,
                    scalars.expr(b, theta)?,
                    scalars.expr(c, theta)?,
                ])
            };

            let (bound, omegas, cyl_rs, active) = match op {
                NodeOp::Cube { sx, sy, sz } => {
                    let size = triple(sx, sy, sz)?;
                    let mut axes = vec![None; n_s];
                    for (sidx, surf) in brep.geometry.surfaces.iter().enumerate() {
                        if let Some(p) = surf.as_any().downcast_ref::<Plane>() {
                            let n = *p.normal_dir.as_ref();
                            if n.x > 0.5 && p.origin.x > 0.5 * size[0].value {
                                axes[sidx] = Some(0);
                            } else if n.y > 0.5 && p.origin.y > 0.5 * size[1].value {
                                axes[sidx] = Some(1);
                            } else if n.z > 0.5 && p.origin.z > 0.5 * size[2].value {
                                axes[sidx] = Some(2);
                            }
                        }
                    }
                    let act = size.iter().any(|v| v.slot != 0);
                    (
                        DrilledOp::Cube { size, axes },
                        vec![zero3; n_s],
                        vec![zero; n_s],
                        act,
                    )
                }
                NodeOp::Cylinder { radius, height, .. } => {
                    let r = scalars.expr(radius, theta)?;
                    let h = scalars.expr(height, theta)?;
                    let mut cyl_surfaces = Vec::new();
                    let mut top_planes = Vec::new();
                    let mut crs = vec![zero; n_s];
                    for (sidx, surf) in brep.geometry.surfaces.iter().enumerate() {
                        match surf.surface_type() {
                            SurfaceKind::Cylinder => {
                                cyl_surfaces.push(sidx);
                                crs[sidx] = r;
                            }
                            SurfaceKind::Plane => {
                                if let Some(p) = surf.as_any().downcast_ref::<Plane>() {
                                    if p.origin.z > 0.5 * h.value {
                                        top_planes.push(sidx);
                                    }
                                }
                            }
                            _ => {}
                        }
                    }
                    let act = r.slot != 0 || h.slot != 0;
                    (
                        DrilledOp::Cylinder {
                            radius: r,
                            height: h,
                            cyl_surfaces,
                            top_planes,
                        },
                        vec![zero3; n_s],
                        crs,
                        act,
                    )
                }
                NodeOp::Translate { target, x, y, z } => {
                    let t_slot = *dag_to_slot.get(*target)?;
                    if t_slot == usize::MAX || surface_counts[t_slot] != n_s {
                        return None;
                    }
                    let offset = triple(x, y, z)?;
                    let is_active_shift =
                        propagate && !centered.is_some_and(|cs| i > cs.origin && i <= cs.node);
                    let act = node_active[t_slot] || offset.iter().any(|v| v.slot != 0);
                    (
                        DrilledOp::Translate {
                            target: t_slot,
                            offset,
                            active: is_active_shift,
                            propagate,
                        },
                        sym_omega[t_slot].clone(),
                        sym_cyl_r[t_slot].clone(),
                        act,
                    )
                }
                NodeOp::Rotate {
                    target,
                    x_deg,
                    y_deg,
                    z_deg,
                } => {
                    let t_slot = *dag_to_slot.get(*target)?;
                    if t_slot == usize::MAX {
                        return None;
                    }
                    let angles = triple(x_deg, y_deg, z_deg)?;
                    let (rotation, axes) = euler(angles.map(|v| v.value));
                    let rot_brep = centered.and_then(|cs| cs.step(i)).unwrap_or(brep);
                    if rot_brep.geometry.surfaces.len() != n_s || surface_counts[t_slot] != n_s {
                        return None;
                    }
                    let mut p_out = Vec::with_capacity(n_s);
                    for surf in &rot_brep.geometry.surfaces {
                        p_out.push(surface_ref_point(surf.as_ref())?.coords());
                    }
                    let omega_t = lin_cols_apply(&mut scalars, axes, angles);
                    let mut omegas = Vec::with_capacity(n_s);
                    for &w_in in &sym_omega[t_slot] {
                        let rw = lin_cols_apply(&mut scalars, rotation, w_in);
                        omegas.push(lin_vec_add(&mut scalars, rw, omega_t));
                    }
                    let act = node_active[t_slot] || angles.iter().any(|v| v.slot != 0);
                    (
                        DrilledOp::Rotate {
                            target: t_slot,
                            angles,
                            rotation,
                            axes,
                            p_out,
                            propagate,
                        },
                        omegas,
                        sym_cyl_r[t_slot].clone(),
                        act,
                    )
                }
                NodeOp::RotateAxis {
                    target,
                    axis,
                    angle_deg,
                    origin,
                } => {
                    let t_slot = *dag_to_slot.get(*target)?;
                    if t_slot == usize::MAX || surface_counts[t_slot] != n_s {
                        return None;
                    }
                    let ax_vals = triple(&axis[0], &axis[1], &axis[2])?;
                    let or_vals = triple(&origin[0], &origin[1], &origin[2])?;
                    let ang_val = scalars.expr(angle_deg, theta)?;
                    let av = Vec3::new(ax_vals[0].value, ax_vals[1].value, ax_vals[2].value);
                    let (cols, omega_jac) = rodrigues_frame(av, ang_val.value)?;
                    let rotation = Columns(cols);
                    let (arms, use_origin) = if let Some(rot_brep) = centered.and_then(|cs| cs.step(i)) {
                        if rot_brep.geometry.surfaces.len() != n_s {
                            return None;
                        }
                        let mut list = Vec::with_capacity(n_s);
                        for surf in &rot_brep.geometry.surfaces {
                            list.push(surface_ref_point(surf.as_ref())?.coords());
                        }
                        (list, false)
                    } else {
                        let in_brep = solids[*target].as_brep()?;
                        if in_brep.geometry.surfaces.len() != n_s {
                            return None;
                        }
                        let o_r = Vec3::new(or_vals[0].value, or_vals[1].value, or_vals[2].value);
                        let mut list = Vec::with_capacity(n_s);
                        for surf in &in_brep.geometry.surfaces {
                            let p_in = surface_ref_point(surf.as_ref())?.coords();
                            list.push(rotation.apply(p_in - o_r));
                        }
                        (list, true)
                    };
                    let mut omega_t = lin_vec_scale(&mut scalars, ang_val, omega_jac[3]);
                    for j in 0..3 {
                        let term = lin_vec_scale(&mut scalars, ax_vals[j], omega_jac[j]);
                        omega_t = lin_vec_add(&mut scalars, omega_t, term);
                    }
                    let mut omegas = Vec::with_capacity(n_s);
                    for &w_in in &sym_omega[t_slot] {
                        let rw = lin_cols_apply(&mut scalars, rotation, w_in);
                        omegas.push(lin_vec_add(&mut scalars, rw, omega_t));
                    }
                    let act = node_active[t_slot]
                        || ax_vals.iter().any(|v| v.slot != 0)
                        || ang_val.slot != 0
                        || or_vals.iter().any(|v| v.slot != 0);
                    (
                        DrilledOp::RotateAxis {
                            target: t_slot,
                            axis: ax_vals,
                            angle: ang_val,
                            origin: or_vals,
                            rotation,
                            omega_jac,
                            arms,
                            use_origin,
                            propagate,
                        },
                        omegas,
                        sym_cyl_r[t_slot].clone(),
                        act,
                    )
                }
                NodeOp::Difference { a, b }
                | NodeOp::BlindDrill { a, b, .. }
                | NodeOp::Union { a, b }
                | NodeOp::Intersection { a, b } => {
                    if matches!(op, NodeOp::BlindDrill { .. }) && brep.topology.fixed_blind {
                        return None;
                    }
                    let a_slot = *dag_to_slot.get(*a)?;
                    let b_slot = *dag_to_slot.get(*b)?;
                    if a_slot == usize::MAX || b_slot == usize::MAX {
                        return None;
                    }
                    let a_brep = solids[*a].as_brep()?;
                    let b_brep = solids[*b].as_brep()?;
                    let live: HashSet<usize> = brep
                        .topology
                        .faces
                        .values()
                        .map(|f| f.surface_index)
                        .collect();
                    let mut sources = Vec::with_capacity(live.len());
                    let mut omegas = vec![zero3; n_s];
                    let mut crs = vec![zero; n_s];
                    let both_static = !node_active[a_slot] && !node_active[b_slot];
                    for &sidx in &live {
                        let c_surf = brep.geometry.surfaces[sidx].as_ref();
                        let mut matches: Vec<(bool, usize)> = Vec::new();
                        for (sa, a_surf) in a_brep.geometry.surfaces.iter().enumerate() {
                            if surfaces_identical(c_surf, a_surf.as_ref()) {
                                matches.push((false, sa));
                            }
                        }
                        for (sb, b_surf) in b_brep.geometry.surfaces.iter().enumerate() {
                            if surfaces_identical(c_surf, b_surf.as_ref()) {
                                matches.push((true, sb));
                            }
                        }
                        if matches.is_empty() {
                            return None;
                        }
                        if matches.len() > 1 && !both_static {
                            return None;
                        }
                        let (is_b, src) = matches[0];
                        let src_slot = if is_b { b_slot } else { a_slot };
                        omegas[sidx] = sym_omega[src_slot][src];
                        crs[sidx] = sym_cyl_r[src_slot][src];
                        sources.push((sidx, is_b, src));
                    }
                    let act = node_active[a_slot] || node_active[b_slot];
                    (
                        DrilledOp::Boolean {
                            a: a_slot,
                            b: b_slot,
                            sources,
                            propagate,
                        },
                        omegas,
                        crs,
                        act,
                    )
                }
                NodeOp::EdgeBlend {
                    target,
                    query,
                    size,
                    shape,
                } => {
                    let t_slot = *dag_to_slot.get(*target)?;
                    if t_slot == usize::MAX {
                        return None;
                    }
                    let mut shape_used = std::collections::BTreeSet::new();
                    shape.collect_params(&mut shape_used);
                    if !shape_used.is_empty() {
                        return None;
                    }
                    let mut query_used = std::collections::BTreeSet::new();
                    query.collect_params(&mut query_used);
                    let section_val = shape.eval(theta).ok()?;
                    let size_val = scalars.expr(size, theta)?;
                    let source = solids[*target].as_brep()?;
                    let base = source.geometry.surfaces.len();
                    let t = &brep.topology;
                    let outer = t
                        .exterior_blend
                        .map(|f| f[2])
                        .or_else(|| t.drilled_chain.map(|q| q.base));
                    let fixed_near = matches!(query, EdgeQuerySpec::Near { .. });
                    let act = node_active[t_slot] || size_val.slot != 0;

                    if fixed_near && outer == Some(base) {
                        // Exterior single-edge blend or 8-segment perimeter cap chain.
                        let mut omegas = sym_omega[t_slot].clone();
                        let mut crs = sym_cyl_r[t_slot].clone();
                        let mut segments = Vec::new();
                        let build_straight = |a_idx: usize,
                                              b_idx: usize,
                                              strip_idx: usize,
                                              scalars: &mut Linearization,
                                              omegas: &[Triple]|
                         -> Option<(StraightStrip, Triple, Value)> {
                            let pa = source.geometry.surfaces[a_idx]
                                .as_any()
                                .downcast_ref::<Plane>()?;
                            let pb = source.geometry.surfaces[b_idx]
                                .as_any()
                                .downcast_ref::<Plane>()?;
                            let u = *pa.normal_dir.as_ref();
                            let v = *pb.normal_dir.as_ref();
                            let axis = u.cross(v);
                            let patch = brep.geometry.surfaces[strip_idx].as_any();
                            let cyl = patch.downcast_ref::<CylinderSurface>();
                            let p = match cyl {
                                Some(c) => c.center,
                                None => patch.downcast_ref::<Plane>()?.origin,
                            };
                            let ends = if cyl.is_some() {
                                let mut found = Vec::new();
                                for (k, s) in source.geometry.surfaces.iter().enumerate() {
                                    if let Some(wall) = s.as_any().downcast_ref::<Plane>() {
                                        if wall.normal_dir.as_ref().cross(axis).norm() < EPS {
                                            found.push((k, p - wall.origin));
                                        }
                                    }
                                }
                                if found.len() != 2 {
                                    return None;
                                }
                                Some([found[0], found[1]])
                            } else {
                                None
                            };
                            let wa = omegas[a_idx];
                            let wb = omegas[b_idx];
                            let wu = lin_dot(scalars, wb, u);
                            let wv = lin_dot(scalars, wa, v);
                            let w_ax_a = lin_dot(scalars, wa, axis);
                            let w_ax_b = lin_dot(scalars, wb, axis);
                            let w_ax_sum = lin_add3(scalars, w_ax_a, w_ax_b, zero);
                            let w_ax = lin_scale(scalars, w_ax_sum, 0.5);
                            let vu = lin_vec_scale(scalars, wu, u);
                            let vv = lin_vec_scale(scalars, wv, v);
                            let v_uv = lin_vec_add(scalars, vu, vv);
                            let v_ax = lin_vec_scale(scalars, w_ax, axis);
                            let w_out = lin_vec_add(scalars, v_uv, v_ax);
                            let cr = if cyl.is_some() { size_val } else { zero };
                            Some((
                                StraightStrip {
                                    a: a_idx,
                                    b: b_idx,
                                    u,
                                    v,
                                    axis,
                                    delta_a: p - pa.origin,
                                    delta_b: p - pb.origin,
                                    ends,
                                },
                                w_out,
                                cr,
                            ))
                        };

                        if let Some(chain) = t.drilled_chain {
                            if chain.base != base || n_s != base + 8 {
                                return None;
                            }
                            let cap = source.geometry.surfaces[chain.cap]
                                .as_any()
                                .downcast_ref::<Plane>()?;
                            let n_cap = *cap.normal_dir.as_ref();
                            for (j, side) in chain.sides.into_iter().enumerate() {
                                let sidx = base + j;
                                if j % 2 == 0 {
                                    let (st, w_out, cr) = build_straight(
                                        chain.cap,
                                        side,
                                        sidx,
                                        &mut scalars,
                                        &omegas,
                                    )?;
                                    omegas.push(w_out);
                                    crs.push(cr);
                                    segments.push(ChainSegment::Straight(st));
                                } else {
                                    let corner = source.geometry.surfaces[side]
                                        .as_any()
                                        .downcast_ref::<CylinderSurface>()?;
                                    let center = corner.center
                                        + n_cap * (cap.origin - corner.center).dot(n_cap);
                                    let round = brep.geometry.surfaces[sidx]
                                        .as_any()
                                        .is::<TorusSurface>();
                                    let rise_real = if round {
                                        -size_val.value
                                    } else {
                                        corner.radius - size_val.value
                                    };
                                    let w_prev = omegas[sidx - 1];
                                    omegas.push(w_prev);
                                    crs.push(zero);
                                    segments.push(ChainSegment::Corner(CornerStrip {
                                        cap: chain.cap,
                                        side,
                                        n: n_cap,
                                        delta_cyl: center - corner.center,
                                        delta_cap: center - cap.origin,
                                        rise_real,
                                        round,
                                    }));
                                }
                            }
                        } else {
                            let edge = t.exterior_blend?;
                            if edge[2] != base || n_s != base + 1 {
                                return None;
                            }
                            let (st, w_out, cr) =
                                build_straight(edge[0], edge[1], edge[2], &mut scalars, &omegas)?;
                            omegas.push(w_out);
                            crs.push(cr);
                            segments.push(ChainSegment::Straight(st));
                        }
                        (
                            DrilledOp::EdgeStrip {
                                target: t_slot,
                                size: size_val,
                                base,
                                segments,
                                propagate,
                            },
                            omegas,
                            crs,
                            act,
                        )
                    } else if fixed_near && t.bore_finish.is_some() {
                        // Bore rim finish (toroidal fillet or conical chamfer).
                        let [cap, wall, band] = t.bore_finish?;
                        if band != base
                            || n_s != base + 1
                            || t.bore_finishes()
                                .ne(source.topology.bore_finishes().chain(t.bore_finish))
                            || source.topology.bore_finishes().any(|f| f[1] == wall)
                            || !(source.topology.rounded_bore == Some(wall)
                                || source.topology.additional_rounded_bores.contains(&wall))
                        {
                            return None;
                        }
                        let plane = source.geometry.surfaces[cap]
                            .as_any()
                            .downcast_ref::<Plane>()?;
                        let cylinder = source.geometry.surfaces[wall]
                            .as_any()
                            .downcast_ref::<CylinderSurface>()?;
                        let surf = brep.geometry.surfaces[band].as_any();
                        let (axis, round) = if let Some(torus) = surf.downcast_ref::<TorusSurface>()
                        {
                            (*torus.axis.as_ref(), true)
                        } else {
                            (*surf.downcast_ref::<ConeSurface>()?.axis.as_ref(), false)
                        };
                        if !cross_zero_grad(
                            &mut scalars,
                            sym_omega[t_slot][cap],
                            sym_omega[t_slot][wall],
                            axis,
                        ) {
                            return None;
                        }
                        let center = cylinder.center
                            + axis * (plane.origin - cylinder.center).dot(axis);
                        let offset = if round {
                            size_val.value
                        } else {
                            size_val.value + cylinder.radius
                        };
                        let mut omegas = sym_omega[t_slot].clone();
                        omegas.push(sym_omega[t_slot][wall]);
                        let mut crs = sym_cyl_r[t_slot].clone();
                        crs.push(zero);
                        (
                            DrilledOp::BoreFinish {
                                target: t_slot,
                                size: size_val,
                                cap,
                                wall,
                                band,
                                axis,
                                delta_cyl: center - cylinder.center,
                                delta_cap: center - plane.origin,
                                offset,
                                round,
                                propagate,
                            },
                            omegas,
                            crs,
                            act,
                        )
                    } else if query_used.is_empty()
                        && chamfer::rigid_box(program, *target)
                        && section_val == 1.0
                    {
                        // Vertical 4-edge box fillet (or 12-edge box fillet).
                        let cylinders = match query {
                            EdgeQuerySpec::All => 12,
                            _ => chamfer::stable(source, query, theta)?,
                        };
                        let corners = if cylinders == 12 { 8 } else { 0 };
                        if !t.rounded_box || base != 6 || n_s != 6 + cylinders + corners || corners != 0
                        {
                            return None;
                        }
                        let w0 = sym_omega[t_slot][0];
                        for s in 1..6 {
                            let diff = lin_vec_sub(&mut scalars, sym_omega[t_slot][s], w0);
                            if !vec3_zero_grad(&scalars, diff) {
                                return None;
                            }
                        }
                        let tol = 1e-10 * (1.0 + size_val.value);
                        let mut seen = [false; 64];
                        let mut patches = Vec::with_capacity(n_s);
                        let mut crs = Vec::with_capacity(n_s);
                        for surf in &brep.geometry.surfaces {
                            let s = surf.as_any();
                            if let Some(w) = s.downcast_ref::<Plane>() {
                                let target_n = *w.normal_dir.as_ref();
                                let mut matched = None;
                                for (p_idx, parent) in source.geometry.surfaces.iter().enumerate() {
                                    let wall = parent.as_any().downcast_ref::<Plane>()?;
                                    let n = *wall.normal_dir.as_ref();
                                    let delta = w.origin - wall.origin;
                                    if (n - target_n).norm() <= EPS && n.dot(delta).abs() <= tol {
                                        if matched.replace((p_idx, n, delta)).is_some() {
                                            return None;
                                        }
                                    }
                                }
                                let (wall, normal, delta) = matched?;
                                let mask = 1usize << wall;
                                if seen[mask] {
                                    return None;
                                }
                                seen[mask] = true;
                                patches.push(FilletPatch::Plane {
                                    wall,
                                    normal,
                                    delta,
                                });
                                crs.push(zero);
                            } else if let Some(c) = s.downcast_ref::<CylinderSurface>() {
                                if (c.radius - size_val.value).abs() > EPS {
                                    return None;
                                }
                                let a = *c.axis.as_ref();
                                let mut walls = Vec::new();
                                let mut caps = Vec::new();
                                let mut axial = Vec3::zeros();
                                let mut mask = 0usize;
                                for (p_idx, parent) in source.geometry.surfaces.iter().enumerate() {
                                    let wall = parent.as_any().downcast_ref::<Plane>()?;
                                    let n = *wall.normal_dir.as_ref();
                                    let delta = c.center - wall.origin;
                                    let dist = n.dot(delta);
                                    if n.dot(a).abs() > 1.0 - EPS {
                                        caps.push((p_idx, n, delta));
                                        axial += n * dist;
                                        continue;
                                    }
                                    if n.dot(a).abs() > EPS {
                                        return None;
                                    }
                                    if (dist + size_val.value).abs() <= tol {
                                        walls.push((p_idx, n, delta));
                                        mask |= 1usize << p_idx;
                                    }
                                }
                                if walls.len() != 2
                                    || caps.len() != 2
                                    || axial.norm() > tol
                                    || seen[mask]
                                {
                                    return None;
                                }
                                seen[mask] = true;
                                patches.push(FilletPatch::Strip {
                                    walls: [walls[0], walls[1]],
                                    caps: [caps[0], caps[1]],
                                });
                                crs.push(size_val);
                            } else {
                                return None;
                            }
                        }
                        (
                            DrilledOp::BoxFillet {
                                target: t_slot,
                                radius: size_val,
                                patches,
                                propagate,
                            },
                            vec![w0; n_s],
                            crs,
                            act,
                        )
                    } else {
                        return None;
                    }
                }
                _ => return None,
            };

            let slot = ops.len();
            dag_to_slot[i] = slot;
            nodes.push((i, slot));
            ops.push(bound);
            surface_counts.push(n_s);
            sym_omega.push(omegas);
            sym_cyl_r.push(cyl_rs);
            node_active.push(active);
        }

        let obs_slot = *dag_to_slot.get(obs_node)?;
        if obs_slot == usize::MAX || section.geometry.surfaces.len() != surface_counts[obs_slot] {
            return None;
        }
        if !scalars.finite() {
            return None;
        }

        let output = build_output_model(
            section,
            &sym_omega[obs_slot],
            &sym_cyl_r[obs_slot],
            &mut scalars,
        )?;
        if !scalars.finite() {
            return None;
        }
        scalars.finish();

        Some(Self {
            path: Traversal {
                nodes,
                params: theta.len(),
                scalars,
            },
            ops,
            surface_counts,
            obs_slot,
            output,
        })
    }

    pub(crate) fn reverse(&self, weights: [f64; 6]) -> Option<Vec<f64>> {
        let mut adj: Vec<Vec<SurfCot>> = self
            .surface_counts
            .iter()
            .map(|&n| vec![SurfCot::default(); n])
            .collect();
        adj[self.obs_slot] = self.output.seed(weights)?;
        let mut seeds: Vec<(Value, f64)> = Vec::new();

        for (_, slot) in self.path.reverse_ops() {
            match &self.ops[slot] {
                DrilledOp::Cube { size, axes } => {
                    let g = &adj[slot];
                    for (sidx, axis_opt) in axes.iter().enumerate() {
                        if let Some(k) = *axis_opt {
                            let val = [g[sidx].vel.x, g[sidx].vel.y, g[sidx].vel.z][k];
                            seeds.push((size[k], val));
                        }
                    }
                }
                DrilledOp::Cylinder {
                    radius,
                    height,
                    cyl_surfaces,
                    top_planes,
                } => {
                    let g = &adj[slot];
                    for &sidx in cyl_surfaces {
                        seeds.push((*radius, g[sidx].cyl_r));
                    }
                    for &sidx in top_planes {
                        seeds.push((*height, g[sidx].vel.z));
                    }
                }
                DrilledOp::Translate {
                    target,
                    offset,
                    active,
                    propagate,
                } => {
                    if !*propagate {
                        continue;
                    }
                    let g = std::mem::take(&mut adj[slot]);
                    let mut sum_vel = Vec3::zeros();
                    for (dst, gs) in adj[*target].iter_mut().zip(g) {
                        sum_vel += gs.vel;
                        dst.accumulate(gs);
                    }
                    if *active {
                        push3(&mut seeds, *offset, sum_vel);
                    }
                }
                DrilledOp::Rotate {
                    target,
                    angles,
                    rotation,
                    axes,
                    p_out,
                    propagate,
                } => {
                    if !*propagate {
                        continue;
                    }
                    let g = std::mem::take(&mut adj[slot]);
                    let mut torque = Vec3::zeros();
                    for ((dst, gs), &p) in adj[*target].iter_mut().zip(g).zip(p_out) {
                        torque += p.cross(gs.vel) + gs.omega;
                        dst.vel += rotation.transpose(gs.vel);
                        dst.omega += rotation.transpose(gs.omega);
                        dst.cyl_r += gs.cyl_r;
                        dst.torus_min += gs.torus_min;
                    }
                    push3(&mut seeds, *angles, axes.transpose(torque));
                }
                DrilledOp::RotateAxis {
                    target,
                    axis,
                    angle,
                    origin,
                    rotation,
                    omega_jac,
                    arms,
                    use_origin,
                    propagate,
                } => {
                    if !*propagate {
                        continue;
                    }
                    let g = std::mem::take(&mut adj[slot]);
                    let mut torque = Vec3::zeros();
                    let mut force = Vec3::zeros();
                    for ((dst, gs), &arm) in adj[*target].iter_mut().zip(g).zip(arms) {
                        torque += arm.cross(gs.vel) + gs.omega;
                        force += gs.vel;
                        dst.vel += rotation.transpose(gs.vel);
                        dst.omega += rotation.transpose(gs.omega);
                        dst.cyl_r += gs.cyl_r;
                        dst.torus_min += gs.torus_min;
                    }
                    for j in 0..3 {
                        seeds.push((axis[j], omega_jac[j].dot(torque)));
                    }
                    seeds.push((*angle, omega_jac[3].dot(torque)));
                    if *use_origin {
                        let g_origin = force - rotation.transpose(force);
                        push3(&mut seeds, *origin, g_origin);
                    }
                }
                DrilledOp::Boolean {
                    a,
                    b,
                    sources,
                    propagate,
                } => {
                    if !*propagate {
                        continue;
                    }
                    let g = std::mem::take(&mut adj[slot]);
                    for &(out_sidx, is_b, src_sidx) in sources {
                        let dst_slot = if is_b { *b } else { *a };
                        adj[dst_slot][src_sidx].accumulate(g[out_sidx]);
                    }
                }
                DrilledOp::BoxFillet {
                    target,
                    radius,
                    patches,
                    propagate,
                } => {
                    if !*propagate {
                        continue;
                    }
                    let g = std::mem::take(&mut adj[slot]);
                    let dst = &mut adj[*target];
                    for (gs, patch) in g.into_iter().zip(patches) {
                        dst[0].omega += gs.omega;
                        match *patch {
                            FilletPatch::Plane {
                                wall,
                                normal,
                                delta,
                            } => {
                                let g_s = gs.vel.dot(normal);
                                plane_speed_adj(&mut dst[wall], normal, delta, g_s);
                            }
                            FilletPatch::Strip { walls, caps } => {
                                let mut g_r = gs.cyl_r;
                                for (w_idx, n, delta) in walls {
                                    let g_w = gs.vel.dot(n);
                                    g_r -= g_w;
                                    plane_speed_adj(&mut dst[w_idx], n, delta, g_w);
                                }
                                for (c_idx, nc, dc) in caps {
                                    let g_c = 0.5 * gs.vel.dot(nc);
                                    plane_speed_adj(&mut dst[c_idx], nc, dc, g_c);
                                }
                                seeds.push((*radius, g_r));
                            }
                        }
                    }
                }
                DrilledOp::BoreFinish {
                    target,
                    size,
                    cap,
                    wall,
                    band,
                    axis,
                    delta_cyl,
                    delta_cap,
                    offset,
                    round,
                    propagate,
                } => {
                    if !*propagate {
                        continue;
                    }
                    let g = std::mem::take(&mut adj[slot]);
                    let dst = &mut adj[*target];
                    for (s, gs) in g.iter().take(*band).enumerate() {
                        dst[s].accumulate(*gs);
                    }
                    let gb = g[*band];
                    let g_par = gb.vel.dot(*axis);
                    let g_perp = gb.vel - *axis * g_par;
                    dst[*wall].vel += g_perp;
                    dst[*wall].omega += delta_cyl.cross(g_perp);
                    plane_speed_adj(&mut dst[*cap], *axis, *delta_cap, g_par);
                    dst[*wall].omega -= axis.cross(gb.vel) * *offset;
                    dst[*wall].omega += gb.omega;
                    if *round {
                        seeds.push((*size, gb.torus_min - g_par));
                    } else {
                        seeds.push((*size, -g_par));
                        dst[*wall].cyl_r -= g_par;
                    }
                }
                DrilledOp::EdgeStrip {
                    target,
                    size,
                    base,
                    segments,
                    propagate,
                } => {
                    if !*propagate {
                        continue;
                    }
                    let mut g = std::mem::take(&mut adj[slot]);
                    let dst = &mut adj[*target];
                    for (s, gs) in g.iter().take(*base).enumerate() {
                        dst[s].accumulate(*gs);
                    }
                    for (j, seg) in segments.iter().enumerate().rev() {
                        let gs = g[*base + j];
                        match seg {
                            ChainSegment::Corner(c) => {
                                let g_par = gs.vel.dot(c.n);
                                let g_perp = gs.vel - c.n * g_par;
                                dst[c.side].vel += g_perp;
                                dst[c.side].omega += c.delta_cyl.cross(g_perp);
                                plane_speed_adj(&mut dst[c.cap], c.n, c.delta_cap, g_par);
                                g[*base + j - 1].omega +=
                                    gs.omega + c.n.cross(gs.vel) * c.rise_real;
                                if c.round {
                                    seeds.push((*size, gs.torus_min - g_par));
                                } else {
                                    dst[c.side].cyl_r += g_par;
                                    seeds.push((*size, -g_par));
                                }
                            }
                            ChainSegment::Straight(st) => {
                                dst[st.a].omega += st.v * gs.omega.dot(st.v)
                                    + st.axis * (0.5 * gs.omega.dot(st.axis));
                                dst[st.b].omega += st.u * gs.omega.dot(st.u)
                                    + st.axis * (0.5 * gs.omega.dot(st.axis));
                                if let Some(ends) = st.ends {
                                    let g_sa = gs.vel.dot(st.u);
                                    let g_sb = gs.vel.dot(st.v);
                                    seeds.push((*size, gs.cyl_r - g_sa - g_sb));
                                    plane_speed_adj(&mut dst[st.a], st.u, st.delta_a, g_sa);
                                    plane_speed_adj(&mut dst[st.b], st.v, st.delta_b, g_sb);
                                    let g_end = 0.5 * gs.vel.dot(st.axis);
                                    for (e_idx, delta_e) in ends {
                                        plane_speed_adj(&mut dst[e_idx], st.axis, delta_e, g_end);
                                    }
                                } else {
                                    let g_mid = 0.5 * gs.vel.dot(st.u + st.v);
                                    seeds.push((*size, -g_mid));
                                    plane_speed_adj(&mut dst[st.a], st.u, st.delta_a, g_mid);
                                    plane_speed_adj(&mut dst[st.b], st.v, st.delta_b, g_mid);
                                }
                            }
                        }
                    }
                }
            }
        }

        if seeds.iter().any(|(_, v)| !v.is_finite()) {
            return None;
        }
        let grad = self.path.scalars.reverse(&seeds);
        grad.iter().all(|g| g.is_finite()).then_some(grad)
    }
}

fn build_output_model(
    b: &BRepSolid,
    sym_omega: &[Triple],
    sym_cyl_r: &[Value],
    scalars: &mut Linearization,
) -> Option<OutputModel> {
    let t = &b.topology;
    let first = t
        .plate_segments
        .first()
        .map(|s| s[0])
        .or(t.rounded_bore)
        .or_else(|| t.bore_finish.map(|f| f[1]))?;
    let walls = || {
        t.plate_segments
            .iter()
            .map(|&[i, lo, hi]| (i, Some([lo, hi])))
            .chain(
                std::iter::once(first)
                    .chain(t.additional_rounded_bores.iter().copied())
                    .filter(|_| t.plate_segments.is_empty())
                    .map(|i| (i, None)),
            )
    };
    let surface = |i: usize| b.geometry.surfaces[i].as_any();
    let cylinder = |i| surface(i).downcast_ref::<CylinderSurface>();
    let drill = cylinder(first)?;
    let z = *drill.axis.as_ref();

    let mut planes: Vec<(usize, &Plane)> = Vec::new();
    let mut corners_raw: Vec<(usize, &CylinderSurface)> = Vec::new();
    for face in t.faces.values() {
        let i = face.surface_index;
        if t.drilled_chain
            .is_some_and(|q| i >= q.base && i < q.base + 8)
            || t.exterior_blend.is_some_and(|f| f[2] == i)
            || (!t.plate_segments.is_empty()
                && face.orientation == solidgrad_topo::Orientation::Reversed)
            || walls().any(|(j, _)| i == j)
            || t.bore_finishes().any(|f| i == f[2])
        {
            continue;
        }
        if let Some(p) = surface(i).downcast_ref::<Plane>() {
            planes.push((i, p));
        } else {
            corners_raw.push((i, cylinder(i)?));
        }
    }
    if planes.len() != 6 || !matches!(corners_raw.len(), 0 | 4) {
        return None;
    }
    let x = planes
        .iter()
        .map(|(_, p)| *p.normal_dir.as_ref())
        .find(|n| n.dot(z).abs() < EPS)?;
    let y = z.cross(x).normalize();
    let axes = [x, y, z];

    let origin = drill.center;
    let mut center = origin;
    let mut raw_pairs: [(usize, &Plane, usize, &Plane); 3] = [(0, planes[0].1, 0, planes[0].1); 3];
    for (i, n) in axes.into_iter().enumerate() {
        let mut sides = planes
            .iter()
            .filter(|(_, p)| p.normal_dir.as_ref().cross(n).norm() < EPS);
        let mut a = *sides.next()?;
        let mut b_side = *sides.next()?;
        if !cross_zero_grad(scalars, sym_omega[b_side.0], sym_omega[a.0], n) {
            return None;
        }
        if i == 2 && !cross_zero_grad(scalars, sym_omega[a.0], sym_omega[first], z) {
            return None;
        }
        if (b_side.1.origin - a.1.origin).dot(n) < 0.0 {
            std::mem::swap(&mut a, &mut b_side);
        }
        center = center + n * (0.5 * ((a.1.origin - origin) + (b_side.1.origin - origin)).dot(n));
        raw_pairs[i] = (a.0, a.1, b_side.0, b_side.1);
    }

    // Fast path: when all three stock plane pairs share the exact same
    // symbolic angular velocity slots (the universal rigid-body case),
    // triad orthogonality holds identically and `frame_omega == sym_omega[lo_0]`
    // with zero extra Linearization steps or bind-time scalar reverse sweeps.
    let same_stock_omega = [0, 1, 2].iter().all(|&k| {
        sym_omega[raw_pairs[0].0][k].slot == sym_omega[raw_pairs[1].0][k].slot
            && sym_omega[raw_pairs[0].0][k].slot == sym_omega[raw_pairs[2].0][k].slot
    });
    let frame_omega = if same_stock_omega {
        sym_omega[raw_pairs[0].0]
    } else {
        let d_axes: [Triple; 3] =
            [0, 1, 2].map(|i| lin_cross_const(scalars, sym_omega[raw_pairs[i].0], axes[i]));
        // Verify symbolic triad orthogonality: d_axes[i]·n_j + n_i·d_axes[j] == 0.
        for (a_i, b_i) in [(0, 1), (1, 2), (2, 0)] {
            let t1 = lin_dot(scalars, d_axes[a_i], axes[b_i]);
            let t2 = lin_dot(scalars, d_axes[b_i], axes[a_i]);
            let sum = lin_add3(scalars, t1, t2, Value::constant(0.0));
            if !scalar_zero_grad(scalars, sum) {
                return None;
            }
        }
        // Symbolic frame angular velocity: omega = 0.5 * sum_i (axes[i] × d_axes[i]).
        // Note `axes[i] × d_axes[i] = -(d_axes[i] × axes[i])`.
        let mut fw = [Value::constant(0.0); 3];
        for i in 0..3 {
            let term = lin_cross_const(scalars, d_axes[i], -axes[i]);
            fw = lin_vec_add(scalars, fw, term);
        }
        for k in 0..3 {
            fw[k] = lin_scale(scalars, fw[k], 0.5);
        }
        fw
    };

    let mut pairs = [(0, Vec3::zeros(), 0, Vec3::zeros()); 3];
    let mut extents = [0.0; 3];
    for i in 0..3 {
        let (lo_idx, p_lo, hi_idx, p_hi) = raw_pairs[i];
        extents[i] = (p_hi.origin - p_lo.origin).dot(axes[i]);
        if extents[i] <= 0.0 {
            return None;
        }
        pairs[i] = (lo_idx, center - p_lo.origin, hi_idx, center - p_hi.origin);
    }
    let [width, depth, height] = extents;

    // Accumulate primal moments & precomputed partial derivatives.
    let mut acc_reals = piece_box(c_dual(width), c_dual(depth), c_dual(height)).to_reals();
    let mut dp_width = piece_box(d_dual(width), c_dual(depth), c_dual(height)).to_duals();
    let mut dp_depth = piece_box(c_dual(width), d_dual(depth), c_dual(height)).to_duals();
    let mut dp_height = piece_box(c_dual(width), c_dual(depth), d_dual(height)).to_duals();
    let mut dp_corner = [0.0; 10];
    let mut dp_treat_c = [0.0; 10];

    // Piece 2: vertical corners.
    let mut corner_r = 0.0;
    let mut corner_r_sym = Value::constant(0.0);
    let mut seen = 0u8;
    let mut corner_indices = Vec::with_capacity(corners_raw.len());
    for (c_idx, c) in corners_raw {
        let p = c.center - center;
        let (u, v) = (p.dot(x), p.dot(y));
        let quadrant = 1u8 << (2 * usize::from(u > 0.0) + usize::from(v > 0.0));
        let tol = 1e-8 + 4.0 * f64::EPSILON * c.center.coords().norm().max(center.coords().norm());
        if seen & quadrant != 0
            || c.axis.as_ref().cross(z).norm() > EPS
            || !cross_zero_grad(scalars, sym_omega[c_idx], frame_omega, z)
            || (width * 0.5 - u.abs() - c.radius).abs() > tol
            || (depth * 0.5 - v.abs() - c.radius).abs() > tol
        {
            return None;
        }
        if seen != 0 {
            if (corner_r - c.radius).abs() > EPS {
                return None;
            }
            let dr = scalars.sub(sym_cyl_r[c_idx], corner_r_sym);
            if !scalar_zero_grad(scalars, dr) {
                return None;
            }
        }
        seen |= quadrant;
        corner_r = c.radius;
        corner_r_sym = sym_cyl_r[c_idx];
        corner_indices.push(c_idx);
    }
    let has_corners = !corner_indices.is_empty();
    if has_corners {
        let p0 = piece_corners(c_dual(width), c_dual(depth), c_dual(height), c_dual(corner_r));
        add10(&mut acc_reals, p0.to_reals(), -1.0);
        add10(
            &mut dp_width,
            piece_corners(d_dual(width), c_dual(depth), c_dual(height), c_dual(corner_r)).to_duals(),
            -1.0,
        );
        add10(
            &mut dp_depth,
            piece_corners(c_dual(width), d_dual(depth), c_dual(height), c_dual(corner_r)).to_duals(),
            -1.0,
        );
        add10(
            &mut dp_height,
            piece_corners(c_dual(width), c_dual(depth), d_dual(height), c_dual(corner_r)).to_duals(),
            -1.0,
        );
        add10(
            &mut dp_corner,
            piece_corners(c_dual(width), c_dual(depth), c_dual(height), d_dual(corner_r)).to_duals(),
            -1.0,
        );
    }

    // Pieces 5 & 6: exterior single-edge blend or 8-segment drilled chain.
    let treatment_spec = t
        .exterior_blend
        .or_else(|| t.drilled_chain.map(|q| [q.cap, q.sides[0], q.base]));
    let treatment = if let Some([a_idx, b_idx, strip]) = treatment_spec {
        let na = *surface(a_idx).downcast_ref::<Plane>()?.normal_dir.as_ref();
        let nb = *surface(b_idx).downcast_ref::<Plane>()?.normal_dir.as_ref();
        let j = axes.iter().position(|&n| nb.cross(n).norm() < EPS)?;
        if j > 1 || na.cross(z).norm() > EPS {
            return None;
        }
        let s_z = na.dot(z).signum();
        let s_j = nb.dot(axes[j]).signum();
        let edge_r = (na * height + nb * extents[j]) * 0.5;
        let bisector_r = na + nb;
        let (c_val, round, treat_cot) = if let Some(cyl) = cylinder(strip) {
            (cyl.radius, true, TreatmentCot::Fillet { strip })
        } else {
            let bevel = surface(strip).downcast_ref::<Plane>()?;
            let from_plane_r = center - bevel.origin;
            let c_val = bisector_r.dot(edge_r + from_plane_r);
            let v_na = edge_r + from_plane_r + bisector_r * (0.5 * height);
            let v_nb = edge_r + from_plane_r + bisector_r * (0.5 * extents[j]);
            (
                c_val,
                false,
                TreatmentCot::Bevel {
                    a_idx,
                    b_idx,
                    strip,
                    j,
                    na,
                    nb,
                    v_na,
                    v_nb,
                },
            )
        };
        if c_val <= 0.0 {
            return None;
        }
        if t.drilled_chain.is_some() {
            if !has_corners || c_val >= corner_r {
                return None;
            }
            let p0 = piece_drilled_chain(
                c_dual(width),
                c_dual(depth),
                c_dual(height),
                c_dual(corner_r),
                c_dual(c_val),
                s_z,
                round,
            );
            add10(&mut acc_reals, p0.to_reals(), -1.0);
            add10(
                &mut dp_width,
                piece_drilled_chain(
                    d_dual(width),
                    c_dual(depth),
                    c_dual(height),
                    c_dual(corner_r),
                    c_dual(c_val),
                    s_z,
                    round,
                )
                .to_duals(),
                -1.0,
            );
            add10(
                &mut dp_depth,
                piece_drilled_chain(
                    c_dual(width),
                    d_dual(depth),
                    c_dual(height),
                    c_dual(corner_r),
                    c_dual(c_val),
                    s_z,
                    round,
                )
                .to_duals(),
                -1.0,
            );
            add10(
                &mut dp_height,
                piece_drilled_chain(
                    c_dual(width),
                    c_dual(depth),
                    d_dual(height),
                    c_dual(corner_r),
                    c_dual(c_val),
                    s_z,
                    round,
                )
                .to_duals(),
                -1.0,
            );
            add10(
                &mut dp_corner,
                piece_drilled_chain(
                    c_dual(width),
                    c_dual(depth),
                    c_dual(height),
                    d_dual(corner_r),
                    c_dual(c_val),
                    s_z,
                    round,
                )
                .to_duals(),
                -1.0,
            );
            add10(
                &mut dp_treat_c,
                piece_drilled_chain(
                    c_dual(width),
                    c_dual(depth),
                    c_dual(height),
                    c_dual(corner_r),
                    d_dual(c_val),
                    s_z,
                    round,
                )
                .to_duals(),
                -1.0,
            );
        } else {
            let ej = extents[j];
            let len = extents[1 - j];
            let p0 = piece_exterior_blend(
                c_dual(ej),
                c_dual(len),
                c_dual(height),
                c_dual(c_val),
                j,
                s_j,
                s_z,
                round,
            );
            add10(&mut acc_reals, p0.to_reals(), -1.0);
            let d_ej = piece_exterior_blend(
                d_dual(ej),
                c_dual(len),
                c_dual(height),
                c_dual(c_val),
                j,
                s_j,
                s_z,
                round,
            )
            .to_duals();
            let d_len = piece_exterior_blend(
                c_dual(ej),
                d_dual(len),
                c_dual(height),
                c_dual(c_val),
                j,
                s_j,
                s_z,
                round,
            )
            .to_duals();
            if j == 0 {
                add10(&mut dp_width, d_ej, -1.0);
                add10(&mut dp_depth, d_len, -1.0);
            } else {
                add10(&mut dp_depth, d_ej, -1.0);
                add10(&mut dp_width, d_len, -1.0);
            }
            add10(
                &mut dp_height,
                piece_exterior_blend(
                    c_dual(ej),
                    c_dual(len),
                    d_dual(height),
                    c_dual(c_val),
                    j,
                    s_j,
                    s_z,
                    round,
                )
                .to_duals(),
                -1.0,
            );
            add10(
                &mut dp_treat_c,
                piece_exterior_blend(
                    c_dual(ej),
                    c_dual(len),
                    c_dual(height),
                    d_dual(c_val),
                    j,
                    s_j,
                    s_z,
                    round,
                )
                .to_duals(),
                -1.0,
            );
        }
        Some(treat_cot)
    } else {
        None
    };

    // Pieces 3 & 4: bores, cavities and bore rim finishes.
    let mut bores = Vec::new();
    for (i, span) in walls() {
        let c = cylinder(i)?;
        let axis = *c.axis.as_ref();
        if axis.cross(z).norm() > EPS || !cross_zero_grad(scalars, sym_omega[i], frame_omega, z) {
            return None;
        }
        let p: Point3 = c.center + axis * (center - c.center).dot(axis);
        let rel_center = p - center;
        let rel_cyl = p - c.center;
        let u0 = rel_center.dot(x);
        let v0 = rel_center.dot(y);
        let r = c.radius;
        let (w0, length, span_cot) = if let Some([lo, hi]) = span {
            let p_lo = surface(lo).downcast_ref::<Plane>()?;
            let p_hi = surface(hi).downcast_ref::<Plane>()?;
            if !cross_zero_grad(scalars, sym_omega[lo], frame_omega, z)
                || !cross_zero_grad(scalars, sym_omega[hi], frame_omega, z)
            {
                return None;
            }
            let a_val = (p_lo.origin - p).dot(z);
            let b_val = (p_hi.origin - p).dot(z);
            if b_val <= a_val {
                return None;
            }
            (
                0.5 * (a_val + b_val),
                b_val - a_val,
                Some(BoreEndCot {
                    lo_idx: lo,
                    hi_idx: hi,
                    delta_lo: p - p_lo.origin,
                    delta_hi: p - p_hi.origin,
                }),
            )
        } else {
            (0.0, height, None)
        };

        let pb0 = piece_bore(c_dual(u0), c_dual(v0), c_dual(w0), c_dual(r), c_dual(length));
        add10(&mut acc_reals, pb0.to_reals(), -1.0);
        let mut dp_u0 = [0.0; 10];
        let mut dp_v0 = [0.0; 10];
        let mut dp_r = [0.0; 10];
        let mut dp_w0 = [0.0; 10];
        let mut dp_len = [0.0; 10];
        let mut dp_rim_size = [0.0; 10];
        add10(
            &mut dp_u0,
            piece_bore(d_dual(u0), c_dual(v0), c_dual(w0), c_dual(r), c_dual(length)).to_duals(),
            -1.0,
        );
        add10(
            &mut dp_v0,
            piece_bore(c_dual(u0), d_dual(v0), c_dual(w0), c_dual(r), c_dual(length)).to_duals(),
            -1.0,
        );
        add10(
            &mut dp_r,
            piece_bore(c_dual(u0), c_dual(v0), c_dual(w0), d_dual(r), c_dual(length)).to_duals(),
            -1.0,
        );
        let d_len =
            piece_bore(c_dual(u0), c_dual(v0), c_dual(w0), c_dual(r), d_dual(length)).to_duals();
        if span_cot.is_some() {
            add10(
                &mut dp_w0,
                piece_bore(c_dual(u0), c_dual(v0), d_dual(w0), c_dual(r), c_dual(length))
                    .to_duals(),
                -1.0,
            );
            add10(&mut dp_len, d_len, -1.0);
        } else {
            add10(&mut dp_height, d_len, -1.0);
        }

        let rim_cot = if let Some([_, _, band]) = t.bore_finishes().find(|f| f[1] == i) {
            let (n, size, round, rc) =
                if let Some(torus) = surface(band).downcast_ref::<TorusSurface>() {
                    (
                        *torus.axis.as_ref(),
                        torus.minor_radius,
                        true,
                        BoreRimCot::Torus { band },
                    )
                } else {
                    let cone = surface(band).downcast_ref::<ConeSurface>()?;
                    let n = *cone.axis.as_ref();
                    let rise = (p - cone.apex).dot(n);
                    (
                        n,
                        rise + 0.5 * height - r,
                        false,
                        BoreRimCot::Cone { band, n },
                    )
                };
            if n.cross(z).norm() > EPS
                || !cross_zero_grad(scalars, sym_omega[band], frame_omega, z)
                || size <= 0.0
                || size >= height
            {
                return None;
            }
            let s_z = n.dot(z).signum();
            let pr0: LocalPiece = piece_bore_rim(
                c_dual(u0),
                c_dual(v0),
                c_dual(r),
                c_dual(height),
                c_dual(size),
                s_z,
                round,
            );
            add10(&mut acc_reals, pr0.to_reals(), -1.0);
            add10(
                &mut dp_u0,
                piece_bore_rim(
                    d_dual(u0),
                    c_dual(v0),
                    c_dual(r),
                    c_dual(height),
                    c_dual(size),
                    s_z,
                    round,
                )
                .to_duals(),
                -1.0,
            );
            add10(
                &mut dp_v0,
                piece_bore_rim(
                    c_dual(u0),
                    d_dual(v0),
                    c_dual(r),
                    c_dual(height),
                    c_dual(size),
                    s_z,
                    round,
                )
                .to_duals(),
                -1.0,
            );
            add10(
                &mut dp_r,
                piece_bore_rim(
                    c_dual(u0),
                    c_dual(v0),
                    d_dual(r),
                    c_dual(height),
                    c_dual(size),
                    s_z,
                    round,
                )
                .to_duals(),
                -1.0,
            );
            add10(
                &mut dp_height,
                piece_bore_rim(
                    c_dual(u0),
                    c_dual(v0),
                    c_dual(r),
                    d_dual(height),
                    c_dual(size),
                    s_z,
                    round,
                )
                .to_duals(),
                -1.0,
            );
            add10(
                &mut dp_rim_size,
                piece_bore_rim(
                    c_dual(u0),
                    c_dual(v0),
                    c_dual(r),
                    c_dual(height),
                    d_dual(size),
                    s_z,
                    round,
                )
                .to_duals(),
                -1.0,
            );
            Some(rc)
        } else {
            None
        };

        bores.push(BoreModel {
            wall: i,
            axis,
            rel_center,
            rel_cyl,
            span: span_cot,
            rim: rim_cot,
            dp_u0,
            dp_v0,
            dp_r,
            dp_w0,
            dp_len,
            dp_rim_size,
        });
    }

    let v = acc_reals[0];
    if !v.is_finite() || v <= 0.0 || !acc_reals.iter().all(|x| x.is_finite()) {
        return None;
    }
    let m = [acc_reals[1], acc_reals[2], acc_reals[3]];
    let c_loc = [m[0] / v, m[1] / v, m[2] / v];
    let s_mat = [
        [acc_reals[4], acc_reals[7], acc_reals[8]],
        [acc_reals[7], acc_reals[5], acc_reals[9]],
        [acc_reals[8], acc_reals[9], acc_reals[6]],
    ];
    let mut q_loc = [[0.0; 3]; 3];
    for a in 0..3 {
        for b_col in 0..3 {
            q_loc[a][b_col] = s_mat[a][b_col] - m[a] * m[b_col] / v;
        }
    }
    let r_cols = [
        [x.x, x.y, x.z],
        [y.x, y.y, y.z],
        [z.x, z.y, z.z],
    ];
    let mut rq = [[0.0; 3]; 3];
    for p_row in 0..3 {
        for b_col in 0..3 {
            rq[p_row][b_col] = r_cols[0][p_row] * q_loc[0][b_col]
                + r_cols[1][p_row] * q_loc[1][b_col]
                + r_cols[2][p_row] * q_loc[2][b_col];
        }
    }
    let mut q_world = [[0.0; 3]; 3];
    for p_row in 0..3 {
        for q_col in 0..3 {
            q_world[p_row][q_col] = rq[p_row][0] * r_cols[0][q_col]
                + rq[p_row][1] * r_cols[1][q_col]
                + rq[p_row][2] * r_cols[2][q_col];
        }
    }
    let diag = [
        q_world[1][1] + q_world[2][2],
        q_world[0][0] + q_world[2][2],
        q_world[0][0] + q_world[1][1],
    ];
    if !diag.iter().all(|&d| d.is_finite() && d > 0.0) {
        return None;
    }

    Some(OutputModel {
        n_surfaces: b.geometry.surfaces.len(),
        axes,
        pairs,
        corners: corner_indices,
        treatment,
        bores,
        c_loc,
        q_world,
        dp_width,
        dp_depth,
        dp_height,
        dp_corner,
        dp_treat_c,
    })
}
