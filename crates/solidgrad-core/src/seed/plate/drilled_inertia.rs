//! Exact closed-form continuous centroidal inertia (and dual-number first
//! variations) for certified rectangular and vertically rounded plates with
//! independent cylindrical through bores, blind/stepped coaxial cavities,
//! bore rim blends, single-edge exterior blends and perimeter cap chains.
//!
//! All integrals are accumulated in the plate's orthonormal material frame
//! centered at the stock midpoint (avoiding world-origin cancellation),
//! shifted to the exact centroid via the parallel-axis theorem, and rotated
//! into world axes with dual frame vectors.

use super::{
    BRepSolid, ConeSurface, CylinderSurface, DVec3, Plane, SurfDeriv, TorusSurface, Vec3, D,
};
use std::f64::consts::PI;

const EPS: f64 = 1e-10;

#[inline]
fn scalar(x: f64) -> D {
    D::new(x, 0.)
}

/// 1D profile integrals `I(k, m) = ∫_0^1 t^k g(t)^m dt` for a unit-size
/// chamfer (`g(t) = 1 - t`) or circular fillet (`g(t) = 1 - sqrt(2t - t^2)`).
struct ProfileMoments {
    i01: f64,
    i11: f64,
    i21: f64,
    i02: f64,
    i12: f64,
    i22: f64,
    i03: f64,
    i04: f64,
}

impl ProfileMoments {
    const CHAMFER: Self = Self {
        i01: 0.5,
        i11: 1.0 / 6.0,
        i21: 1.0 / 12.0,
        i02: 1.0 / 3.0,
        i12: 1.0 / 12.0,
        i22: 1.0 / 30.0,
        i03: 0.25,
        i04: 0.2,
    };

    const FILLET: Self = Self {
        i01: 1.0 - PI / 4.0,
        i11: 5.0 / 6.0 - PI / 4.0,
        i21: 1.0 - 5.0 * PI / 16.0,
        i02: 5.0 / 3.0 - PI / 2.0,
        i12: 19.0 / 12.0 - PI / 2.0,
        i22: 59.0 / 30.0 - 5.0 * PI / 8.0,
        i03: 3.0 - 15.0 * PI / 16.0,
        i04: 83.0 / 15.0 - 7.0 * PI / 4.0,
    };

    #[inline]
    fn get(round: bool) -> &'static Self {
        if round {
            &Self::FILLET
        } else {
            &Self::CHAMFER
        }
    }
}

/// Symmetric 3x3 accumulator of volume, first moments and second moments
/// `[uu, vv, ww, uv, uw, vw]` about the stock midpoint in the local frame.
#[derive(Clone, Copy)]
pub(crate) struct LocalPiece {
    pub(crate) v: D,
    pub(crate) m: [D; 3],
    pub(crate) s: [D; 6],
}

impl LocalPiece {
    pub(crate) fn sub(&mut self, other: Self) {
        self.v = self.v - other.v;
        for k in 0..3 {
            self.m[k] = self.m[k] - other.m[k];
        }
        for k in 0..6 {
            self.s[k] = self.s[k] - other.s[k];
        }
    }

    pub(crate) fn to_reals(self) -> [f64; 10] {
        [
            self.v.real,
            self.m[0].real,
            self.m[1].real,
            self.m[2].real,
            self.s[0].real,
            self.s[1].real,
            self.s[2].real,
            self.s[3].real,
            self.s[4].real,
            self.s[5].real,
        ]
    }

    pub(crate) fn to_duals(self) -> [f64; 10] {
        [
            self.v.dual,
            self.m[0].dual,
            self.m[1].dual,
            self.m[2].dual,
            self.s[0].dual,
            self.s[1].dual,
            self.s[2].dual,
            self.s[3].dual,
            self.s[4].dual,
            self.s[5].dual,
        ]
    }
}

pub(crate) fn piece_box(width: D, depth: D, height: D) -> LocalPiece {
    let box_vol = width * depth * height;
    LocalPiece {
        v: box_vol,
        m: [scalar(0.); 3],
        s: [
            box_vol * width * width / scalar(12.),
            box_vol * depth * depth / scalar(12.),
            box_vol * height * height / scalar(12.),
            scalar(0.),
            scalar(0.),
            scalar(0.),
        ],
    }
}

pub(crate) fn piece_corners(width: D, depth: D, height: D, corner: D) -> LocalPiece {
    let a = width * scalar(0.5) - corner;
    let b_span = depth * scalar(0.5) - corner;
    let r2 = corner * corner;
    let r3 = r2 * corner;
    let r4 = r2 * r2;
    let area4 = scalar(4. - PI) * r2;
    let v_rem = height * area4;
    let s_uu = height
        * (scalar(4. - PI) * a * a * r2
            + scalar(4. / 3.) * a * r3
            + scalar(4. / 3. - PI / 4.) * r4);
    let s_vv = height
        * (scalar(4. - PI) * b_span * b_span * r2
            + scalar(4. / 3.) * b_span * r3
            + scalar(4. / 3. - PI / 4.) * r4);
    let s_ww = v_rem * height * height / scalar(12.);
    LocalPiece {
        v: v_rem,
        m: [scalar(0.); 3],
        s: [s_uu, s_vv, s_ww, scalar(0.), scalar(0.), scalar(0.)],
    }
}

pub(crate) fn piece_drilled_chain(
    width: D,
    depth: D,
    height: D,
    corner: D,
    c: D,
    s_z: f64,
    round: bool,
) -> LocalPiece {
    let pm = ProfileMoments::get(round);
    let c2 = c * c;
    let c3 = c2 * c;
    let c4 = c2 * c2;
    let a_span = width * scalar(0.5) - corner;
    let b_span = depth * scalar(0.5) - corner;
    let perim = scalar(2.) * (width + depth - scalar(4. - PI) * corner);
    let quad = scalar(-PI);
    let v_rem = c2 * (scalar(pm.i01) * perim + scalar(pm.i02) * quad * c);
    let z1 = c3 * (scalar(pm.i11) * perim + scalar(pm.i12) * quad * c);
    let z2 = c4 * (scalar(pm.i21) * perim + scalar(pm.i22) * quad * c);
    let half_h = height * scalar(0.5);
    let m_w = scalar(s_z) * (half_h * v_rem - z1);
    let s_uu = rounded_chain_second_axis(a_span, b_span, corner, c, pm);
    let s_vv = rounded_chain_second_axis(b_span, a_span, corner, c, pm);
    let s_ww = half_h * half_h * v_rem - height * z1 + z2;
    LocalPiece {
        v: v_rem,
        m: [scalar(0.), scalar(0.), m_w],
        s: [s_uu, s_vv, s_ww, scalar(0.), scalar(0.), scalar(0.)],
    }
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn piece_exterior_blend(
    extent_j: D,
    length: D,
    height: D,
    c: D,
    j: usize,
    s_j: f64,
    s_z: f64,
    round: bool,
) -> LocalPiece {
    let pm = ProfileMoments::get(round);
    let c2 = c * c;
    let c3 = c2 * c;
    let c4 = c2 * c2;
    let area = scalar(pm.i01) * c2;
    let p1 = scalar(pm.i11) * c3;
    let p2 = scalar(pm.i21) * c4;
    let pq = scalar(0.5 * pm.i12) * c4;
    let half_e = extent_j * scalar(0.5);
    let half_h = height * scalar(0.5);
    let v_rem = length * area;
    let m_j = scalar(s_j) * length * (half_e * area - p1);
    let m_w = scalar(s_z) * length * (half_h * area - p1);
    let s_jj = length * (half_e * half_e * area - extent_j * p1 + p2);
    let s_kk = v_rem * length * length / scalar(12.);
    let s_ww = length * (half_h * half_h * area - height * p1 + p2);
    let s_jw = scalar(s_j * s_z) * length * (half_e * half_h * area - (half_e + half_h) * p1 + pq);
    let (m, s) = if j == 0 {
        (
            [m_j, scalar(0.), m_w],
            [s_jj, s_kk, s_ww, scalar(0.), s_jw, scalar(0.)],
        )
    } else {
        (
            [scalar(0.), m_j, m_w],
            [s_kk, s_jj, s_ww, scalar(0.), scalar(0.), s_jw],
        )
    };
    LocalPiece { v: v_rem, m, s }
}

pub(crate) fn piece_bore(u0: D, v0: D, w0: D, r: D, length: D) -> LocalPiece {
    let v_cyl = scalar(PI) * r * r * length;
    let r2_quarter = r * r * scalar(0.25);
    LocalPiece {
        v: v_cyl,
        m: [v_cyl * u0, v_cyl * v0, v_cyl * w0],
        s: [
            v_cyl * (u0 * u0 + r2_quarter),
            v_cyl * (v0 * v0 + r2_quarter),
            v_cyl * (w0 * w0 + length * length / scalar(12.)),
            v_cyl * u0 * v0,
            v_cyl * u0 * w0,
            v_cyl * v0 * w0,
        ],
    }
}

pub(crate) fn piece_bore_rim(
    u0: D,
    v0: D,
    r: D,
    height: D,
    size: D,
    s_z: f64,
    round: bool,
) -> LocalPiece {
    let pm = ProfileMoments::get(round);
    let perim = scalar(2. * PI) * r;
    let quad = scalar(PI);
    let s2 = size * size;
    let s3 = s2 * size;
    let s4 = s2 * s2;
    let v_ann = s2 * (scalar(pm.i01) * perim + scalar(pm.i02) * quad * size);
    let z1 = s3 * (scalar(pm.i11) * perim + scalar(pm.i12) * quad * size);
    let z2 = s4 * (scalar(pm.i21) * perim + scalar(pm.i22) * quad * size);
    let r2 = r * r;
    let r3 = r2 * r;
    let r2_ann = scalar(PI * 0.25)
        * size
        * (scalar(4. * pm.i01) * r3 * size
            + scalar(6. * pm.i02) * r2 * s2
            + scalar(4. * pm.i03) * r * s3
            + scalar(pm.i04) * s4);
    let half_h = height * scalar(0.5);
    let m_w = scalar(s_z) * (half_h * v_ann - z1);
    let s_ww = half_h * half_h * v_ann - height * z1 + z2;
    LocalPiece {
        v: v_ann,
        m: [v_ann * u0, v_ann * v0, m_w],
        s: [
            r2_ann + v_ann * u0 * u0,
            r2_ann + v_ann * v0 * v0,
            s_ww,
            v_ann * u0 * v0,
            u0 * m_w,
            v0 * m_w,
        ],
    }
}

/// Integrated change in `∫ u^2 dA` when insetting a symmetric rounded
/// rectangle (straight half-spans `a = W/2 - R`, `b = D/2 - R`, corner
/// radius `R`) by `δ = c * g(t)` across `z_in = c * t` (`t ∈ [0, 1]`).
fn rounded_chain_second_axis(a: D, b: D, r: D, c: D, pm: &ProfileMoments) -> D {
    let a2 = a * a;
    let a3 = a2 * a;
    let r2 = r * r;
    let r3 = r2 * r;
    let d1 = scalar(PI) * r3
        + scalar(8.) * r2 * a
        + scalar(4.) * r2 * b
        + scalar(2. * PI) * r * a2
        + scalar(8.) * r * a * b
        + scalar(4. / 3.) * a3
        + scalar(4.) * a2 * b;
    let d2 = scalar(0.)
        - (scalar(1.5 * PI) * r2
            + scalar(8.) * r * a
            + scalar(4.) * r * b
            + scalar(PI) * a2
            + scalar(4.) * a * b);
    let d3 = scalar(PI) * r + scalar(8. / 3.) * a + scalar(4. / 3.) * b;
    let d4 = scalar(-PI / 4.);
    let c2 = c * c;
    let c3 = c2 * c;
    let c4 = c2 * c2;
    let c5 = c4 * c;
    d1 * c2 * scalar(pm.i01)
        + d2 * c3 * scalar(pm.i02)
        + d3 * c4 * scalar(pm.i03)
        + d4 * c5 * scalar(pm.i04)
}

/// True when the topology carries certified plate bore/cavity records
/// matching `plate::integrate`.
pub(crate) fn is_certified(b: &BRepSolid) -> bool {
    let t = &b.topology;
    t.plate_segments.first().is_some() || t.rounded_bore.is_some() || t.bore_finish.is_some()
}

pub(super) fn integrate(b: &BRepSolid, rates: Option<&[SurfDeriv]>) -> Option<[D; 6]> {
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
    let zero = SurfDeriv::default();
    let rate = |i: usize| rates.map_or(&zero, |ds| &ds[i]);
    let drill = cylinder(first)?;
    let z = *drill.axis.as_ref();
    let mut planes = Vec::new();
    let mut corners = Vec::new();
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
            planes.push((p, rate(i)));
        } else {
            corners.push((cylinder(i)?, rate(i)));
        }
    }
    if planes.len() != 6 || !matches!(corners.len(), 0 | 4) {
        return None;
    }
    let x = planes
        .iter()
        .map(|(p, _)| *p.normal_dir.as_ref())
        .find(|n| n.dot(z).abs() < EPS)?;
    let y = z.cross(x).normalize();
    let axes = [x, y, z];

    let origin = drill.center;
    let mut center = origin;
    let mut pairs = Vec::with_capacity(3);
    let mut d_axes = [Vec3::zeros(); 3];
    for (i, n) in axes.into_iter().enumerate() {
        let mut sides = planes
            .iter()
            .filter(|(p, _)| p.normal_dir.as_ref().cross(n).norm() < EPS);
        let mut a = sides.next()?;
        let mut b = sides.next()?;
        if (b.1.omega - a.1.omega).cross(n).norm() > EPS {
            return None;
        }
        if i == 2 && (a.1.omega - rate(first).omega).cross(z).norm() > EPS {
            return None;
        }
        if (b.0.origin - a.0.origin).dot(n) < 0. {
            std::mem::swap(&mut a, &mut b);
        }
        center = center + n * (0.5 * ((a.0.origin - origin) + (b.0.origin - origin)).dot(n));
        d_axes[i] = a.1.omega.cross(n);
        pairs.push((a, b));
    }
    // Verify the three orthogonal stock plane pairs rotate rigidly as one
    // orthonormal triad, then recover the full 3D angular velocity `omega`.
    if (d_axes[0].dot(y) + x.dot(d_axes[1])).abs() > EPS
        || (d_axes[1].dot(z) + y.dot(d_axes[2])).abs() > EPS
        || (d_axes[2].dot(x) + z.dot(d_axes[0])).abs() > EPS
    {
        return None;
    }
    let omega = (x.cross(d_axes[0]) + y.cross(d_axes[1]) + z.cross(d_axes[2])) * 0.5;
    let frame_axes = [
        DVec3::from_real_dual(x, omega.cross(x)),
        DVec3::from_real_dual(y, omega.cross(y)),
        DVec3::from_real_dual(z, omega.cross(z)),
    ];

    let mut velocity = Vec3::default();
    let mut extents = [scalar(0.); 3];
    for (i, (lo, hi)) in pairs.into_iter().enumerate() {
        let n = axes[i];
        let speed = |p: &Plane, d: &SurfDeriv| (d.vel + d.omega.cross(center - p.origin)).dot(n);
        let a = speed(lo.0, lo.1);
        let b = speed(hi.0, hi.1);
        velocity += n * ((a + b) * 0.5);
        extents[i] = D::new((hi.0.origin - lo.0.origin).dot(n), b - a);
    }
    let [width, depth, height] = extents;
    if width.real <= 0. || depth.real <= 0. || height.real <= 0. {
        return None;
    }

    // Piece 1: Full rectangular stock box centered at `center`.
    let mut acc = piece_box(width, depth, height);

    // Piece 2: Four identical vertical corner fillets (if vertically rounded).
    let mut corner = scalar(0.);
    let mut seen = 0u8;
    let has_corners = !corners.is_empty();
    for (c, d) in corners {
        let p = c.center - center;
        let (u, v) = (p.dot(x), p.dot(y));
        let quadrant = 1u8 << (2 * usize::from(u > 0.) + usize::from(v > 0.));
        let tol = 1e-8 + 4. * f64::EPSILON * c.center.coords().norm().max(center.coords().norm());
        if seen & quadrant != 0
            || c.axis.as_ref().cross(z).norm() > EPS
            || (d.omega - omega).cross(z).norm() > EPS
            || (seen != 0
                && ((corner.real - c.radius).abs() > EPS || (corner.dual - d.cyl_r).abs() > EPS))
            || (width.real * 0.5 - u.abs() - c.radius).abs() > tol
            || (depth.real * 0.5 - v.abs() - c.radius).abs() > tol
        {
            return None;
        }
        seen |= quadrant;
        corner = D::new(c.radius, d.cyl_r);
    }
    if has_corners {
        acc.sub(piece_corners(width, depth, height, corner));
    }

    // Pieces 5 & 6: Exterior single-edge blend or 8-segment perimeter cap chain.
    let treatment = t
        .exterior_blend
        .or_else(|| t.drilled_chain.map(|q| [q.cap, q.sides[0], q.base]));
    if let Some([a_idx, b_idx, strip]) = treatment {
        let normal = |i| {
            let n = *surface(i).downcast_ref::<Plane>()?.normal_dir.as_ref();
            Some(DVec3::from_real_dual(n, rate(i).omega.cross(n)))
        };
        let (na, nb) = (normal(a_idx)?, normal(b_idx)?);
        let j = axes.iter().position(|&n| nb.real().cross(n).norm() < EPS)?;
        if j > 1 || na.real().cross(z).norm() > EPS {
            return None;
        }
        let s_z = na.real().dot(z).signum();
        let s_j = nb.real().dot(axes[j]).signum();
        let edge = na
            .scale(height)
            .add(nb.scale(extents[j]))
            .scale(scalar(0.5));
        let bisector = na.add(nb);
        let ds = rate(strip);
        let (c, round) = if let Some(cyl) = cylinder(strip) {
            (D::new(cyl.radius, ds.cyl_r), true)
        } else {
            let bevel = surface(strip).downcast_ref::<Plane>()?;
            let from_plane = DVec3::from_real_dual(center - bevel.origin, velocity - ds.vel);
            (bisector.dot(edge.add(from_plane)), false)
        };
        if c.real <= 0. {
            return None;
        }
        if t.drilled_chain.is_some() {
            if !has_corners || c.real >= corner.real {
                return None;
            }
            acc.sub(piece_drilled_chain(
                width, depth, height, corner, c, s_z, round,
            ));
        } else {
            acc.sub(piece_exterior_blend(
                extents[j],
                extents[1 - j],
                height,
                c,
                j,
                s_j,
                s_z,
                round,
            ));
        }
    }

    // Pieces 3 & 4: Independent cylindrical bores, blind/stepped cavities and bore rim finishes.
    for (i, span) in walls() {
        let c = cylinder(i)?;
        let d = rate(i);
        let axis = *c.axis.as_ref();
        if axis.cross(z).norm() > EPS || (d.omega - omega).cross(z).norm() > EPS {
            return None;
        }
        let p = c.center + axis * (center - c.center).dot(axis);
        let on_line = d.vel + d.omega.cross(p - c.center);
        let dp = on_line + axis * (velocity + d.omega.cross(p - center) - on_line).dot(axis);
        let r = D::new(c.radius, d.cyl_r);
        let rel_world = DVec3::from_real_dual(p - center, dp - velocity);
        let u0 = rel_world.dot(frame_axes[0]);
        let v0 = rel_world.dot(frame_axes[1]);
        let (w0, length) = if let Some([lo, hi]) = span {
            let end = |j| {
                let plane = surface(j).downcast_ref::<Plane>()?;
                let side = rate(j);
                if (side.omega - omega).cross(z).norm() > EPS {
                    return None;
                }
                let speed = side.vel + side.omega.cross(p - plane.origin);
                Some(D::new((plane.origin - p).dot(z), (speed - dp).dot(z)))
            };
            let (a, b_end) = (end(lo)?, end(hi)?);
            if b_end.real <= a.real {
                return None;
            }
            ((a + b_end) * scalar(0.5), b_end - a)
        } else {
            (scalar(0.), height)
        };
        acc.sub(piece_bore(u0, v0, w0, r, length));

        if let Some([_, _, band]) = t.bore_finishes().find(|f| f[1] == i) {
            let db = rate(band);
            let (n, size, round) = if let Some(torus) = surface(band).downcast_ref::<TorusSurface>()
            {
                (
                    *torus.axis.as_ref(),
                    D::new(torus.minor_radius, db.torus_min),
                    true,
                )
            } else {
                let cone = surface(band).downcast_ref::<ConeSurface>()?;
                let n = *cone.axis.as_ref();
                let rise = D::new((p - cone.apex).dot(n), (dp - db.vel).dot(n));
                (n, rise + height * scalar(0.5) - r, false)
            };
            if n.cross(z).norm() > EPS
                || (db.omega - omega).cross(z).norm() > EPS
                || size.real <= 0.
                || size.real >= height.real
            {
                return None;
            }
            let s_z = n.dot(z).signum();
            acc.sub(piece_bore_rim(u0, v0, r, height, size, s_z, round));
        }
    }

    if !acc.v.real.is_finite() || acc.v.real <= 0. || !acc.v.dual.is_finite() {
        return None;
    }

    // Parallel-axis shift from stock midpoint to exact centroid in local frame.
    let s_mat = [
        [acc.s[0], acc.s[3], acc.s[4]],
        [acc.s[3], acc.s[1], acc.s[5]],
        [acc.s[4], acc.s[5], acc.s[2]],
    ];
    let mut q_loc = [[scalar(0.); 3]; 3];
    for a in 0..3 {
        for b_col in 0..3 {
            q_loc[a][b_col] = s_mat[a][b_col] - acc.m[a] * acc.m[b_col] / acc.v;
        }
    }

    // Rotate local centroidal covariance into world axes: Q_world = R * Q_loc * R^T.
    let r_cols = [
        [frame_axes[0].x, frame_axes[0].y, frame_axes[0].z],
        [frame_axes[1].x, frame_axes[1].y, frame_axes[1].z],
        [frame_axes[2].x, frame_axes[2].y, frame_axes[2].z],
    ];
    let mut rq = [[scalar(0.); 3]; 3];
    for p_row in 0..3 {
        for b_col in 0..3 {
            let mut sum = scalar(0.);
            for a in 0..3 {
                sum = sum + r_cols[a][p_row] * q_loc[a][b_col];
            }
            rq[p_row][b_col] = sum;
        }
    }
    let world_entry = |p_row: usize, q_col: usize| -> D {
        let mut sum = scalar(0.);
        for b_col in 0..3 {
            sum = sum + rq[p_row][b_col] * r_cols[b_col][q_col];
        }
        sum
    };
    let q_xx = world_entry(0, 0);
    let q_yy = world_entry(1, 1);
    let q_zz = world_entry(2, 2);
    let q_xy = world_entry(0, 1);
    let q_xz = world_entry(0, 2);
    let q_yz = world_entry(1, 2);

    let inertia = [
        q_yy + q_zz,
        q_xx + q_zz,
        q_xx + q_yy,
        scalar(0.) - q_xy,
        scalar(0.) - q_xz,
        scalar(0.) - q_yz,
    ];
    (inertia[..3].iter().all(|x| x.real > 0.)
        && inertia
            .iter()
            .all(|x| x.real.is_finite() && x.dual.is_finite()))
    .then_some(inertia)
}
