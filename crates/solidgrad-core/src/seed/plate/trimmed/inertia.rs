//! Unit-density centroidal inertia of a certified perpendicular extrusion.
//! Work near the section, avoiding subtraction of second moments measured
//! about a distant world origin. All tensors use xx, yy, zz, xy, xz, yz.
use super::{section, Arc, BRepSolid, Frame, SurfDeriv, Trim, Vec3, D};

const PAIRS: [(usize, usize); 6] = [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)];

fn components(v: Vec3) -> [f64; 3] {
    [v.x, v.y, v.z]
}

/// Boundary flux of q qᵀ times an affine normal velocity.
#[derive(Default)]
pub(super) struct Second([f64; 6]);

impl Second {
    pub(super) fn line(&mut self, a: Vec3, b: Vec3, length: f64, u: f64, v: f64) {
        // Integrate the cubic Bernstein products along (1-t)a + tb.
        let (a, b) = (components(a), components(b));
        for (value, (i, j)) in self.0.iter_mut().zip(PAIRS) {
            *value += length / 12.
                * ((3. * u + v) * a[i] * a[j]
                    + (u + v) * (a[i] * b[j] + b[i] * a[j])
                    + (u + 3. * v) * b[i] * b[j]);
        }
    }

    pub(super) fn arc(&mut self, arc: &Arc, k: f64, w: Vec3, area: f64, relative: Vec3) {
        // Let e be radial, t = z × e, E = ∫e and P the in-plane projector.
        // 2∫eeᵀ = angle P - [etᵀ]. For in-plane w, differentiating eeᵀ(t·w)
        // gives 3∫eeᵀ(e·w) = wEᵀ + Ewᵀ - [eeᵀ(t·w)].
        let Arc {
            a,
            b,
            z,
            r,
            angle,
            sign,
            center,
        } = *arc;
        let w = w - z * z.dot(w);
        let (ta, tb) = (z.cross(a), z.cross(b));
        let (u, v) = (ta.dot(w), tb.dot(w));
        let [a, b, ta, tb, z, c, m, w, e] =
            [a, b, ta, tb, z, center, relative, w, z.cross(a - b)].map(components);
        for (value, (i, j)) in self.0.iter_mut().zip(PAIRS) {
            let p = f64::from(i == j) - z[i] * z[j];
            let second = 0.5 * (angle * p + a[i] * ta[j] - b[i] * tb[j]);
            let third = (w[i] * e[j] + e[i] * w[j] + a[i] * a[j] * u - b[i] * b[j] * v) / 3.;
            *value += area * c[i] * c[j]
                + c[i] * m[j]
                + m[i] * c[j]
                + sign * r * r * r * (k * second + third);
        }
    }

    fn rotation(&self, spin: Vec3) -> [f64; 6] {
        // d(R S Rᵀ) = Ω S + S Ωᵀ, with Ω v = spin × v.
        let [xx, yy, zz, xy, xz, yz] = self.0;
        let rows = [
            Vec3::new(xx, xy, xz),
            Vec3::new(xy, yy, yz),
            Vec3::new(xz, yz, zz),
        ]
        .map(|row| components(spin.cross(row)));
        PAIRS.map(|(i, j)| rows[i][j] + rows[j][i])
    }
}

pub(in crate::seed::plate) fn integrate(
    b: &BRepSolid,
    rates: Option<&[SurfDeriv]>,
    trim: Trim,
) -> Option<[D; 6]> {
    let (frame, base, rate) = section::<true>(b, rates, trim)?;
    let Frame {
        height: h,
        rise: dh,
        z,
        spin,
        ..
    } = frame;
    let area = base.area / 2.;
    if !area.is_finite() || area <= 0. {
        return None;
    }
    let center = components(base.first / (3. * area));
    let dm = components(rate.first);
    let axis = components(z);
    let mut q = Second::default();
    let mut dq = [0.; 6];
    for (s, (i, j)) in PAIRS.into_iter().enumerate() {
        // div(q_i q_j q) = 4 q_i q_j in the section. For the variation
        // integrate centered products against boundary speed. The change
        // of centroid multiplies a zero centered first moment.
        let cc = center[i] * center[j];
        let section = base.second.0[s] / 4. - area * cc;
        let change = rate.second.0[s] - center[i] * dm[j] - dm[i] * center[j] + rate.area * cc;
        let axial = h * h * axis[i] * axis[j] / 12.;
        q.0[s] = h * (section + area * axial);
        dq[s] = dh * (section + 3. * area * axial) + h * (change + rate.area * axial);
    }
    let rotation = q.rotation(spin);
    let [xx, yy, zz, xy, xz, yz] = std::array::from_fn(|i| D::new(q.0[i], dq[i] + rotation[i]));
    let inertia = [yy + zz, xx + zz, xx + yy, -xy, -xz, -yz];
    (inertia[..3].iter().all(|x| x.real > 0.)
        && inertia
            .iter()
            .all(|x| x.real.is_finite() && x.dual.is_finite()))
    .then_some(inertia)
}
