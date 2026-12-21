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
    let (frame, base, rate) = section::<true>(b, rates, trim, None)?;
    evaluate(frame, &base, &rate)
}

fn evaluate(frame: Frame, base: &super::Flux<true>, rate: &super::Flux<true>) -> Option<[D; 6]> {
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

// The wall data come from the same orientation and closure checks as
// the value integral. Only the reverse path asks section() to keep them.
pub(super) enum Wall {
    Line(usize, Vec3, Vec3, Vec3),
    Circle(usize, Arc),
}

type Tensor = [f64; 6];

fn dot(a: Tensor, b: Tensor) -> f64 {
    a.into_iter().zip(b).map(|(x, y)| x * y).sum()
}

fn inertia([xx, yy, zz, xy, xz, yz]: Tensor) -> Tensor {
    [yy + zz, xx + zz, xx + yy, -xy, -xz, -yz]
}

/// A line takes endpoint velocities. An arc takes center and radius
/// velocities. Tangential sliding drops out of the closed section integral.
#[derive(Clone, Copy, Default)]
pub(crate) struct Load {
    pub first: Vec3,
    pub last: Vec3,
    pub radius: f64,
}

enum Response {
    Line(Vec3, Tensor, Tensor),
    Circle([Tensor; 3], Tensor),
}

/// Fixed-size local maps, independent of the number of authored parameters.
pub(crate) struct Boundary {
    walls: Vec<(usize, Response)>,
    height: Tensor,
    rotation: [Tensor; 3],
    surfaces: usize,
}

impl Boundary {
    pub(crate) fn bind(b: &BRepSolid, trim: Trim) -> Option<Self> {
        let mut walls = Vec::new();
        let (mut frame, base, zero) = section::<true>(b, None, trim, Some(&mut walls))?;
        let h = frame.height;
        let z = components(frame.z);
        let center = base.first / (1.5 * base.area);
        // Both cap translations cancel. A relative height change also
        // differentiates the axial h³ term. A common tilt rotates I.
        frame.rise = 1.;
        let value = evaluate(frame, &base, &zero)?;
        let axes = [Vec3::x(), Vec3::y(), Vec3::z()];
        let tensor = Second(value.map(|v| v.real));
        let rotation = axes.map(|axis| tensor.rotation(axis));
        // About the centroid, its own variation multiplies a zero first
        // moment. Integrate the local normal-speed basis against centered
        // products, including the axial variance of each strip.
        let strip = |flux: super::Flux<true>| {
            inertia(std::array::from_fn(|k| {
                let (i, j) = PAIRS[k];
                h * (flux.second.0[k] + flux.area * h * h * z[i] * z[j] / 12.)
            }))
        };
        let mut responses = Vec::with_capacity(walls.len());
        for wall in walls {
            let pair = match wall {
                Wall::Line(i, n, a, b) => {
                    let part = |u, v| {
                        let mut flux = super::Flux::default();
                        flux.line(a - center, b - center, u, v);
                        strip(flux)
                    };
                    (i, Response::Line(n, part(1., 0.), part(0., 1.)))
                }
                Wall::Circle(i, mut arc) => {
                    arc.center -= center;
                    let part = |radius, w| {
                        let mut flux = super::Flux::default();
                        flux.arc(&arc, radius, w);
                        strip(flux)
                    };
                    (
                        i,
                        Response::Circle(axes.map(|v| part(0., v)), part(1., Vec3::zeros())),
                    )
                }
            };
            responses.push(pair);
        }
        Some(Self {
            walls: responses,
            surfaces: b.geometry.surfaces.len(),
            height: value.map(|v| v.dual),
            rotation,
        })
    }

    pub(crate) fn transpose(&self, weights: Tensor) -> (Vec<Load>, f64, Vec3) {
        let vector =
            |m: &[Tensor; 3]| Vec3::new(dot(m[0], weights), dot(m[1], weights), dot(m[2], weights));
        let mut loads = vec![Load::default(); self.surfaces];
        for (i, response) in &self.walls {
            // Several disjoint strips can send force to the same
            // support. Preserve every strip before reversing the cut.
            let part = match response {
                Response::Line(n, a, b) => Load {
                    first: *n * dot(*a, weights),
                    last: *n * dot(*b, weights),
                    radius: 0.,
                },
                Response::Circle(c, r) => Load {
                    first: vector(c),
                    last: Vec3::zeros(),
                    radius: dot(*r, weights),
                },
            };
            loads[*i].first += part.first;
            loads[*i].last += part.last;
            loads[*i].radius += part.radius;
        }
        (loads, dot(self.height, weights), vector(&self.rotation))
    }
}
