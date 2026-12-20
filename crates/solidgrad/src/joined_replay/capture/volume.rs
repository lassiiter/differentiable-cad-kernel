//! Continuous volume on the exact construction retained by a capture.
//! The overlap and through-depth checks have already run on these inputs.
use super::*;
use std::f64::consts::PI;

/// Box volume and its differential with the selected rounds held fixed.
fn stock(s: Stock, kind: Rounds) -> (f64, Stock) {
    let [w, d, h] = s.lengths;
    let r = s.radius;
    let corners = match kind {
        Rounds::Plain => 0.,
        Rounds::Origin => 1.,
        Rounds::Vertical => 4.,
        Rounds::All => {
            // Offset of the inset box: core, planar slabs, quarter cylinders
            // and spherical octants. The radius partial keeps w,d,h fixed.
            let [a, b, c] = s.lengths.map(|x| x - 2. * r);
            let sum = a + b + c;
            let volume =
                a * b * c + 2. * r * (a * b + b * c + c * a) + PI * r * r * (sum + 4. * r / 3.);
            let section = |u: f64, v: f64| u * v + 2. * r * (u + v) + PI * r * r;
            return (
                volume,
                Stock {
                    lengths: [section(b, c), section(a, c), section(a, b)],
                    radius: (2. * PI - 8.) * r * sum - 2. * PI * r * r,
                },
            );
        }
    };
    let loss = corners * (1. - PI / 4.);
    let area = w * d - loss * r * r;
    (
        h * area,
        Stock {
            lengths: [d * h, w * h, area],
            radius: -2. * h * loss * r,
        },
    )
}

/// Union of two transversely intersecting disks. Each radius partial is
/// its exposed arc length. Translating the center along the line of centers
/// sweeps the shared chord. Avoid differentiating the individual roots.
fn opening([[a, x, y], [b, u, v]]: Tools) -> (f64, Tools) {
    let dx = u - x;
    let dy = v - y;
    let d = dx.hypot(dy);
    let exposed = |r: f64, s: f64| {
        // Half the exposed angle from the triangle half-angle formula.
        let p = ((d + r + s) * (d + r - s)).sqrt();
        let q = ((r + s - d) * (d + s - r)).sqrt();
        2. * p.atan2(q)
    };
    let alpha = exposed(a, b);
    let beta = exposed(b, a);
    let half_chord = a * alpha.sin();
    let scale = 2. * half_chord / d;
    let area = a * a * alpha + b * b * beta + d * half_chord;
    (
        area,
        [
            [2. * a * alpha, -scale * dx, -scale * dy],
            [2. * b * beta, scale * dx, scale * dy],
        ],
    )
}

impl Capture {
    fn measure(&self) -> Result<(f64, StockInputs), Refusal> {
        let (outer, mut grad) = stock(self.x.stock, self.program.kind);
        let (area, tools) = opening(self.x.operation.tools);
        let h = self.x.stock.lengths[2];
        let volume = outer - h * area;
        if !volume.is_finite() || volume <= 0. {
            return Err(Refusal::Opening);
        }
        grad.lengths[2] -= area;
        let operation = Parameters {
            tools: tools.map(|row| row.map(|v| -h * v)),
            pose: Placement::default(),
        };
        Ok((
            volume,
            StockInputs {
                stock: grad,
                operation,
            },
        ))
    }

    /// Continuous volume in cubic mm, independent of display tessellation.
    pub fn solid_volume(&self) -> Result<f64, Refusal> {
        Ok(self.measure()?.0)
    }

    /// Continuous volume partials at the accepted stock, tools and pose.
    pub fn solid_volume_gradient(&self) -> Result<StockInputs, Refusal> {
        self.active()?;
        Ok(self.measure()?.1)
    }
}
