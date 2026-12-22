//! Mass properties of a closed triangle mesh, exact for its flat triangles.

/// Mass properties at one density. Positions are in mm.
#[derive(Debug, Clone, Copy)]
pub struct MassProperties {
    /// Positive when triangles are wound outward.
    pub volume: f64,
    pub mass: f64,
    pub centroid: [f64; 3],
    /// Inertia about the centroid, in world axes.
    pub inertia: [[f64; 3]; 3],
}

/// Sums signed tetrahedra from one mesh vertex, so that a small part far from
/// the origin loses no precision. An empty volume gives infinities.
pub fn mass_properties(
    positions: &[[f64; 3]],
    triangles: &[[u32; 3]],
    density: f64,
) -> MassProperties {
    let anchor = triangles
        .first()
        .map_or([0.0; 3], |t| positions[t[0] as usize]);
    let (mut volume, mut first, mut second) = (0.0, [0.0; 3], [[0.0; 3]; 3]);
    for t in triangles {
        let [a, b, c] = t.map(|i| {
            let p = positions[i as usize];
            [0, 1, 2].map(|k| p[k] - anchor[k])
        });
        let v = (a[0] * (b[1] * c[2] - b[2] * c[1]) - a[1] * (b[0] * c[2] - b[2] * c[0])
            + a[2] * (b[0] * c[1] - b[1] * c[0]))
            / 6.0;
        volume += v;
        let s = [0, 1, 2].map(|k| a[k] + b[k] + c[k]);
        for i in 0..3 {
            first[i] += v * s[i] / 4.0;
            for j in 0..3 {
                second[i][j] += v / 20.0 * (a[i] * a[j] + b[i] * b[j] + c[i] * c[j] + s[i] * s[j]);
            }
        }
    }
    let local = first.map(|x| x / volume);
    let spread = |i: usize, j: usize| second[i][j] - first[i] * local[j];
    let mut inertia = [[0.0; 3]; 3];
    for (i, row) in inertia.iter_mut().enumerate() {
        for (j, x) in row.iter_mut().enumerate() {
            *x = density
                * if i == j {
                    spread((i + 1) % 3, (i + 1) % 3) + spread((i + 2) % 3, (i + 2) % 3)
                } else {
                    -spread(i.min(j), i.max(j))
                };
        }
    }
    MassProperties {
        volume,
        mass: density * volume,
        centroid: [0, 1, 2].map(|k| anchor[k] + local[k]),
        inertia,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn a_distant_tetrahedron_keeps_its_inertia() {
        // Unit corner: volume 1/6, centroid 1/4, spread 1/60 - 1/96 along an
        // axis and 1/120 - 1/96 across two.
        for at in [0.0, 1e6] {
            let corner = |k: usize| std::array::from_fn(|i| at + (i + 1 == k) as u8 as f64);
            let points: Vec<[f64; 3]> = (0..4).map(corner).collect();
            let tris = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];
            let m = mass_properties(&points, &tris, 2.0);
            assert!((m.volume - 1.0 / 6.0).abs() < 1e-15 && (m.mass - 1.0 / 3.0).abs() < 1e-15);
            assert!(m.centroid.iter().all(|c| (c - at - 0.25).abs() < 1e-9));
            for i in 0..3 {
                for j in 0..3 {
                    let exact = if i == j {
                        4.0 * (1.0 / 60.0 - 1.0 / 96.0)
                    } else {
                        -2.0 * (1.0 / 120.0 - 1.0 / 96.0)
                    };
                    assert!((m.inertia[i][j] - exact).abs() < 1e-15);
                }
            }
        }
    }
}
