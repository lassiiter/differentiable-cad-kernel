//! Batch writer for scripts/validate_spline_exchange.py. Export the built
//! solid, then import it through dcad and write the result separately.
use std::io::{self, BufRead};
use std::path::PathBuf;
use vcad_kernel_math::Point3;
use vcad_kernel_nurbs::{BSplineSurface, NurbsSurface, WeightedPoint};
use vcad_kernel_primitives::make_cube;
use vcad_kernel_step::{read_step, write_step};

fn main() {
    let dir = PathBuf::from(std::env::args_os().nth(1).expect("output directory"));
    for (i, line) in io::stdin().lock().lines().enumerate() {
        let [x, y, z, lift, weight, a, b]: [f64; 7] = line
            .unwrap()
            .split_whitespace()
            .map(|s| s.parse().unwrap())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        let mut body = make_cube(x, y, z);
        let points: Vec<_> = (0..16)
            .map(|j| {
                let top = if j == 5 { z + lift } else { z };
                Point3::new(x * ((j % 4) as f64) / 3., y * ((j / 4) as f64) / 3., top)
            })
            .collect();
        let k = |s| vec![0., 0., 0., 0., s, s, s, s];
        body.geometry.surfaces[1] = if weight == 1. {
            Box::new(BSplineSurface::new(points, 4, 4, k(a), k(b), 3, 3))
        } else {
            let poles = points
                .into_iter()
                .enumerate()
                .map(|(j, p)| WeightedPoint::new(p, if j == 5 { weight } else { 1. }))
                .collect();
            Box::new(NurbsSurface::new(poles, 4, 4, k(a), k(b), 3, 3))
        };
        let path = dir.join(format!("{i}.step"));
        let result = write_step(&body, &path).and_then(|_| read_step(&path));
        match result {
            Ok(parts) if parts.len() == 1 => {
                if let Err(e) = write_step(&parts[0], dir.join(format!("{i}-read.step"))) {
                    eprintln!("case {i} re-export failed: {e}");
                }
            }
            Ok(parts) => eprintln!("case {i} reimported {} solids", parts.len()),
            Err(e) => eprintln!("case {i} transfer failed: {e}"),
        }
    }
}
