//! Rates against rebuilds.

use solidgrad_kernel::*;

/// Compare a part's rates with those of parts built a little to each side.
pub fn rates_match(make: &dyn Fn(&[Var]) -> Result<Solid>, at: &[f64], tol: f64) -> Measure {
    let of = |p: &[f64]| make(&Var::parameters(p)).unwrap().measure().unwrap();
    let m = of(at);
    let list = |m: &Measure| {
        let [x, y, z] = m.centroid.clone();
        [m.volume.clone(), m.area.clone(), x, y, z]
    };
    for k in 0..at.len() {
        let step = 1e-4 * at[k].abs().max(1.0);
        let near = |by: f64| {
            let mut p = at.to_vec();
            p[k] += by * step;
            list(&of(&p)).map(|q| q.value)
        };
        let [a, b, d, e] = [-2.0, -1.0, 1.0, 2.0].map(near);
        for (i, q) in list(&m).iter().enumerate() {
            let slope = (a[i] - 8.0 * b[i] + 8.0 * d[i] - e[i]) / (12.0 * step);
            let own = q.gradient[k].expect("the rate exists");
            let size = q.value.abs().max(slope.abs()).max(1.0);
            assert!(
                (own - slope).abs() < tol * size,
                "output {i} by {k}: {own}, rebuilt {slope}"
            );
        }
    }
    m
}
