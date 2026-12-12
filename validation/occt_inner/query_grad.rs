//! Active branch derivatives against fresh box builds and analytic distances.
use serde_json::{json, Value};
use vcad_kernel_primitives::make_cube;
use vcad_kernel_tessellate::{
    frozen::{capture_plan, evaluate_plan},
    FrozenQuery,
};

fn build(t: [f64; 3], o: [f64; 3]) -> (FrozenQuery, Vec<[f64; 3]>) {
    let s = make_cube(t[0], t[1], t[2]);
    let plan = capture_plan(&s, &Default::default()).unwrap();
    let mut m = evaluate_plan(&s, &plan).unwrap();
    let slopes = m
        .positions
        .iter()
        .map(|p| [p.x / t[0], p.y / t[1], p.z / t[2]])
        .collect();
    for p in &mut m.positions {
        p.x += o[0];
        p.y += o[1];
        p.z += o[2];
    }
    (FrozenQuery::new(&m).unwrap(), slopes)
}

fn main() {
    let mut rows: Vec<Value> = Vec::new();
    for t in [0., 1e7, 1e9] {
        let o = [t, -2. * t, 3. * t];
        let dims = [4., 5., 6.];
        let (q, slopes) = build(dims, o);
        let pos = |p: [f64; 3]| [0, 1, 2].map(|k| p[k] + o[k]);
        let tie = q.sample(pos([2., 2.5, 3.])).unwrap();
        assert_eq!(tie.distance, -2.);
        assert_eq!(tie.gradient.unwrap()[0].abs(), 1.);
        let touch = q.sample(pos([0.; 3])).unwrap();
        assert_eq!(touch.distance, 0.);
        assert_eq!(touch.gradient, None);
        let mut probes = Vec::new();
        for (p, expected) in [
            ([-0.5, 2., 3.], 0.5),
            ([4.5, 2., 3.], 0.5),
            ([3.5, 2., 3.], -0.5),
            ([4.5, 5.75, 2.], (0.25f64 + 0.5625).sqrt()),
            ([4.5, 5.75, 7.], (1.25f64 + 0.5625).sqrt()),
        ] {
            let x = pos(p);
            let hit = q.sample(x).unwrap();
            let g = hit.gradient.unwrap();
            let weights = hit.vertex_gradients().unwrap();
            assert!((hit.distance - expected).abs() < 1e-12);
            let mut tests = Vec::new();
            for h in [1. / 1024., 1. / 2048.] {
                for k in 0..3 {
                    let shift = |s: f64| {
                        let mut y = x;
                        y[k] += s;
                        q.sample(y).unwrap().distance
                    };
                    let resize = |s: f64| {
                        let mut y = dims;
                        y[k] += s;
                        build(y, o).0.sample(x).unwrap().distance
                    };
                    let fd = (shift(h) - shift(-h)) / (2. * h);
                    let shape = (resize(h) - resize(-h)) / (2. * h);
                    let reverse = weights
                        .iter()
                        .zip(hit.vertices)
                        .map(|(v, i)| v[k] * slopes[i as usize][k])
                        .sum::<f64>();
                    assert!((g[k] - fd).abs() < 1e-6);
                    assert!((reverse - shape).abs() < 1e-6);
                    tests.push(json!({"h":h,"axis":k,"point":g[k],"fd":fd,"resize":shape,"reverse":reverse}));
                }
            }
            probes
                .push(json!({"point":p,"distance":hit.distance,"expected":expected,"tests":tests}));
        }
        rows.push(json!({"origin":o,"probes":probes,"tie":tie.gradient,"contact":touch.gradient}));
    }
    println!("{}", serde_json::to_string_pretty(&rows).unwrap());
}
