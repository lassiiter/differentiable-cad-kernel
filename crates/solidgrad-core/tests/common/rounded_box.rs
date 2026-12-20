use solidgrad_core::{Expr, NodeOp, Program, ProgramSpec};

pub fn program() -> Program {
    let p = Expr::param;
    Program::from_spec(ProgramSpec {
        num_params: 10,
        param_names: vec![],
        output: 3,
        nodes: vec![
            NodeOp::Cube {
                sx: p(0),
                sy: p(1),
                sz: p(2),
            },
            NodeOp::Rotate {
                target: 0,
                x_deg: p(3),
                y_deg: p(4),
                z_deg: p(5),
            },
            NodeOp::Translate {
                target: 1,
                x: p(6),
                y: p(7),
                z: p(8),
            },
            NodeOp::Fillet {
                target: 2,
                radius: p(9),
            },
        ],
    })
    .unwrap()
}

pub fn boxes() -> impl Iterator<Item = [f64; 10]> {
    let controls = [
        [10., 10., 10., 0., 0., 0., 0., 0., 0., 1.5],
        [12., 7., 9., 31., 51., -99., -4., 16., 3., 0.3],
        [1., 1., 1., 90., -90., 180., 2., 3., 4., 0.05],
        [100., 314., 200., 5., 22., 41., 200., -80., 40., 35.],
    ];
    let mut state = 0xa5_f111_u64;
    let mut random = move || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        ((state >> 32) as f64) / (1_u64 << 32) as f64
    };
    let seeded = (0..16).map(move |_| {
        [
            5. + 10. * random(),
            5. + 10. * random(),
            5. + 10. * random(),
            360. * random() - 180.,
            360. * random() - 180.,
            360. * random() - 180.,
            20. * random() - 10.,
            20. * random() - 10.,
            20. * random() - 10.,
            0.1 + 2. * random(),
        ]
    });
    controls.into_iter().chain(seeded)
}
