//! Full frozen position losses, including wall interiors and extra arc samples.
use solidgrad_core::{
    program::rim_motion::RimError, seed::synthesize_single_analytical, Expr, NodeOp, Program,
    ProgramSpec,
};
use solidgrad_diff::{evaluate_with_pullback, evaluate_with_sensitivity};
use solidgrad_math::Vec3;
use solidgrad_tessellate::{
    frozen::{evaluate_plan, NodeRecipe},
    TessellationParams,
};

const GRAPH: &str = include_str!("fixtures/shared_tool.json");
const LOAD: [f64; 4] = [0.3, 0.02, -0.04, 0.07];

fn params(circle_segments: u32, height_segments: u32) -> TessellationParams {
    TessellationParams {
        circle_segments,
        height_segments,
        ..Default::default()
    }
}

fn control(paired: bool) -> Program {
    let mut spec: ProgramSpec = serde_json::from_str(GRAPH).unwrap();
    if !paired {
        spec.nodes.pop();
        spec.output = 4;
        let NodeOp::Cube { sx, .. } = &mut spec.nodes[3] else {
            unreachable!()
        };
        *sx = Expr::constant(10.);
    }
    Program::from_spec(spec).unwrap()
}

fn weights(n: usize) -> Vec<Vec3> {
    (0..n)
        .map(|i| {
            let [x, y, z] = [0, 1, 2].map(|j| (((3 * i + j) as f64) * 0.37).cos());
            Vec3::new(x, y, z)
        })
        .collect()
}

#[test]
fn every_position_agrees_with_checked_derivatives_and_edits() {
    for (paired, theta) in [(false, [2., 5.]), (true, [1.5, 4.]), (true, [1.2, 15.])] {
        let program = control(paired);
        let output = program.spec().output;
        let build = program.build_with_history(&theta).unwrap();
        let body = build.solids()[output].as_brep().unwrap();
        let plate = build.plate_graph(output).unwrap();
        let continuous = plate.vjp(LOAD).unwrap();
        for (circle, height) in [(16, 1), (24, 2), (64, 6), (128, 4)] {
            let mesh = build.mesh_graph(output, &params(circle, height)).unwrap();
            let plan = mesh.plan();
            let n = plan.nodes.len();
            let topo = plan
                .nodes
                .iter()
                .filter(|s| matches!(s, NodeRecipe::TopoVertex { .. }))
                .count();
            let arcs = plan.rim_samples().count();
            let rulings = plan.rulings().count();
            assert_eq!(n, topo + arcs + rulings);
            assert_eq!(arcs > 0, circle == 128);
            assert_eq!(rulings > 0, height > 1);
            let w = weights(n);
            let reference = evaluate_with_pullback(body, plan, &w).unwrap();
            let g = mesh.vjp(&w).unwrap();
            let joint = mesh.with_moments().unwrap();
            assert_eq!(joint.values(), plate.values());
            let combined = joint.vjp(&w, LOAD).unwrap();
            for k in 0..2 {
                let mut dir = [0.; 2];
                dir[k] = 1.;
                let (seed, stats) =
                    synthesize_single_analytical(&program, &theta, build.solids(), k, 1e-6)
                        .unwrap();
                assert_eq!(
                    (stats.local_probe_steps, stats.full_fallback_params),
                    (0, 0)
                );
                let checked = evaluate_with_sensitivity(body, plan, &seed).unwrap();
                let (moments, rates) = joint.jvp(&dir).unwrap();
                assert_eq!(rates, mesh.jvp(&dir).unwrap());
                assert_eq!(moments, plate.jvp(&dir).unwrap());
                let expected = reference.contract_checked(&seed).unwrap();
                let error = (expected - g.gradient().unwrap()[k]).abs();
                let split = (combined.gradient().unwrap()[k]
                    - expected
                    - continuous.gradient().unwrap()[k])
                    .abs();
                assert!(error < 1e-9 && split < 1e-9, "{error} {split}");
                let h = 1e-5;
                let sample = |step: f64| {
                    let mut edited = theta;
                    edited[k] += step;
                    let other = program.build_with_history(&edited).unwrap();
                    let direct = mesh.replay(&other).unwrap();
                    let independent =
                        evaluate_plan(other.solids()[output].as_brep().unwrap(), plan).unwrap();
                    assert_eq!(independent.positions.len(), direct.len());
                    let replay = direct
                        .iter()
                        .zip(&independent.positions)
                        .map(|(&a, &b)| (a - b).norm())
                        .fold(0_f64, f64::max);
                    assert!(replay < 1e-9);
                    (
                        independent.positions,
                        other.plate_graph(output).unwrap().values(),
                        replay,
                    )
                };
                let (a, ma, ea) = sample(h);
                let (b, mb, eb) = sample(-h);
                let mut forward = 0_f64;
                let mut fresh = 0_f64;
                let mut dot = 0.;
                let mut central = 0.;
                for i in 0..n {
                    let fd = (a[i] - b[i]) / (2. * h);
                    forward = forward.max((rates[i] - checked.velocities[i]).norm());
                    fresh = fresh.max((rates[i] - fd).norm());
                    dot += w[i].dot(rates[i]);
                    central += w[i].dot(fd);
                }
                for i in 0..4 {
                    dot += LOAD[i] * moments[i];
                    central += LOAD[i] * (ma[i] - mb[i]) / (2. * h);
                }
                let adjoint = (combined.gradient().unwrap()[k] - dot).abs();
                let weighted = (combined.gradient().unwrap()[k] - central).abs();
                println!("mesh,{paired},{},{},{circle},{height},{k},{topo},{arcs},{rulings},{forward:e},{error:e},{split:e},{adjoint:e},{:e},{fresh:e},{weighted:e}",theta[0],theta[1],ea.max(eb));
                assert!(forward < 1e-9 && fresh < 1e-7 && adjoint < 1e-10 && weighted < 1e-6);
            }
        }
    }
}

#[test]
fn replay_refuses_unrelated_program_and_changed_grid() {
    let a = control(true);
    let b = control(true);
    let theta = [1.5, 4.];
    let build = a.build_with_history(&theta).unwrap();
    assert!(build.mesh_graph(5, &params(0, 0)).is_err());
    let graph = build.mesh_graph(5, &params(24, 2)).unwrap();
    assert!(matches!(
        graph.replay(&b.build_with_history(&theta).unwrap()),
        Err(RimError::StaleBuild)
    ));
    assert!(matches!(
        graph.replay(&a.build_with_history(&[1.2, 4.]).unwrap()),
        Err(RimError::InvalidMesh(_))
    ));
    assert!(matches!(graph.vjp(&[]), Err(RimError::Length { .. })));
    let mut w = weights(graph.plan().nodes.len());
    w.last_mut().unwrap().x = f64::INFINITY;
    assert!(matches!(graph.vjp(&w), Err(RimError::NonFinite)));
}
