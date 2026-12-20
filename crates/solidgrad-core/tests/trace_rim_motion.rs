//! Process-wide trace counters need an isolated test executable.
#![cfg(feature = "architecture-trace")]

use solidgrad_core::{program::rim_motion::RimMotion, trace, Program};
use solidgrad_math::Vec3;

#[test]
fn one_implicit_solve_and_transpose_per_rim_station() {
    let program = Program::from_json(include_str!("fixtures/shared_tool.json")).unwrap();
    let build = program.build_with_history(&[1.5, 4.]).unwrap();
    let construction = trace::take();
    assert_eq!((construction.full_builds, construction.built_nodes), (1, 6));
    let mut count = 0;
    for rule in build.rim_rules(5).unwrap() {
        let rates = RimMotion {
            radius: 1.,
            ..Default::default()
        };
        let v = rule.jvp(rates).unwrap();
        count += v.len();
        let pullback = rule.vjp(&vec![Vec3::x(); v.len()]).unwrap();
        pullback.contract_checked(rates).unwrap();
        pullback
            .contract_checked(RimMotion {
                tool: Vec3::x(),
                ..Default::default()
            })
            .unwrap();
    }
    let work = trace::take();
    assert!(count > 0);
    assert_eq!(
        work,
        trace::Work {
            rim_solves: count,
            rim_transposes: count,
            ..Default::default()
        }
    );
    println!("Local derivative work {work:?}");
}
