//! One test in its own executable because the counters span Rayon workers.
#![cfg(feature = "architecture-trace")]

use solidgrad_core::{trace, Capture, Expr, NodeOp, Program, ProgramSpec};
use std::sync::Arc;

#[test]
fn distinguish_incremental_probes_full_rebuilds_and_cache_hits() {
    let program = Arc::new(
        Program::from_spec(ProgramSpec {
            num_params: 1,
            param_names: vec!["radius".into()],
            nodes: vec![NodeOp::Prism {
                sides: 6,
                radius: Expr::param(0),
                height: Expr::constant(4.0),
            }],
            output: 0,
        })
        .unwrap(),
    );

    for retain in [true, false] {
        let cap =
            Capture::new_with_options(program.clone(), vec![3.0], 24, 2, None, retain).unwrap();
        let build = trace::take();
        assert_eq!((build.full_builds, build.built_nodes), (1, 1));
        let weights = vec![[1., 0., 0.]; cap.positions().len()];
        let (first, _) = cap.backward(&weights, 1e-6).unwrap();
        let work = trace::take();
        assert_eq!(work.built_nodes, 2);
        assert_eq!(work.full_builds, if retain { 0 } else { 2 });
        assert_eq!(work.output_probes, usize::from(!retain));
        assert_eq!(work.local_probes, usize::from(retain));
        assert_eq!(work.contractions, 1);
        let (cached, _) = cap.backward(&weights, 1e-6).unwrap();
        assert_eq!(first, cached);
        let reuse = trace::take();
        assert_eq!(
            reuse,
            trace::Work {
                contractions: 1,
                checked_rows: work.checked_rows,
                ..Default::default()
            }
        );
        assert_eq!(trace::take(), trace::Work::default());
    }
}
