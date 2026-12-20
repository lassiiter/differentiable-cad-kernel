//! A bound program in dependency order. Feature adapters own the state
//! and accumulation rule. Both passes use the same node and scalar IDs.
use super::{history::RecordedBuild, linear::Linearization, NodeOp};

pub(super) struct Traversal<Op> {
    pub nodes: Vec<(usize, Op)>,
    pub params: usize,
    pub scalars: Linearization,
}

impl RecordedBuild<'_> {
    // Called only after resolving the output's operation record.
    pub(super) fn ancestors(&self, output: usize) -> impl Iterator<Item = (usize, &NodeOp)> {
        let mut reached = vec![false; output + 1];
        reached[output] = true;
        for i in (0..=output).rev() {
            if reached[i] {
                for &parent in &self.program.parents[i] {
                    reached[parent] = true;
                }
            }
        }
        self.program
            .spec()
            .nodes
            .iter()
            .enumerate()
            .zip(reached)
            .filter_map(|(node, used)| used.then_some(node))
    }
}

impl<Op: Copy> Traversal<Op> {
    pub fn forward_ops(&self) -> impl Iterator<Item = Op> + '_ {
        self.nodes.iter().map(|&(_id, op)| {
            #[cfg(feature = "architecture-trace")]
            crate::trace::GRAPH_FORWARD.lock().unwrap().push(_id);
            op
        })
    }

    pub fn reverse_ops(&self) -> impl Iterator<Item = (usize, Op)> + '_ {
        self.nodes
            .iter()
            .enumerate()
            .rev()
            .map(|(index, &(_id, op))| {
                #[cfg(feature = "architecture-trace")]
                crate::trace::GRAPH_REVERSE.lock().unwrap().push(_id);
                (index, op)
            })
    }
}
