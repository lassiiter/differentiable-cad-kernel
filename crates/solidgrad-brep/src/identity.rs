//! Process-local identity for construction records. The producer owns the
//! arena labels and verifies that its keys survived construction.

use solidgrad_topo::FaceId;
use std::sync::atomic::{AtomicU64, Ordering};

/// Identity of one operation execution. This cannot resolve a named selection,
/// establish representation fidelity or certify a derivative.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub struct BuildId(u64);

/// Issues references while an operation is being recorded. A reader can
/// compare build IDs but cannot create more references in a finished build.
pub struct BuildScope(BuildId);

impl BuildScope {
    /// Start a new recording. Refuse exhaustion instead of recycling an ID.
    pub fn new() -> Option<Self> {
        static NEXT: AtomicU64 = AtomicU64::new(1);
        // Keep compatibility with Rust versions predating try_update.
        #[allow(deprecated)]
        NEXT.fetch_update(Ordering::Relaxed, Ordering::Relaxed, |n| n.checked_add(1))
            .ok()
            .map(|id| Self(BuildId(id)))
    }

    /// Qualify a key with the operation's arena and execution.
    pub fn face<S>(&self, space: S, key: FaceId) -> FaceRef<S> {
        FaceRef {
            build: self.0,
            space,
            key,
        }
    }
}

/// A face in one arena of one execution. The producer defines the space
/// type so a consumer cannot confuse arenas of unrelated feature families.
#[derive(Clone, Copy, Debug, Eq, PartialEq, Hash)]
pub struct FaceRef<S> {
    build: BuildId,
    space: S,
    key: FaceId,
}

impl<S: Copy> FaceRef<S> {
    /// Operation execution that issued this reference.
    pub fn build_id(self) -> BuildId {
        self.build
    }

    /// Which topology owns the key.
    pub fn space(self) -> S {
        self.space
    }

    /// Only meaningful within this build and space.
    pub fn key(self) -> FaceId {
        self.key
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use solidgrad_topo::Topology;
    use std::collections::HashSet;

    #[test]
    fn same_key_in_distinct_arenas_and_parallel_builds() {
        let (_, key, _) = Topology::new().make_vertex_face_shell(Default::default(), 0);
        let scope = BuildScope::new().unwrap();
        let input = scope.face("input", key);
        let output = scope.face("output", key);
        assert_eq!(input, scope.face("input", key));
        assert_ne!(input, output);
        assert_eq!(input.build_id(), output.build_id());
        assert_eq!(input.key(), output.key());

        let workers: Vec<_> = (0..4)
            .map(|_| {
                std::thread::spawn(move || {
                    (0..64)
                        .map(|_| BuildScope::new().unwrap().face("input", key))
                        .collect::<Vec<_>>()
                })
            })
            .collect();
        let mut ids = HashSet::from([input.build_id()]);
        for worker in workers {
            for face in worker.join().unwrap() {
                assert_ne!(input, face);
                assert!(ids.insert(face.build_id()));
            }
        }
    }
}
