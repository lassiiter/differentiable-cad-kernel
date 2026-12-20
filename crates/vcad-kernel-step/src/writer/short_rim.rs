//! Recover the two supports of short chord runs left without twins by sewing.
use super::{Dir3, FaceId, HashMap, Point3, StepWriter, VertexId};

#[derive(Default)]
pub(super) struct OrphanFaces(HashMap<(VertexId, VertexId), Uses>);

enum Uses {
    One(FaceId),
    Two(FaceId, FaceId),
    Ambiguous,
}

impl OrphanFaces {
    // A reversed wall and its cap can traverse an edge in the same
    // direction. Match exact vertex IDs independently of loop order.
    pub(super) fn insert(&mut self, a: VertexId, b: VertexId, face: FaceId) {
        self.0
            .entry((a.min(b), a.max(b)))
            .and_modify(|uses| {
                *uses = match *uses {
                    Uses::One(other) if other != face => {
                        Uses::Two(other.min(face), other.max(face))
                    }
                    _ => Uses::Ambiguous,
                };
            })
            .or_insert(Uses::One(face));
    }

    fn pair(&self, a: VertexId, b: VertexId) -> Option<(FaceId, FaceId)> {
        match *self.0.get(&(a.min(b), a.max(b)))? {
            Uses::Two(f, g) => Some((f, g)),
            _ => None,
        }
    }
}

impl StepWriter<'_> {
    /// One to three chords are insufficient to distinguish an arc from a
    /// sparse polygon by point fitting. Require the same cap and cylinder
    /// along the whole run and a monotone turn through at most a quadrant.
    pub(super) fn short_rim(
        &self,
        vertices: &[VertexId],
        points: &[Point3],
    ) -> Option<(Point3, f64, Dir3)> {
        if !(2..=4).contains(&vertices.len()) || vertices.len() != points.len() {
            return None;
        }
        let pair = self.orphan_faces.pair(vertices[0], vertices[1])?;
        let arc = self.cap_arc(pair, points[0], *points.last()?)?;
        if vertices.len() > 2 {
            for (v, p) in vertices.windows(2).zip(points.windows(2)) {
                if self.orphan_faces.pair(v[0], v[1])? != pair {
                    return None;
                }
                let (_, _, normal) = self.cap_arc(pair, p[0], p[1])?;
                if normal.as_ref().dot(*arc.2.as_ref()) <= 0. {
                    return None;
                }
            }
        }
        Some(arc)
    }
}
