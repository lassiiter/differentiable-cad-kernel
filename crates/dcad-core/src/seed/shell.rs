//! Propagate a fixed open-face selection through an inward plane offset.

use super::{BRepSolid, Plane, SurfDeriv, D};
use crate::program::FaceRefSpec;
use std::collections::BTreeSet;
use vcad_kernel_topo::{Face, Orientation};

fn plane<'a>(body: &'a BRepSolid, face: &Face) -> Option<&'a Plane> {
    body.geometry
        .surfaces
        .get(face.surface_index)?
        .as_any()
        .downcast_ref()
}

fn same_frame(a: &Plane, b: &Plane) -> bool {
    a.normal_dir.as_ref() == b.normal_dir.as_ref()
        && a.x_dir.as_ref() == b.x_dir.as_ref()
        && a.y_dir.as_ref() == b.y_dir.as_ref()
}

/// Only use the one-to-one construction in shell_brep_open. Every input
/// plane must reappear unchanged, followed by its offset unless it is a
/// rim. Check the actual copies, orientations and surface indices so a
/// merge or change in construction order cannot shift later derivatives.
pub(super) fn derivatives(
    source: &BRepSolid,
    result: &BRepSolid,
    previous: Option<&[SurfDeriv]>,
    thickness: D,
    selectors: &[FaceRefSpec],
    k: usize,
) -> Option<Vec<SurfDeriv>> {
    let mut used = BTreeSet::new();
    for selector in selectors {
        selector.collect_params(&mut used);
    }
    if selectors.is_empty() || used.contains(&k) {
        // A moving hint can cross a selection boundary. Keep the probe.
        return None;
    }
    let normal_only = selectors
        .iter()
        .any(|s| s.name.is_none() && s.point.is_none());
    let input = &source.topology;
    let output = &result.topology;
    if !input.solids[source.solid_id].void_shells.is_empty() {
        return None;
    }
    let mut faces = output
        .solid_faces(result.solid_id)
        .map(|id| &output.faces[id]);
    let mut seeds = Vec::with_capacity(result.geometry.surfaces.len());
    let mut rims = 0;
    for id in input.solid_faces(source.solid_id) {
        let original = &input.faces[id];
        let p = plane(source, original)?;
        let outer = faces.next()?;
        let q = plane(result, outer)?;
        if !original.inner_loops.is_empty()
            || outer.surface_index != seeds.len()
            || outer.orientation != original.orientation
            || !same_frame(p, q)
            || p.origin != q.origin
        {
            return None;
        }
        let d = match previous {
            Some(ds) => ds.get(original.surface_index)?.clone(),
            None => SurfDeriv::default(),
        };
        seeds.push(d.clone());
        if outer.inner_loops.len() == 1 {
            // A fixed world direction may cease to select a rotating rim.
            if normal_only && d.omega.cross(*p.normal_dir.as_ref()).norm() > 0. {
                return None;
            }
            rims += 1;
            continue;
        }
        let inner = faces.next()?;
        let r = plane(result, inner)?;
        let inward = match original.orientation {
            Orientation::Forward => -*p.normal_dir.as_ref(),
            Orientation::Reversed => *p.normal_dir.as_ref(),
        };
        let offset = inward * thickness.real;
        if !outer.inner_loops.is_empty()
            || !inner.inner_loops.is_empty()
            || inner.surface_index != seeds.len()
            || inner.orientation == original.orientation
            || !same_frame(p, r)
            || p.origin + offset != r.origin
        {
            return None;
        }
        // The origin moves with the wall and with its rotating offset.
        // Reversing the face affects orientation, not the plane frame.
        seeds.push(SurfDeriv {
            vel: d.vel + inward * thickness.dual + d.omega.cross(offset),
            ..d
        });
    }
    (rims > 0 && faces.next().is_none() && seeds.len() == result.geometry.surfaces.len())
        .then_some(seeds)
}

#[cfg(test)]
mod tests {
    use super::*;
    use vcad_kernel::Solid;
    use vcad_kernel_math::Vec3;

    #[test]
    fn rotated_offset_origin_and_mismatched_wall() {
        let stock = Solid::cube(20., 14., 9.);
        let top = stock
            .resolve_face(None, None, Some(Vec3::new(0., 0., 1.)))
            .unwrap();
        let part = stock.shell_open(2., &[top]).unwrap();
        let source = stock.as_brep().unwrap();
        let mut result = part.as_brep().unwrap().clone();
        let omega = Vec3::new(1., 2., 3.);
        let previous = vec![
            SurfDeriv {
                omega,
                ..Default::default()
            };
            source.geometry.surfaces.len()
        ];
        let selector = FaceRefSpec {
            name: Some("n0:top".into()),
            point: None,
            normal: None,
        };
        let check = |body: &BRepSolid| {
            derivatives(
                source,
                body,
                Some(&previous),
                D::new(2., 0.5),
                std::slice::from_ref(&selector),
                0,
            )
        };
        let seeds = check(&result).unwrap();
        let mut kept = 0;
        for f in result.topology.faces.values() {
            let p = plane(&result, f).unwrap();
            let d = &seeds[f.surface_index];
            assert_eq!(d.omega, omega);
            if d.vel.norm() != 0. {
                let inward = -*p.normal_dir.as_ref();
                assert_eq!(d.vel, inward * 0.5 + omega.cross(inward * 2.));
                kept += 1;
            }
        }
        assert_eq!(kept, 5);
        let shell = result.topology.solids[result.solid_id].outer_shell;
        result.topology.shells[shell].faces.swap(0, 1);
        assert!(check(&result).is_none());
    }
}
