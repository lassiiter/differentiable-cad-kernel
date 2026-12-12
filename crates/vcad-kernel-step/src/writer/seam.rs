//! Preserve both sides of a full cylindrical wall when a distant placement
//! makes reconstructing a periodic seam from its 3D line unreliable.
use super::*;

#[derive(Clone, Copy)]
pub(super) struct Seam {
    pub(super) surface: usize,
    height: f64,
    sign: f64,
}

impl StepWriter<'_> {
    pub(super) fn distant_seams(&self) -> HashMap<EdgeId, Seam> {
        let topo = &self.solid.topology;
        let mut result = HashMap::new();
        for (id, edge) in &topo.edges {
            let h = &topo.half_edges[edge.half_edge];
            let (Some(twin), Some(lid)) = (h.twin, h.loop_id) else {
                continue;
            };
            let other = &topo.half_edges[twin];
            if other.loop_id != Some(lid)
                || other.edge != Some(id)
                || self.plan.edge_chain.contains_key(&id)
            {
                continue;
            }
            let Some(face) = topo.loops[lid].face else {
                continue;
            };
            let surface = topo.faces[face].surface_index;
            let Some(c) = self.solid.geometry.surfaces[surface]
                .as_any()
                .downcast_ref::<CylinderSurface>()
            else {
                continue;
            };
            if use_circular_extrusion(c) || !distant_axis(c) {
                continue;
            }
            let a = topo.vertices[h.origin].point;
            let b = topo.vertices[other.origin].point;
            if let Some(seam) = Seam::at_reference(c, a, b, surface) {
                result.insert(id, seam);
            }
        }
        result
    }

    // A fitted rim normal can drift by a few parts in 1e8 at a large
    // placement. Use the signed axis of the actual supporting cylinder
    // only when the fit agrees to roundoff at a known seam endpoint.
    pub(super) fn rim_axis(
        &self,
        start: u64,
        end: u64,
        center: Point3,
        radius: f64,
        normal: Dir3,
    ) -> Option<Dir3> {
        let index = match (self.seam_vertices.get(&start), self.seam_vertices.get(&end)) {
            (Some(&i), Some(&j)) if i == j => i?,
            (Some(&i), None) | (None, Some(&i)) => i?,
            _ => return None,
        };
        let cylinder = self.solid.geometry.surfaces[index]
            .as_any()
            .downcast_ref::<CylinderSurface>()?;
        let axis = *cylinder.axis.as_ref();
        let tol = roundoff(cylinder);
        if (radius - cylinder.radius).abs() > tol
            || (center - cylinder.center).cross(axis).norm() > tol
            || axis.cross(*normal.as_ref()).norm() * radius > tol
        {
            return None;
        }
        Some(if axis.dot(*normal.as_ref()) > 0. {
            cylinder.axis
        } else {
            Dir3::new_normalize(-axis)
        })
    }

    pub(super) fn index_seam_vertices(&mut self) {
        let topo = &self.solid.topology;
        for (&id, seam) in &self.seams {
            let h = topo.edges[id].half_edge;
            for v in [topo.half_edges[h].origin, topo.half_edge_dest(h)] {
                self.seam_vertices
                    .entry(self.vertex_map[&v])
                    .and_modify(|slot| *slot = None)
                    .or_insert(Some(seam.surface));
            }
        }
    }

    pub(super) fn write_seam(&mut self, line: u64, seam: Seam) -> u64 {
        let mut trace = |u: f64| {
            let point = self.alloc_id();
            self.emit(
                point,
                &format!("CARTESIAN_POINT('', ({u:.16E}, {:.16E}))", seam.height),
            );
            let dir = self.alloc_id();
            self.emit(dir, &format!("DIRECTION('', (0., {:.1}))", seam.sign));
            let vector = self.alloc_id();
            self.emit(vector, &format!("VECTOR('', #{dir}, 1.)"));
            let path = self.alloc_id();
            self.emit(path, &format!("LINE('', #{point}, #{vector})"));
            let ctx = self.alloc_id();
            self.emit(ctx, "( GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE','') )");
            let rep = self.alloc_id();
            self.emit(
                rep,
                &format!("DEFINITIONAL_REPRESENTATION('',(#{path}),#{ctx})"),
            );
            let pc = self.alloc_id();
            self.emit(
                pc,
                &format!("PCURVE('',#{},#{rep})", self.surface_map[&seam.surface]),
            );
            pc
        };
        // In the (u,v) domain an ascending line bounds the right side
        // of the rectangle when traversing its positive boundary.
        let mut ids = [trace(0.), trace(std::f64::consts::TAU)];
        if seam.sign > 0. {
            ids.reverse();
        }
        let id = self.alloc_id();
        self.emit(
            id,
            &format!(
                "SEAM_CURVE('',#{line},(#{},#{}),.CURVE_3D.)",
                ids[0], ids[1]
            ),
        );
        id
    }
}

fn roundoff(c: &CylinderSurface) -> f64 {
    let center = c.center - Point3::origin();
    let scale = center.x.abs().max(center.y.abs()).max(center.z.abs());
    (8. * f64::EPSILON * scale).min(1e-5 * c.radius).min(1e-4)
}

impl Seam {
    fn at_reference(c: &CylinderSurface, a: Point3, b: Point3, surface: usize) -> Option<Self> {
        let axis = *c.axis.as_ref();
        let radial = *c.ref_dir.as_ref() * c.radius;
        let tol = roundoff(c);
        // Bound roundoff only. Never move a seam at another longitude
        // onto the reference meridian, or turn a short edge into a seam.
        let offset = |p: Point3| {
            let v = p - c.center;
            let axial = v.dot(axis);
            ((v - axis * axial - radial).norm() <= tol).then_some(axial)
        };
        let height = offset(a)?;
        let span = offset(b)? - height;
        // Project the actual serialized start relative to the serialized
        // carrier origin. At 1e9 mm, rounding the two points independently
        // in write_cartesian_point can shift their difference by > 1e-7 mm.
        let serialized = |p: Point3| {
            let number = |x: f64| format!("{x:.15E}").parse::<f64>().unwrap();
            Point3::new(number(p.x), number(p.y), number(p.z))
        };
        let height = (serialized(a) - serialized(c.center)).dot(axis);
        (span.abs() > 16. * tol).then_some(Self {
            surface,
            height,
            sign: span.signum(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use vcad_kernel_math::Transform;

    #[test]
    fn fitted_rims_require_one_matching_seam_and_a_roundoff_scale_error() {
        let mut s = vcad_kernel_primitives::make_cylinder(3., 8., 32);
        let center = Point3::new(1e9, -2e9, 3e9);
        let c = CylinderSurface::with_axis(center, Vec3::new(0., 1., 1.), 3.);
        let n = *c.axis.as_ref();
        s.geometry.surfaces[0] = Box::new(c);
        let mut writer = StepWriter::with_start_id(&s, 1);
        writer.seam_vertices.insert(10, Some(0));
        let drift = Dir3::new_normalize(-n + Vec3::x() * 1e-8);
        let rim = center + n * 8.;
        let aligned = writer.rim_axis(11, 10, rim, 3., drift).unwrap();
        assert!((*aligned.as_ref() + n).norm() < 1e-14);
        assert!(writer.rim_axis(11, 12, rim, 3., drift).is_none());
        assert!(writer.rim_axis(10, 11, rim, 3.001, drift).is_none());
        assert!(writer
            .rim_axis(10, 11, rim + Vec3::x() * 0.001, 3., drift)
            .is_none());
        assert!(writer
            .rim_axis(10, 11, rim, 3., Dir3::new_normalize(Vec3::x()))
            .is_none());
        writer.seam_vertices.insert(11, None);
        assert!(writer.rim_axis(10, 11, rim, 3., drift).is_none());
    }

    #[test]
    fn reference_trace_uses_serialized_coordinates() {
        let angle = 31_f64.to_radians();
        let n = Vec3::new(0., -angle.sin(), angle.cos());
        let base = Point3::new(1e9, -2e9, 3e9);
        let mut c = CylinderSurface::with_axis(base - n, n, 3.);
        c.ref_dir = Dir3::new_normalize(Vec3::x());
        let a = base + n * 8. + Vec3::x() * 3.;
        let b = base + Vec3::x() * 3.;
        let seam = Seam::at_reference(&c, a, b, 0).unwrap();
        let decode = |p: Point3| {
            let text = write_cartesian_point(&p, "");
            let values: Vec<f64> = text
                .split('(')
                .next_back()
                .unwrap()
                .trim_end_matches(')')
                .split(',')
                .map(|s| s.trim().parse().unwrap())
                .collect();
            Point3::new(values[0], values[1], values[2])
        };
        let h = (decode(a) - decode(c.center)).dot(c.axis.as_ref());
        assert_eq!(seam.height, h);
        assert!((h - (a - c.center).dot(c.axis.as_ref())).abs() > 1e-7);
        assert_eq!(seam.sign, -1.);
        assert_eq!(Seam::at_reference(&c, b, a, 0).unwrap().sign, 1.);
        assert!(Seam::at_reference(&c, a, a, 0).is_none());
        assert!(Seam::at_reference(&c, a, b + Vec3::x() * 1e-3, 0).is_none());
        let shift = Vec3::x() * 6.;
        assert!(Seam::at_reference(&c, a - shift, b - shift, 0).is_none());
    }

    #[test]
    fn tilted_full_wall_has_a_paired_seam_only_at_extreme_offsets() {
        for (distance, count) in [(0., 0), (1e7, 0), (1e9, 1)] {
            let mut s = vcad_kernel_primitives::make_cylinder(3., 8., 32);
            let transform = Transform::translation(distance, -2. * distance, 3. * distance)
                .then(&Transform::rotation_x(31_f64.to_radians()));
            for (_, vertex) in &mut s.topology.vertices {
                vertex.point = transform.apply_point(&vertex.point);
            }
            for surface in &mut s.geometry.surfaces {
                *surface = surface.transform(&transform);
            }
            let raw = write_step_to_buffer(&s).unwrap();
            let txt = std::str::from_utf8(&raw).unwrap();
            assert_eq!(txt.matches("SEAM_CURVE(").count(), count);
            assert_eq!(txt.matches("PCURVE(").count(), count * 2);
            if count == 1 {
                assert!(txt.contains("SURFACE_OF_LINEAR_EXTRUSION("));
                assert!(txt.contains("6.2831853071795862E0"));
            }
            let read = crate::read_step_from_buffer_with_report(&raw).unwrap();
            assert_eq!(read.solids.len(), 1);
            assert_eq!(read.report.total_skipped_faces(), 0);
            assert_eq!(read.report.open_shell_count(), 0);
        }
    }
}
