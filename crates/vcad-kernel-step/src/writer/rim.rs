//! Write the intersection shared by two quarter-round rims. Use cubic
//! Hermite segments, preserving endpoints and the common tangent at knots.
use super::*;
use vcad_kernel_geom::RimIntersection;

impl StepWriter<'_> {
    pub(super) fn rim_curve(&self, edge: EdgeId) -> Option<(RimIntersection, bool)> {
        let t = &self.solid.topology;
        let (a, b) = t.edge_faces(edge);
        let torus = |f: FaceId| {
            self.solid.geometry.surfaces[t.faces[f].surface_index]
                .as_any()
                .downcast_ref::<TorusSurface>()
        };
        let he = t.edges[edge].half_edge;
        RimIntersection::between(
            torus(a?)?,
            torus(b?)?,
            t.vertices[t.half_edges[he].origin].point,
            t.vertices[t.half_edge_dest(he)].point,
        )
    }

    pub(super) fn write_rim_curve(
        &mut self,
        curve: RimIntersection,
        reverse: bool,
        start: VertexId,
        end: VertexId,
    ) -> Result<(u64, bool), StepError> {
        let at = |t: f64| {
            if reverse {
                let (p, d) = curve.sample(1. - t);
                (p, -d)
            } else {
                curve.sample(t)
            }
        };
        let mut n = 8;
        let points = 'refine: loop {
            if n > 2048 {
                return Err(StepError::InvalidGeometry(
                    "rim curve exceeds STEP fit tolerance".into(),
                ));
            }
            let h = 1. / n as f64;
            let mut pts = vec![at(0.).0];
            for i in 0..n {
                let t = h * i as f64;
                let (p, u) = at(t);
                let (q, v) = at(t + h);
                let a = p + u * (h / 3.);
                let b = q - v * (h / 3.);
                // Check off-knot samples in physical units before emitting.
                for f in [0.25, 0.5, 0.75] {
                    let g = 1. - f;
                    let fit = p
                        + (a - p) * (3. * g * g * f)
                        + (b - p) * (3. * g * f * f)
                        + (q - p) * (f * f * f);
                    if (fit - at(t + h * f).0).norm() > 1e-9 {
                        n *= 2;
                        continue 'refine;
                    }
                }
                pts.extend([a, b, q]);
            }
            break pts;
        };
        let refs = points
            .iter()
            .map(|p| {
                let id = self.alloc_id();
                self.emit(id, &write_cartesian_point(p, ""));
                format!("#{id}")
            })
            .collect::<Vec<_>>()
            .join(",");
        let mult = (0..=n)
            .map(|i| if i == 0 || i == n { "4" } else { "3" })
            .collect::<Vec<_>>()
            .join(",");
        let knots = (0..=n)
            .map(|i| format!("{i}."))
            .collect::<Vec<_>>()
            .join(",");
        let cid = self.alloc_id();
        self.emit(cid,&format!("B_SPLINE_CURVE_WITH_KNOTS('',3,({refs}),.UNSPECIFIED.,.F.,.F.,({mult}),({knots}),.UNSPECIFIED.)"));
        let eid = self.alloc_id();
        self.emit(
            eid,
            &write_edge_curve(
                "",
                self.vertex_map[&start],
                self.vertex_map[&end],
                cid,
                true,
            ),
        );
        Ok((eid, true))
    }
}
