//! STEP file writer: converts BRepSolid to STEP format.

mod bore;
mod parameter;
mod planar;
mod rim;
mod seam;
mod short_rim;
mod sketch;

use std::collections::HashMap;
use std::io::Write;
use std::path::Path;

use crate::entities::{
    bilinear_planar_to_placement, compress_knots, cylinder_to_placement, plane_to_placement,
    sphere_to_placement, torus_to_placement, write_advanced_face, write_axis2_placement_3d,
    write_bspline_control_points, write_bspline_surface_with_knots, write_cartesian_point,
    write_closed_shell, write_conical_surface, write_cylindrical_surface, write_direction,
    write_edge_curve, write_edge_loop, write_face_bound, write_manifold_solid_brep,
    write_oriented_edge, write_plane, write_spherical_surface, write_toroidal_surface,
    write_vertex_point, AxisPlacement,
};
use crate::error::StepError;
use crate::reconstruct::{
    canonical_split, classify_chain, fit_tol, plan_edge_merges, ChainGeom, ChainPlan,
    EdgeMergePlan, SegEnd,
};

use solidgrad_geom::{
    BilinearSurface, ConeSurface, CylinderSurface, Plane, SphereSurface, SurfaceKind, TorusSurface,
};
use solidgrad_math::{Dir3, Point3, Vec3};
use solidgrad_nurbs::{BSplineSurface, NurbsSurface};
use solidgrad_primitives::BRepSolid;
use solidgrad_topo::{EdgeId, FaceId, HalfEdgeId, LoopId, Orientation, VertexId};

fn distant_axis(cyl: &CylinderSurface) -> bool {
    let center = cyl.center - Point3::origin();
    center.cross(*cyl.axis.as_ref()).norm() > 1e6 * cyl.radius.abs()
}

/// For cylinders far from the world axis, OCCT can classify points well
/// inside a bore as lying on its boundary or invert the whole shell. A
/// circular extrusion describes exactly the same surface. Keep the usual
/// carrier near the origin and for tilted axes when the uncertainty of
/// subtracting world coordinates exceeds the 1e-7 mm edge tolerance. In
/// that regime OCCT can fail to orient the trims of a tilted extrusion.
/// The writer separately handles walls with a proven reference seam.
fn use_circular_extrusion(cyl: &CylinderSurface) -> bool {
    let axis = *cyl.axis.as_ref();
    let center = cyl.center - Point3::origin();
    let scale = center.x.abs().max(center.y.abs()).max(center.z.abs());
    let aligned = [axis.x, axis.y, axis.z]
        .iter()
        .filter(|v| v.abs() > 1e-14)
        .count() == 1;
    distant_axis(cyl) && (aligned || f64::EPSILON * scale <= 1e-7)
}

/// Write a BRepSolid to a STEP file.
///
/// # Arguments
///
/// * `solid` - The B-rep solid to write
/// * `path` - Output file path
pub fn write_step(solid: &BRepSolid, path: impl AsRef<Path>) -> Result<(), StepError> {
    let buffer = write_step_to_buffer(solid)?;
    std::fs::write(path, buffer)?;
    Ok(())
}

/// Write a BRepSolid to a STEP format byte buffer.
///
/// # Arguments
///
/// * `solid` - The B-rep solid to write
///
/// # Returns
///
/// The STEP file contents as bytes.
pub fn write_step_to_buffer(solid: &BRepSolid) -> Result<Vec<u8>, StepError> {
    write_step_solids_to_buffer(&[(solid, "Solid")])
}

/// Write a solid only when every emitted shell edge is traversed exactly
/// once in each direction. This checks incidence after reconstruction. It
/// cannot prove that the surfaces meet or that the shell is connected.
/// Also reject clipped sketch edges at or below the STEP reader's
/// 1e-7 mm resolution. The unchecked writer preserves the source B-rep.
pub fn write_step_to_buffer_checked(solid: &BRepSolid) -> Result<Vec<u8>, StepError> {
    if let Some(length) = sketch::short_clip_edge(solid) {
        return Err(StepError::InvalidGeometry(format!(
            "clipped sketch edge ({length:.3e} mm) is at or below the 1e-7 mm STEP reader tolerance"
        )));
    }
    write_bodies(&[(solid, "Solid", None)], true)
}

/// Write several BRepSolids into a single STEP file.
///
/// Each entry is `(solid, name)`; the name lands on the
/// `MANIFOLD_SOLID_BREP` entity so downstream CAD shows one body per part.
///
/// # Arguments
///
/// * `solids` - The B-rep solids to write, with per-body names
///
/// # Returns
///
/// The STEP file contents as bytes.
pub fn write_step_solids_to_buffer(solids: &[(&BRepSolid, &str)]) -> Result<Vec<u8>, StepError> {
    let styled: Vec<(&BRepSolid, &str, Option<[f64; 3]>)> =
        solids.iter().map(|(s, n)| (*s, *n, None)).collect();
    write_step_solids_styled_to_buffer(&styled)
}

/// [`write_step_solids_to_buffer`] with an optional surface colour per
/// solid (sRGB, 0..1). Colours are written the AP214 way every CAD reader
/// understands — `STYLED_ITEM` on the `MANIFOLD_SOLID_BREP` through
/// `SURFACE_STYLE_USAGE` … `COLOUR_RGB`, gathered in a
/// `MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION` — so a body
/// imported coloured comes back out coloured in Fusion, Onshape, SolidWorks
/// and FreeCAD.
pub fn write_step_solids_styled_to_buffer(
    solids: &[(&BRepSolid, &str, Option<[f64; 3]>)],
) -> Result<Vec<u8>, StepError> {
    write_bodies(solids, false)
}

fn write_bodies(
    solids: &[(&BRepSolid, &str, Option<[f64; 3]>)],
    check_incidence: bool,
) -> Result<Vec<u8>, StepError> {
    if solids.is_empty() {
        return Err(StepError::InvalidGeometry(
            "no solids to write to STEP".into(),
        ));
    }
    let mut entities: Vec<String> = Vec::new();
    let mut next_id = 1;
    let mut solid_ids: Vec<u64> = Vec::new();
    let mut uncertainty = 1e-6;
    for (solid, name, _) in solids {
        let joined = sketch::original_arc(solid);
        let mut writer = StepWriter::with_start_id(joined.as_ref().unwrap_or(solid), next_id);
        writer.check_incidence = check_incidence;
        if let Some(order) = sketch::notch_order(writer.solid) {
            writer.reversed_cap = order.reverse;
            // The representation context covers every body in the file.
            if solids.len() == 1 {
                writer.first_wall = Some(order.wall);
            }
        }
        solid_ids.push(writer.write_entities(name)?);
        if writer.first_wall.is_some() {
            uncertainty = sketch::FINE;
        }
        next_id = writer.next_id;
        entities.extend(writer.output);
    }
    // Product/representation anchor: without this layer (context with UNITS,
    // ADVANCED_BREP_SHAPE_REPRESENTATION, PRODUCT chain, and the
    // SHAPE_DEFINITION_REPRESENTATION that ties them together) conforming
    // importers traverse PRODUCT -> SDR -> representation, find nothing, and
    // report "no 3D geometry" even though the MANIFOLD_SOLID_BREPs are in the
    // file. vcad's own reader scans for solids directly, which is why a
    // round-trip through vcad alone cannot catch the omission.
    // A lone solid names the product too, so a reader that names parts by
    // PRODUCT (every CAD tool) shows the body's name, not "solidgrad_part".
    let product_name = match solids {
        [(_, name, _)] if !name.trim().is_empty() => step_string(name),
        _ => "solidgrad_part".to_string(),
    };
    let ctx = write_product_anchor(
        &mut entities, &mut next_id, &solid_ids, &product_name, uncertainty,
    );
    let colors: Vec<(u64, [f64; 3])> = solid_ids
        .iter()
        .zip(solids)
        .filter_map(|(&id, (_, _, c))| c.map(|c| (id, c)))
        .collect();
    write_colors(&mut entities, &mut next_id, ctx, &colors);
    assemble_file(&entities)
}

/// Append one `STYLED_ITEM` chain per coloured solid (one style chain per
/// distinct colour) and the presentation representation holding them.
fn write_colors(
    entities: &mut Vec<String>,
    next_id: &mut u64,
    ctx: u64,
    colors: &[(u64, [f64; 3])],
) {
    if colors.is_empty() {
        return;
    }
    let mut id = || {
        let v = *next_id;
        *next_id += 1;
        v
    };
    let mut psa_of: Vec<([u64; 3], u64)> = Vec::new();
    let mut styled = Vec::new();
    for &(solid, c) in colors {
        let c = c.map(|v| v.clamp(0.0, 1.0));
        let k = c.map(|v| (v * 1e6).round() as u64);
        let psa = match psa_of.iter().find(|(kk, _)| *kk == k) {
            Some((_, psa)) => *psa,
            None => {
                let rgb = id();
                entities.push(format!(
                    "#{rgb} = COLOUR_RGB('',{},{},{});",
                    step_real(c[0]),
                    step_real(c[1]),
                    step_real(c[2])
                ));
                let fasc = id();
                entities.push(format!("#{fasc} = FILL_AREA_STYLE_COLOUR('',#{rgb});"));
                let fas = id();
                entities.push(format!("#{fas} = FILL_AREA_STYLE('',(#{fasc}));"));
                let ssfa = id();
                entities.push(format!("#{ssfa} = SURFACE_STYLE_FILL_AREA(#{fas});"));
                let sss = id();
                entities.push(format!("#{sss} = SURFACE_SIDE_STYLE('',(#{ssfa}));"));
                let ssu = id();
                entities.push(format!("#{ssu} = SURFACE_STYLE_USAGE(.BOTH.,#{sss});"));
                let psa = id();
                entities.push(format!("#{psa} = PRESENTATION_STYLE_ASSIGNMENT((#{ssu}));"));
                psa_of.push((k, psa));
                psa
            }
        };
        let si = id();
        entities.push(format!("#{si} = STYLED_ITEM('color',(#{psa}),#{solid});"));
        styled.push(format!("#{si}"));
    }
    let mdgpr = id();
    entities.push(format!(
        "#{mdgpr} = MECHANICAL_DESIGN_GEOMETRIC_PRESENTATION_REPRESENTATION('',({}),#{ctx});",
        styled.join(",")
    ));
}

/// A name made safe for a STEP string literal — quotes stripped, as
/// `write_solid` does for the solid's own name, so the two stay equal.
fn step_string(s: &str) -> String {
    s.replace('\'', "")
}

/// A STEP REAL literal (always has a decimal point).
fn step_real(v: f64) -> String {
    let s = format!("{v}");
    if s.contains('.') || s.contains('E') || s.contains('e') {
        s
    } else {
        format!("{s}.")
    }
}

/// Append the AP214 product structure + representation context that anchor
/// the solids for conforming importers: SI units (mm), uncertainty, one
/// PRODUCT, and an ADVANCED_BREP_SHAPE_REPRESENTATION holding every solid.
/// Returns the geometric representation context's id.
fn write_product_anchor(
    entities: &mut Vec<String>,
    next_id: &mut u64,
    solid_ids: &[u64],
    product_name: &str,
    uncertainty: f64,
) -> u64 {
    let mut id = || {
        let v = *next_id;
        *next_id += 1;
        v
    };
    let app = id();
    entities.push(format!(
        "#{app} = APPLICATION_CONTEXT('automotive design');"
    ));
    let apd = id();
    entities.push(format!(
        "#{apd} = APPLICATION_PROTOCOL_DEFINITION('international standard','automotive_design',2010,#{app});"
    ));
    let pctx = id();
    entities.push(format!(
        "#{pctx} = PRODUCT_CONTEXT('',#{app},'mechanical');"
    ));
    let prod = id();
    entities.push(format!(
        "#{prod} = PRODUCT('{product_name}','{product_name}','',(#{pctx}));"
    ));
    let prpc = id();
    entities.push(format!(
        "#{prpc} = PRODUCT_RELATED_PRODUCT_CATEGORY('part','',(#{prod}));"
    ));
    let pdf = id();
    entities.push(format!(
        "#{pdf} = PRODUCT_DEFINITION_FORMATION('','',#{prod});"
    ));
    let pdctx = id();
    entities.push(format!(
        "#{pdctx} = PRODUCT_DEFINITION_CONTEXT('part definition',#{app},'design');"
    ));
    let pd = id();
    entities.push(format!(
        "#{pd} = PRODUCT_DEFINITION('design','',#{pdf},#{pdctx});"
    ));
    let pds = id();
    entities.push(format!("#{pds} = PRODUCT_DEFINITION_SHAPE('','',#{pd});"));
    let len_u = id();
    entities.push(format!(
        "#{len_u} = ( LENGTH_UNIT() NAMED_UNIT(*) SI_UNIT(.MILLI.,.METRE.) );"
    ));
    let ang_u = id();
    entities.push(format!(
        "#{ang_u} = ( NAMED_UNIT(*) PLANE_ANGLE_UNIT() SI_UNIT($,.RADIAN.) );"
    ));
    let sol_u = id();
    entities.push(format!(
        "#{sol_u} = ( NAMED_UNIT(*) SI_UNIT($,.STERADIAN.) SOLID_ANGLE_UNIT() );"
    ));
    // 1e-6 is the spec-conventional distance accuracy, and it is honest again:
    // circular boundaries are reconstructed as CIRCLE edges before writing
    // (see reconstruct.rs), so edges lie on their faces' analytic surfaces
    // exactly instead of deviating by the tessellation chord sagitta.
    let unc = id();
    entities.push(format!(
        "#{unc} = UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE({uncertainty:.1E}),#{len_u},'distance_accuracy_value','');"
    ));
    let ctx = id();
    entities.push(format!(
        "#{ctx} = ( GEOMETRIC_REPRESENTATION_CONTEXT(3) GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((#{unc})) GLOBAL_UNIT_ASSIGNED_CONTEXT((#{len_u},#{ang_u},#{sol_u})) REPRESENTATION_CONTEXT('','3D') );"
    ));
    let items: Vec<String> = solid_ids.iter().map(|s| format!("#{s}")).collect();
    let absr = id();
    entities.push(format!(
        "#{absr} = ADVANCED_BREP_SHAPE_REPRESENTATION('',({}),#{ctx});",
        items.join(",")
    ));
    let sdr = id();
    entities.push(format!(
        "#{sdr} = SHAPE_DEFINITION_REPRESENTATION(#{pds},#{absr});"
    ));
    ctx
}

/// Write several named BRepSolids to a single STEP file on disk.
pub fn write_step_solids(
    solids: &[(&BRepSolid, &str)],
    path: impl AsRef<Path>,
) -> Result<(), StepError> {
    let buffer = write_step_solids_to_buffer(solids)?;
    std::fs::write(path, buffer)?;
    Ok(())
}

/// Wrap entity lines in the ISO-10303-21 header/footer.
fn assemble_file(entities: &[String]) -> Result<Vec<u8>, StepError> {
    let mut buffer = Vec::new();
    writeln!(buffer, "ISO-10303-21;")?;
    writeln!(buffer, "HEADER;")?;
    writeln!(
        buffer,
        "FILE_DESCRIPTION(('STEP file generated by SolidGrad'), '2;1');"
    )?;
    writeln!(
        buffer,
        "FILE_NAME('model.step', '{}', ('SolidGrad'), ('SolidGrad'), 'solidgrad-step', 'SolidGrad', '');",
        chrono_lite_date()
    )?;
    writeln!(
        buffer,
        "FILE_SCHEMA(('AUTOMOTIVE_DESIGN {{ 1 0 10303 214 3 1 1 }}'));"
    )?;
    writeln!(buffer, "ENDSEC;")?;
    writeln!(buffer, "DATA;")?;
    for line in entities {
        writeln!(buffer, "{}", line)?;
    }
    writeln!(buffer, "ENDSEC;")?;
    writeln!(buffer, "END-ISO-10303-21;")?;
    Ok(buffer)
}

/// Context for writing STEP files.
struct StepWriter<'a> {
    solid: &'a BRepSolid,
    next_id: u64,
    output: Vec<String>,
    /// Maps vcad VertexId to STEP point ID.
    point_map: HashMap<VertexId, u64>,
    /// Maps vcad VertexId to STEP vertex ID.
    vertex_map: HashMap<VertexId, u64>,
    /// Maps vcad EdgeId to STEP edge ID and whether the STEP edge runs in
    /// the direction of the edge's canonical half-edge.
    edge_map: HashMap<EdgeId, (u64, bool)>,
    /// Maps vcad HalfEdgeId to STEP oriented edge ID.
    oriented_edge_map: HashMap<HalfEdgeId, u64>,
    /// Maps vcad surface index to STEP surface ID.
    surface_map: HashMap<usize, u64>,
    /// Plane axis and ADVANCED_FACE sense must change together.
    reversed_cap: Option<usize>,
    /// Start a tightly toleranced shell on a straight lateral wall.
    first_wall: Option<FaceId>,
    /// Straight seams with explicit traces at both ends of the angular domain.
    seams: HashMap<EdgeId, seam::Seam>,
    /// Unambiguous seam endpoints, indexed by STEP vertex id.
    seam_vertices: HashMap<u64, Option<usize>>,
    /// Maps vcad LoopId to STEP edge loop ID.
    loop_map: HashMap<LoopId, u64>,
    check_incidence: bool,
    /// Final EDGE_CURVE uses per loop, after analytic reconstruction.
    loop_uses: HashMap<LoopId, Vec<(u64, bool)>>,
    /// Maps vcad FaceId to STEP face bound ID.
    face_bound_map: HashMap<FaceId, u64>,
    /// Maps vcad FaceId to STEP face ID.
    face_map: HashMap<FaceId, u64>,
    /// Analytic edge reconstruction plan (chord chains → lines, arcs or splines edges).
    plan: EdgeMergePlan,
    /// STEP edge IDs for each chain's segments, in chain-forward order,
    /// with whether each STEP edge runs chain-forward.
    chain_step: Vec<Vec<(u64, bool)>>,
    /// Every EDGE_CURVE emitted so far, keyed by its (sorted) STEP vertex
    /// pair, so a boundary written from both sides shares one edge.
    curve_cache: HashMap<(u64, u64), Vec<CachedCurve>>,
    /// Vertices where three or more faces meet. A boundary between two
    /// faces ends at such a vertex, so orphan runs are split there: both
    /// sides of a twinless boundary then cut it at the same vertices.
    junctions: std::collections::HashSet<VertexId>,
    /// Adjacent faces keyed by the unordered endpoints of orphan edges.
    orphan_faces: short_rim::OrphanFaces,
    /// Whether the edge being emitted may be shared through `curve_cache`.
    /// Off for edges whose two sides are already twinned half-edges: those
    /// are complete, and sharing them could only over-use them.
    share_curves: bool,
    open_cylinder_trims: bool,
}

/// An emitted EDGE_CURVE, for reuse by the other side of its boundary.
struct CachedCurve {
    id: u64,
    start_vertex: u64,
    end_vertex: u64,
    geom: CachedGeom,
}

enum CachedGeom {
    Line,
    Arc {
        center: Point3,
        radius: f64,
        normal: Dir3,
    },
}

/// Preserve the extra digit on plane/cylinder solids with open trims.
/// Periodic seams have a separate serialization contract (see seam.rs).
/// Changing their point precision alone can invert distant tilted solids
/// on import even when the reader reports a valid shell.
fn open_cylinder_trims(solid: &BRepSolid) -> bool {
    let t = &solid.topology;
    let mut cylinder = false;
    for face in t.faces.values() {
        match solid.geometry.surfaces[face.surface_index].surface_type() {
            SurfaceKind::Plane => (),
            SurfaceKind::Cylinder => {
                if !face.inner_loops.is_empty() {
                    return false;
                }
                for h in t.loop_half_edges(face.outer_loop) {
                    let Some(twin) = t.half_edges[h].twin else {
                        return false;
                    };
                    if t.half_edges[twin].loop_id == Some(face.outer_loop) {
                        return false;
                    }
                }
                cylinder = true;
            }
            _ => return false,
        }
    }
    cylinder
}

/// Opposite caps can have unrelated UV axes. At large radial offsets
/// OCCT reconstructs slightly different trims on the two planes, so
/// integrating them in different directions amplifies cancellation error.
/// Use the dominant transverse world coordinate as a common reference.
/// Only the plane chart changes. Its origin, normal and 3D edges stay put.
fn cap_reference(cyl: &CylinderSurface) -> Option<Dir3> {
    let axis = *cyl.axis.as_ref();
    let center = cyl.center - Point3::origin();
    let radial = axis.cross(center.cross(axis));
    let dominant = if radial.x.abs() >= radial.y.abs() && radial.x.abs() >= radial.z.abs() {
        Vec3::x()
    } else if radial.y.abs() >= radial.z.abs() {
        Vec3::y()
    } else {
        Vec3::z()
    };
    // An oblique projection can make the integrated moments worse.
    // Require a coordinate direction already tangent to both caps.
    (dominant.dot(axis).abs() <= 1e-14).then(|| Dir3::new_normalize(dominant))
}

fn distant_cap_frame(solid: &BRepSolid) -> Option<(Dir3, Dir3)> {
    let mut frame: Option<(Dir3, Dir3)> = None;
    for f in solid.topology.faces.values() {
        let surface = &solid.geometry.surfaces[f.surface_index];
        let Some(cyl) = surface.as_any().downcast_ref::<CylinderSurface>() else {
            continue;
        };
        if !distant_axis(cyl) {
            continue;
        }
        let reference = cap_reference(cyl)?;
        if let Some((axis, direction)) = frame {
            if axis.as_ref().cross(*cyl.axis.as_ref()).norm() > 1e-12
                || (*direction.as_ref() - *reference.as_ref()).norm() > 1e-12
            {
                return None;
            }
        }
        frame = Some((cyl.axis, reference));
    }
    frame
}

impl<'a> StepWriter<'a> {
    fn with_start_id(solid: &'a BRepSolid, start_id: u64) -> Self {
        Self {
            solid,
            next_id: start_id,
            output: Vec::new(),
            point_map: HashMap::new(),
            vertex_map: HashMap::new(),
            edge_map: HashMap::new(),
            oriented_edge_map: HashMap::new(),
            surface_map: HashMap::new(),
            reversed_cap: None,
            first_wall: None,
            seams: HashMap::new(),
            seam_vertices: HashMap::new(),
            loop_map: HashMap::new(),
            check_incidence: false,
            loop_uses: HashMap::new(),
            face_bound_map: HashMap::new(),
            face_map: HashMap::new(),
            plan: EdgeMergePlan::default(),
            chain_step: Vec::new(),
            curve_cache: HashMap::new(),
            junctions: Default::default(),
            orphan_faces: Default::default(),
            share_curves: true,
            open_cylinder_trims: open_cylinder_trims(solid),
        }
    }

    fn alloc_id(&mut self) -> u64 {
        let id = self.next_id;
        self.next_id += 1;
        id
    }

    fn emit(&mut self, id: u64, entity: &str) {
        self.output.push(format!("#{} = {};", id, entity));
    }

    fn oriented_edge(&mut self, lid: LoopId, edge: u64, forward: bool) -> u64 {
        let id = self.alloc_id();
        self.emit(id, &write_oriented_edge("", edge, forward));
        if self.check_incidence {
            self.loop_uses.entry(lid).or_default().push((edge, forward));
        }
        id
    }

    fn write_entities(&mut self, name: &str) -> Result<u64, StepError> {
        // Reconstruct analytic edges (chord chains → lines, arcs or splines) up front so
        // write_edges/write_loops can consult the plan.
        self.plan = plan_edge_merges(self.solid)?;
        for i in 0..self.plan.chains.len() {
            if let Some(arc) = self.distant_cap_arc(&self.plan.chains[i]) {
                self.plan.chains[i].geom = arc;
            }
        }
        self.restore_clip_arcs();
        if self.first_wall.is_some() && !sketch::fine_supports(self.solid, &self.plan) {
            self.first_wall = None;
        }
        self.junctions = junction_vertices(self.solid, &mut self.orphan_faces);
        self.seams = self.distant_seams();
        // Write all geometry and topology
        self.write_points()?;
        self.write_surfaces()?;
        self.write_vertices()?;
        self.index_seam_vertices();
        // Periodicity belongs to the individual shell. A planar solid
        // may contain several complete spheres or tori as voids.
        let topo = &self.solid.topology;
        let singles: Vec<_> = topo
            .faces
            .iter()
            .filter_map(|(id, f)| (topo.shells[f.shell?].faces.len() == 1).then_some(id))
            .collect();
        for face in singles {
            self.write_periodic_face(face);
        }
        if self.loop_map.len() != topo.loops.len() {
            self.write_edges()?;
            self.write_loops()?;
        }
        self.write_faces()?;
        self.write_solid(name)
    }

    /// Only emit a loop for an untrimmed, paired four-sided domain.
    /// Other faces use the ordinary edge and loop passes.
    fn write_periodic_face(&mut self, id: FaceId) {
        let topo = &self.solid.topology;
        let face = &topo.faces[id];
        let lid = face.outer_loop;
        let hs: Vec<_> = topo.loop_half_edges(lid).collect();
        if !face.inner_loops.is_empty() || hs.len() != 4
            || (0..4).any(|i| topo.half_edges[hs[i]].twin != Some(hs[(i + 2) % 4]))
        {
            return;
        }
        let vid = topo.half_edges[hs[0]].origin;
        let vertex = self.vertex_map[&vid];
        let p = topo.vertices[vid].point;
        let surface = self.solid.geometry.surfaces[face.surface_index].as_any();
        let entity = if let Some(s) = surface.downcast_ref::<SphereSurface>() {
            // A closed sphere has no trim. STEP represents it by a
            // vertex loop at a pole, without a collapsed pole curve.
            if hs.iter().any(|&he| {
                let point = topo.vertices[topo.half_edges[he].origin].point;
                let r = point - s.center;
                r.cross(*s.axis.as_ref()).norm() > fit_tol(s.radius)
                    || (r.norm() - s.radius).abs() > fit_tol(s.radius)
            }) {
                return;
            }
            format!("VERTEX_LOOP('', #{vertex})")
        } else if let Some(t) = surface.downcast_ref::<TorusSurface>() {
            let axis = *t.axis.as_ref();
            let radial = p - t.center;
            let outer = t.major_radius + t.minor_radius;
            if hs.iter().any(|&he| topo.half_edges[he].origin != vid)
                || radial.dot(axis).abs() > fit_tol(outer)
                || (radial.norm() - outer).abs() > fit_tol(outer)
            {
                return;
            }
            let center = t.center + radial.normalize() * t.major_radius;
            let minor = t.minor_radius;
            let (u, _) = self.write_arc_edge_curve(vertex, vertex, p, t.center, outer, t.axis);
            let (v, _) = self.write_arc_edge_curve(
                vertex, vertex, p, center, minor, Dir3::new_normalize(radial.cross(axis)),
            );
            let mut edges = Vec::new();
            for (edge, forward) in [(u, true), (v, true), (u, false), (v, false)] {
                edges.push(self.oriented_edge(lid, edge, forward));
            }
            write_edge_loop("", &edges)
        } else {
            return;
        };
        let id = self.alloc_id();
        self.emit(id, &entity);
        self.loop_map.insert(lid, id);
    }

    fn point_text(&self, p: &Point3) -> String {
        crate::entities::cartesian_point(p, "", if self.open_cylinder_trims { 16 } else { 15 })
    }

    fn write_points(&mut self) -> Result<(), StepError> {
        let topo = &self.solid.topology;
        for (vid, vertex) in &topo.vertices {
            let id = self.alloc_id();
            let entity = self.point_text(&vertex.point);
            self.emit(id, &entity);
            self.point_map.insert(vid, id);
        }
        Ok(())
    }

    fn write_vertices(&mut self) -> Result<(), StepError> {
        for (vid, _) in &self.solid.topology.vertices {
            let point_id = self.point_map[&vid];
            let id = self.alloc_id();
            let entity = write_vertex_point("", point_id);
            self.emit(id, &entity);
            self.vertex_map.insert(vid, id);
        }
        Ok(())
    }

    fn linear_extrusion(&mut self, curve: u64, axis: &Dir3) -> String {
        let dir = self.alloc_id();
        self.emit(dir, &write_direction(axis, ""));
        let vector = self.alloc_id();
        self.emit(vector, &format!("VECTOR('', #{dir}, 1.)"));
        format!("SURFACE_OF_LINEAR_EXTRUSION('', #{curve}, #{vector})")
    }

    fn write_surfaces(&mut self) -> Result<(), StepError> {
        let geom = &self.solid.geometry;

        let cap_frame = if self.open_cylinder_trims {
            distant_cap_frame(self.solid)
        } else {
            None
        };
        for (idx, surface) in geom.surfaces.iter().enumerate() {
            let surf_id = self.alloc_id();

            // Handle each surface type, extracting placement and entity in one pass
            let (placement, entity) = match surface.surface_type() {
                SurfaceKind::Plane => {
                    let plane = surface.as_any().downcast_ref::<Plane>().ok_or_else(|| {
                        StepError::InvalidGeometry("failed to downcast Plane surface".into())
                    })?;
                    let mut placement = plane_to_placement(plane);
                    if let Some((axis, reference)) = cap_frame {
                        if axis.as_ref().cross(*plane.normal_dir.as_ref()).norm() <= 1e-12 {
                            placement.ref_direction = Some(reference);
                        }
                    }
                    if self.reversed_cap == Some(idx) {
                        placement.axis = Some(Dir3::new_normalize(-*plane.normal_dir.as_ref()));
                    }
                    let placement_id = self.write_axis_placement(&placement)?;
                    (placement_id, write_plane("", placement_id))
                }
                SurfaceKind::Cylinder => {
                    let cyl = surface
                        .as_any()
                        .downcast_ref::<CylinderSurface>()
                        .ok_or_else(|| {
                            StepError::InvalidGeometry("failed to downcast Cylinder surface".into())
                        })?;
                    let placement_id = self.write_axis_placement(&cylinder_to_placement(cyl))?;
                    let entity = if use_circular_extrusion(cyl)
                        || self.seams.values().any(|s| s.surface == idx)
                    {
                        // Same frame, angular direction and axial length parameter
                        // as the cylinder, including any associated trim curves.
                        let circle = self.alloc_id();
                        self.emit(circle, &format!("CIRCLE('', #{placement_id}, {:.15E})", cyl.radius));
                        self.linear_extrusion(circle, &cyl.axis)
                    } else {
                        write_cylindrical_surface(cyl.radius, "", placement_id)
                    };
                    (placement_id, entity)
                }
                SurfaceKind::Sphere => {
                    let sphere = surface
                        .as_any()
                        .downcast_ref::<SphereSurface>()
                        .ok_or_else(|| {
                            StepError::InvalidGeometry("failed to downcast Sphere surface".into())
                        })?;
                    let placement_id = self.write_axis_placement(&sphere_to_placement(sphere))?;
                    (
                        placement_id,
                        write_spherical_surface(sphere.radius, "", placement_id),
                    )
                }
                SurfaceKind::Cone => {
                    let cone = surface
                        .as_any()
                        .downcast_ref::<ConeSurface>()
                        .ok_or_else(|| {
                            StepError::InvalidGeometry("failed to downcast Cone surface".into())
                        })?;
                    let placement = AxisPlacement {
                        location: cone.apex,
                        axis: Some(cone.axis),
                        ref_direction: Some(cone.ref_dir),
                    };
                    let placement_id = self.write_axis_placement(&placement)?;
                    // For STEP, we need the radius at the reference position
                    // Since apex is at the placement location, radius is 0 there
                    (
                        placement_id,
                        write_conical_surface(0.0, cone.half_angle, "", placement_id),
                    )
                }
                SurfaceKind::Torus => {
                    let torus =
                        surface
                            .as_any()
                            .downcast_ref::<TorusSurface>()
                            .ok_or_else(|| {
                                StepError::InvalidGeometry(
                                    "failed to downcast Torus surface".into(),
                                )
                            })?;
                    let placement_id = self.write_axis_placement(&torus_to_placement(torus))?;
                    (
                        placement_id,
                        write_toroidal_surface(
                            torus.major_radius,
                            torus.minor_radius,
                            "",
                            placement_id,
                        ),
                    )
                }
                SurfaceKind::BSpline => {
                    // Rational patches (SolidWorks/Fusion fillets read as
                    // `NurbsSurface`) share the BSpline kind; they used to
                    // fail the downcast and abort the whole export.
                    let any = surface.as_any();
                    let entity = if let Some(b) = any.downcast_ref::<BSplineSurface>() {
                        self.write_bspline_surface_entity(b)
                    } else if let Some(n) = any.downcast_ref::<NurbsSurface>() {
                        self.write_nurbs_surface_entity(n)
                    } else {
                        return Err(StepError::InvalidGeometry(
                            "unsupported B-spline surface representation".into(),
                        ));
                    };
                    self.emit(surf_id, &entity);
                    self.surface_map.insert(idx, surf_id);
                    continue;
                }
                SurfaceKind::Bilinear => {
                    let bilinear = surface
                        .as_any()
                        .downcast_ref::<BilinearSurface>()
                        .ok_or_else(|| {
                            StepError::InvalidGeometry("failed to downcast Bilinear surface".into())
                        })?;
                    if bilinear.is_planar() {
                        let placement_id =
                            self.write_axis_placement(&bilinear_planar_to_placement(bilinear))?;
                        (placement_id, write_plane("", placement_id))
                    } else {
                        let entity = self.write_bilinear_as_bspline(bilinear);
                        self.emit(surf_id, &entity);
                        self.surface_map.insert(idx, surf_id);
                        continue;
                    }
                }
            };

            let _ = placement; // placement_id already used in entity construction
            self.emit(surf_id, &entity);
            self.surface_map.insert(idx, surf_id);
        }

        Ok(())
    }

    fn write_axis_placement(&mut self, placement: &AxisPlacement) -> Result<u64, StepError> {
        // Write location point
        let loc_id = self.alloc_id();
        self.emit(loc_id, &self.point_text(&placement.location));

        // Write axis direction if present
        let axis_id = if let Some(axis) = placement.axis {
            let id = self.alloc_id();
            self.emit(id, &write_direction(&axis, ""));
            Some(id)
        } else {
            None
        };

        // Write ref direction if present
        let ref_id = if let Some(ref_dir) = placement.ref_direction {
            let id = self.alloc_id();
            self.emit(id, &write_direction(&ref_dir, ""));
            Some(id)
        } else {
            None
        };

        // Write placement
        let placement_id = self.alloc_id();
        let entity = write_axis2_placement_3d(placement, "", loc_id, axis_id, ref_id);
        self.emit(placement_id, &entity);

        Ok(placement_id)
    }

    /// Write a BSplineSurface as a B_SPLINE_SURFACE_WITH_KNOTS entity.
    fn write_bspline_surface_entity(&mut self, bspline: &BSplineSurface) -> String {
        // Write control points and collect their IDs
        let cp_ids = write_bspline_control_points(
            &bspline.control_points,
            bspline.n_u,
            bspline.n_v,
            &mut |entity_str| {
                let id = self.alloc_id();
                self.emit(id, entity_str);
                id
            },
        );

        // Compress knot vectors
        let (u_knots, u_mults) = parameter::surface_knots(&bspline.knots_u, bspline.degree_u);
        let (v_knots, v_mults) = parameter::surface_knots(&bspline.knots_v, bspline.degree_v);

        write_bspline_surface_with_knots(
            "",
            bspline.degree_u,
            bspline.degree_v,
            &cp_ids,
            &u_knots,
            &u_mults,
            &v_knots,
            &v_mults,
        )
    }

    /// Write a rational NurbsSurface as the AP214 complex entity
    /// `(B_SPLINE_SURFACE … B_SPLINE_SURFACE_WITH_KNOTS … RATIONAL_B_SPLINE_SURFACE …)`,
    /// weights in the same `[u][v]` order as the control points.
    fn write_nurbs_surface_entity(&mut self, n: &NurbsSurface) -> String {
        let points: Vec<Point3> = n.control_points.iter().map(|w| w.point).collect();
        let cp_ids = write_bspline_control_points(&points, n.n_u, n.n_v, &mut |entity_str| {
            let id = self.alloc_id();
            self.emit(id, entity_str);
            id
        });
        let rows: Vec<String> = cp_ids
            .iter()
            .map(|row| {
                let r: Vec<String> = row.iter().map(|id| format!("#{id}")).collect();
                format!("({})", r.join(","))
            })
            .collect();
        let weights: Vec<String> = (0..n.n_u)
            .map(|u| {
                let r: Vec<String> = (0..n.n_v)
                    .map(|v| format!("{:.15E}", n.control_points[v * n.n_u + u].weight))
                    .collect();
                format!("({})", r.join(","))
            })
            .collect();
        let (u_knots, u_mults) = parameter::surface_knots(&n.knots_u, n.degree_u);
        let (v_knots, v_mults) = parameter::surface_knots(&n.knots_v, n.degree_v);
        let join_usize = |v: &[usize]| {
            v.iter()
                .map(|m| m.to_string())
                .collect::<Vec<_>>()
                .join(",")
        };
        let join_f = |v: &[f64]| {
            v.iter()
                .map(|k| format!("{k:.16E}"))
                .collect::<Vec<_>>()
                .join(",")
        };
        format!(
            "( BOUNDED_SURFACE() B_SPLINE_SURFACE({},{},({}),.UNSPECIFIED.,.U.,.U.,.U.) B_SPLINE_SURFACE_WITH_KNOTS(({}),({}),({}),({}),.UNSPECIFIED.) GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_SURFACE(({})) REPRESENTATION_ITEM('') SURFACE() )",
            n.degree_u,
            n.degree_v,
            rows.join(","),
            join_usize(&u_mults),
            join_usize(&v_mults),
            join_f(&u_knots),
            join_f(&v_knots),
            weights.join(","),
        )
    }

    /// Write a non-planar BilinearSurface as a degree-1 B_SPLINE_SURFACE_WITH_KNOTS.
    fn write_bilinear_as_bspline(&mut self, bilinear: &BilinearSurface) -> String {
        // A bilinear surface is a degree-1 B-spline with 2x2 control points.
        // Control points in row-major (v-major) order:
        // row 0 (v=0): p00, p10
        // row 1 (v=1): p01, p11
        let points = [bilinear.p00, bilinear.p10, bilinear.p01, bilinear.p11];
        let cp_ids = write_bspline_control_points(&points, 2, 2, &mut |entity_str| {
            let id = self.alloc_id();
            self.emit(id, entity_str);
            id
        });

        // Degree-1 with 2 control points: knots = [0, 0, 1, 1] → compressed = ([0, 1], [2, 2])
        let knots = vec![0.0, 1.0];
        let mults = vec![2, 2];

        write_bspline_surface_with_knots("", 1, 1, &cp_ids, &knots, &mults, &knots, &mults)
    }

    /// A split cap can leave just one rim segment between junctions.
    /// There are no interior samples to fit, but a transverse plane and
    /// cylinder determine the circle. Only infer short arcs with both
    /// endpoints on both supports. Exclude seams and ambiguous diameters.
    fn transverse_rim(&self, edge: EdgeId) -> Option<(Point3, f64, Dir3)> {
        let topo = &self.solid.topology;
        let (a, b) = topo.edge_faces(edge);
        let he = topo.edges[edge].half_edge;
        let p = topo.vertices[topo.half_edges[he].origin].point;
        let q = topo.vertices[topo.half_edge_dest(he)].point;
        let pair = (a?, b?);
        self.cap_arc(pair, p, q).or_else(|| {
            if !topo.split_arc_opening || !self.open_cylinder_trims {
                return None;
            }
            let (cap, wall) = if topo.faces[pair.0].sketch_arc_steps == Some(1) {
                (pair.1, pair.0)
            } else {
                pair
            };
            let band = &topo.faces[wall];
            if band.sketch_arc_steps != Some(1) || topo.loop_len(band.outer_loop) != 4 {
                return None;
            }
            let surfaces = &self.solid.geometry.surfaces;
            let plane = surfaces[topo.faces[cap].surface_index].as_any().downcast_ref::<Plane>()?;
            let cyl = surfaces[band.surface_index].as_any().downcast_ref::<CylinderSurface>()?;
            short_rim::single_span(plane, cyl, p, q)
        })
    }

    /// Fitting the two rims independently through rounded world positions can
    /// give one cylindrical wall two different radii. Use the shared support
    /// only for an open run whose stations and traversal all agree with it.
    fn distant_cap_arc(&self, chain: &ChainPlan) -> Option<ChainGeom> {
        let ChainGeom::Arc { normal, .. } = &chain.geom else {
            return None;
        };
        if chain.closed || chain.vertices.len() < 3 {
            return None;
        }
        let t = &self.solid.topology;
        let (a, b) = t.edge_faces(*chain.edges.first()?);
        let (a, b) = (a?, b?);
        let cylinder = [a, b].into_iter().find_map(|face| {
            self.solid.geometry.surfaces[t.faces[face].surface_index]
                .as_any()
                .downcast_ref::<CylinderSurface>()
        })?;
        if !distant_axis(cylinder) || !chain.edges.iter().all(|&edge| {
            let (x, y) = t.edge_faces(edge);
            (x == Some(a) && y == Some(b)) || (x == Some(b) && y == Some(a))
        }) {
            return None;
        }
        let point = |i| t.vertices[chain.vertices[i]].point;
        let (center, radius, axis) = self.cap_arc((a, b), point(0), point(1))?;
        if axis.as_ref().dot(*normal.as_ref()) < 1. - 1e-12 {
            return None;
        }
        let scale = (center - Point3::origin()).norm();
        let tol = (8. * f64::EPSILON * scale).min(1e-7).min(1e-6 * radius);
        let n = *axis.as_ref();
        let mut previous = point(0) - center;
        for (i, &id) in chain.vertices.iter().enumerate() {
            let v = t.vertices[id].point - center;
            if v.dot(n).abs() > tol || (v.norm() - radius).abs() > tol {
                return None;
            }
            if i > 0 && previous.cross(v).dot(n) <= 0. {
                return None;
            }
            previous = v;
        }
        Some(ChainGeom::Arc { center, radius, normal: axis })
    }

    fn cap_arc(&self, (a, b): (FaceId, FaceId), p: Point3, q: Point3) -> Option<(Point3, f64, Dir3)> {
        let topo = &self.solid.topology;
        let surface = |f: FaceId| &self.solid.geometry.surfaces[topo.faces[f].surface_index];
        let clipped_rail = topo.arc_clip.is_some()
            && (topo.faces[a].sketch_arc_steps.is_some() || topo.faces[b].sketch_arc_steps.is_some());
        let (a, b) = (surface(a), surface(b));
        let (cap, band) = if a.surface_type() == SurfaceKind::Plane {
            (a, b)
        } else {
            (b, a)
        };
        let plane = cap.as_any().downcast_ref::<Plane>()?;
        let cyl = band.as_any().downcast_ref::<CylinderSurface>()?;
        let axis = *cyl.axis.as_ref();
        let r = cyl.radius;
        let tol = fit_tol(r).min(1e-6);
        if r <= tol || axis.cross(*plane.normal_dir.as_ref()).norm() * r > tol {
            return None;
        }
        let center = cyl.center + axis * (p - cyl.center).dot(axis);
        let u = p - center;
        let v = q - center;
        if (center - plane.origin).dot(*plane.normal_dir.as_ref()).abs() > tol
            || v.dot(axis).abs() > tol
            || (u.norm() - r).abs() > tol
            || (v.norm() - r).abs() > tol
            // A quarter circle has a zero radial dot product. Keep
            // that boundary under rigid placement and later Booleans
            // that preserve the supports but replace the topology.
            || u.dot(v) < -1e-10 * r * r
        {
            return None;
        }
        let turn = u.cross(v).dot(axis);
        // A marked intersection rail already has its two supports.
        // Its angular direction can remain clear below the fit tolerance.
        let min_length = if clipped_rail { 1e-10 } else { tol };
        if turn.abs() <= min_length * r {
            return None;
        }
        Some((center, r, Dir3::new_normalize(axis * turn.signum())))
    }

    /// A triangular corner shares a great-circle arc with each rolling
    /// surface. Its angle can differ from 90 degrees at a sharp junction.
    fn corner_arc(&self, he: HalfEdgeId) -> Option<(Point3, f64, Dir3)> {
        let topo = &self.solid.topology;
        let face = |h: HalfEdgeId| {
            let id = topo.loops[topo.half_edges[h].loop_id?].face?;
            topo.faces.get(id)
        };
        let a = face(he)?;
        let b = face(topo.half_edges[he].twin?)?;
        let surfaces = &self.solid.geometry.surfaces;
        let (cap, band) = if surfaces[a.surface_index].surface_type() == SurfaceKind::Sphere {
            (a, b)
        } else {
            (b, a)
        };
        let sphere = surfaces[cap.surface_index].as_any().downcast_ref::<SphereSurface>()?;
        let p = topo.vertices[topo.half_edges[he].origin].point;
        let q = topo.vertices[topo.half_edge_dest(he)].point;
        if topo.loop_len(cap.outer_loop) != 3
            || !sphere.contact_arc(surfaces[band.surface_index].as_ref(), p, q)
        {
            return None;
        }
        let normal = Dir3::new_normalize((p - sphere.center).cross(q - sphere.center));
        Some((sphere.center, sphere.radius, normal))
    }

    /// A quarter torus meets an adjacent band or spherical corner on
    /// its minor circle. Verify the common center and both endpoints.
    fn shared_meridian(&self, edge: EdgeId) -> Option<(Point3, f64, Dir3)> {
        let topo = &self.solid.topology;
        let (a, b) = topo.edge_faces(edge);
        let torus = |id: FaceId| {
            self.solid.geometry.surfaces[topo.faces[id].surface_index]
                .as_any().downcast_ref::<TorusSurface>()
        };
        let (a, b) = (a?, b?);
        let (a, neighbor) = match torus(a) {
            Some(t) => (t, b),
            None => (torus(b)?, a),
        };
        let r = a.minor_radius;
        let tol = fit_tol(r).min(1e-6);
        if r <= tol {
            return None;
        }
        let center = |t: &TorusSurface, p: Point3| {
            let axis = *t.axis.as_ref();
            let v = p - t.center;
            let radial = v - axis * v.dot(axis);
            (radial.norm() > tol).then(|| t.center + radial.normalize() * t.major_radius)
        };
        let he = topo.edges[edge].half_edge;
        let p = topo.vertices[topo.half_edges[he].origin].point;
        let q = topo.vertices[topo.half_edge_dest(he)].point;
        let c = center(a, p)?;
        let (u, v) = (p - c, q - c);
        if (center(a, q)? - c).norm() > tol || (u.norm() - r).abs() > tol
            || (v.norm() - r).abs() > tol || u.dot(v).abs() > tol * r
        {
            return None;
        }
        let other = self.solid.geometry.surfaces[topo.faces[neighbor].surface_index].as_any();
        let shared = if let Some(b) = torus(neighbor) {
            // A split sketch arc can give both patches the same torus
            // center. Its shared meridian is still a quarter circle.
            (r - b.minor_radius).abs() <= tol
                && a.axis.as_ref().cross(b.axis.as_ref()).norm() <= 1e-9
                && (center(b, p)? - c).norm() <= tol
                && (center(b, q)? - c).norm() <= tol
        } else if let Some(b) = other.downcast_ref::<CylinderSurface>() {
            let axis = *b.axis.as_ref();
            (b.radius - r).abs() <= tol && (c - b.center).cross(axis).norm() <= tol
                && u.dot(axis).abs() <= tol && v.dot(axis).abs() <= tol
        } else {
            false
        };
        if !shared {
            return None;
        }
        Some((c, r, Dir3::new_normalize(u.cross(v))))
    }

    fn write_spline(
        &mut self,
        curve: &solidgrad_nurbs::NurbsCurve,
        uv: Option<&[[f64; 2]]>,
    ) -> u64 {
        let mut points = Vec::new();
        for (i, pole) in curve.control_points.iter().enumerate() {
            let id = self.alloc_id();
            if let Some(coords) = uv {
                let [u, v] = coords[i];
                self.emit(id, &format!("CARTESIAN_POINT('',({u:.16E},{v:.16E}))"));
            } else {
                self.emit(id, &self.point_text(&pole.point));
            }
            points.push(format!("#{id}"));
        }
        let refs = points.join(",");
        let degree = curve.degree;
        let (knots, mults) = compress_knots(&curve.knots);
        let mults = mults
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",");
        let knots = knots
            .iter()
            .map(|v| format!("{v:.16E}"))
            .collect::<Vec<_>>()
            .join(",");
        let data = if curve.control_points.iter().all(|p| p.weight == 1.) {
            format!("B_SPLINE_CURVE_WITH_KNOTS('',{degree},({refs}),.UNSPECIFIED.,.U.,.U.,({mults}),({knots}),.UNSPECIFIED.)")
        } else {
            let weights = curve
                .control_points
                .iter()
                .map(|p| format!("{:.16E}", p.weight))
                .collect::<Vec<_>>()
                .join(",");
            format!("( BOUNDED_CURVE() B_SPLINE_CURVE({degree},({refs}),.UNSPECIFIED.,.U.,.U.) B_SPLINE_CURVE_WITH_KNOTS(({mults}),({knots}),.UNSPECIFIED.) CURVE() GEOMETRIC_REPRESENTATION_ITEM() RATIONAL_B_SPLINE_CURVE(({weights})) REPRESENTATION_ITEM('') )")
        };
        let cid = self.alloc_id();
        self.emit(cid, &data);
        cid
    }

    // An affine parameterization maps a rational control polygon by the
    // same affine transform. Providing the resulting pcurve avoids a
    // second approximation when a STEP importer projects the 3D curve.
    fn affine_trim(
        &self,
        index: usize,
        curve: &solidgrad_nurbs::NurbsCurve,
    ) -> Option<Vec<[f64; 2]>> {
        let s = self.solid.geometry.surfaces[index]
            .as_any()
            .downcast_ref::<BSplineSurface>()?;
        if (s.degree_u, s.degree_v, s.n_u, s.n_v) != (1, 1, 2, 2) {
            return None;
        }
        let p = &s.control_points;
        let u = p[1] - p[0];
        let v = p[2] - p[0];
        if (p[3] - p[0] - u - v).norm() > 1e-10 {
            return None;
        }
        let n = u.cross(v);
        let n2 = n.dot(n);
        if n2 <= 1e-20 || !n2.is_finite() {
            return None;
        }
        let ((ua, ub), (va, vb)) = s.parameter_domain();
        curve
            .control_points
            .iter()
            .map(|pole| {
                let x = pole.point - p[0];
                let a = x.cross(v).dot(n) / n2;
                let b = u.cross(x).dot(n) / n2;
                ((x - u * a - v * b).norm() < 1e-8)
                    .then_some([ua + (ub - ua) * a, va + (vb - va) * b])
            })
            .collect()
    }

    fn write_spline_edge(
        &mut self,
        edge: EdgeId,
        curve: &solidgrad_nurbs::NurbsCurve,
        forward: bool,
        start: u64,
        end: u64,
    ) -> (u64, bool) {
        let mut cid = self.write_spline(curve, None);
        let (a, b) = self.solid.topology.edge_faces(edge);
        let mut refs = Vec::new();
        let indices = [a, b].map(|face| face.map(|id| self.solid.topology.faces[id].surface_index));
        let pair = |i: usize, j: usize| {
            let surfaces = &self.solid.geometry.surfaces;
            let (roof, wall) = (indices[i]?, indices[j]?);
            let (points, pc) = bore::pair(
                surfaces[roof].as_any().downcast_ref::<BSplineSurface>()?,
                surfaces[wall].as_any().downcast_ref::<CylinderSurface>()?,
                curve,
            )?;
            Some((roof, points, wall, pc))
        };
        let mut pcurves = Vec::new();
        let write_trim = |writer: &mut Self, idx: usize, mut points: Vec<[f64; 2]>| {
            // Both the affine trim and the bore roof are in the original UV frame.
            if let Some(s) = writer.solid.geometry.surfaces[idx].as_any().downcast_ref::<BSplineSurface>() {
                parameter::trim(s, &mut points);
            }
            writer.write_spline(curve, Some(&points))
        };
        if let Some((roof, points, wall, pc)) = pair(0, 1).or_else(|| pair(1, 0)) {
            let uv: Vec<_> = pc
                .control_points
                .iter()
                .map(|p| [p.point.x, p.point.y])
                .collect();
            pcurves.push((roof, write_trim(self, roof, points)));
            pcurves.push((wall, self.write_spline(&pc, Some(&uv))));
        } else if a != b {
            for idx in indices.into_iter().flatten() {
                if let Some(points) = self.affine_trim(idx, curve) {
                    pcurves.push((idx, write_trim(self, idx, points)));
                }
            }
        }
        for (idx, pc) in pcurves {
            let ctx = self.alloc_id();
            self.emit(ctx,"( GEOMETRIC_REPRESENTATION_CONTEXT(2) PARAMETRIC_REPRESENTATION_CONTEXT() REPRESENTATION_CONTEXT('2D SPACE','') )");
            let rep = self.alloc_id();
            self.emit(
                rep,
                &format!("DEFINITIONAL_REPRESENTATION('',(#{pc}),#{ctx})"),
            );
            let id = self.alloc_id();
            self.emit(
                id,
                &format!("PCURVE('',#{},#{rep})", self.surface_map[&idx]),
            );
            refs.push(format!("#{id}"));
        }
        if !refs.is_empty() {
            let id = self.alloc_id();
            self.emit(
                id,
                &format!("SURFACE_CURVE('',#{cid},({}),.CURVE_3D.)", refs.join(",")),
            );
            cid = id;
        }
        let eid = self.alloc_id();
        self.emit(eid, &write_edge_curve("", start, end, cid, forward));
        (eid, true)
    }

    fn write_edges(&mut self) -> Result<(), StepError> {
        let topo = &self.solid.topology;

        let coaxial = solidgrad_primitives::TorusBand::from_solid(topo, &self.solid.geometry)
            .filter(|(band, _, _)| matches!(band.closure, solidgrad_primitives::BandClosure::Cylinder(_)));
        let edge_ids: Vec<EdgeId> = topo.edges.keys().collect();
        for edge_id in edge_ids {
            if self.plan.edge_chain.contains_key(&edge_id) {
                continue; // replaced by a reconstructed chain segment
            }
            let he = self.solid.topology.edges[edge_id].half_edge;
            // Both uses of a periodic seam are in its already written
            // loop. A collapsed pole must never become a straight edge.
            if topo.half_edges[he].loop_id.is_some_and(|id| self.loop_map.contains_key(&id)) {
                continue;
            }
            let start_vid = self.solid.topology.half_edges[he].origin;
            let end_vid = self.solid.topology.half_edge_dest(he);
            self.share_curves = self.solid.topology.half_edges[he].twin.is_none();
            let step_edge = if let Some((band, _, cylinder)) = coaxial {
                // The two seams have identical endpoints. Their owning
                // faces distinguish the straight generator from the arc.
                if topo.edge_faces(edge_id) == (Some(cylinder), Some(cylinder)) {
                    self.write_line_edge_curve(start_vid, end_vid, Some(edge_id))
                } else {
                    let p = topo.vertices[start_vid].point;
                    let (center, radius, normal) = band.circle(p, start_vid == end_vid);
                    self.write_arc_edge_curve(
                        self.vertex_map[&start_vid], self.vertex_map[&end_vid],
                        p, center, radius, normal,
                    )
                }
            } else if let Some((id, side, flip)) = self.solid.topology.bezier_side(he) {
                // A clamped panel's boundary is exactly its outer control
                // row or column. Share one curve between both incident faces.
                let idx = self.solid.topology.faces[id].surface_index;
                let b = self.solid.geometry.surfaces[idx]
                    .as_any()
                    .downcast_ref::<BSplineSurface>()
                    .ok_or_else(|| StepError::UnsupportedEntity("invalid Bezier support".into()))?;
                let count = if side % 2 == 0 { b.n_u } else { b.n_v };
                let points: Vec<_> = (0..count)
                    .map(|k| {
                        let i = if (side >= 2) ^ flip { count - 1 - k } else { k };
                        b.control_points[match side {
                            0 => i,
                            1 => (i + 1) * b.n_u - 1,
                            2 => (b.n_v - 1) * b.n_u + i,
                            _ => i * b.n_u,
                        }]
                    })
                    .collect();
                let refs = points
                    .iter()
                    .map(|p| {
                        let pid = self.alloc_id();
                        self.emit(pid, &self.point_text(p));
                        format!("#{pid}")
                    })
                    .collect::<Vec<_>>()
                    .join(",");
                let cid = self.alloc_id();
                self.emit(cid, &format!(
                    "B_SPLINE_CURVE_WITH_KNOTS('',{},({refs}),.UNSPECIFIED.,.F.,.F.,({count},{count}),(0.,1.),.UNSPECIFIED.)",
                    count - 1
                ));
                let eid = self.alloc_id();
                self.emit(
                    eid,
                    &write_edge_curve(
                        "",
                        self.vertex_map[&start_vid],
                        self.vertex_map[&end_vid],
                        cid,
                        true,
                    ),
                );
                (eid, true)
            } else if self.seams.contains_key(&edge_id) {
                self.write_line_edge_curve(start_vid, end_vid, Some(edge_id))
            } else if let Some((curve, reverse)) = self.rim_curve(edge_id) {
                self.write_rim_curve(curve, reverse, start_vid, end_vid)?
            } else if let Some((center, radius, normal)) =
                solidgrad_primitives::AxialTorus::from_solid(topo, &self.solid.geometry)
                    .map(|(chart, _, _)| chart.edge(topo.vertices[start_vid].point, start_vid == end_vid))
                    .or_else(|| self.transverse_rim(edge_id))
                    .or_else(|| {
                        let (center, _) = solidgrad_primitives::drilled_quarter(topo, &self.solid.geometry, he)?;
                        let u = topo.vertices[start_vid].point - center;
                        let v = topo.vertices[end_vid].point - center;
                        Some((center, u.norm(), Dir3::new_normalize(u.cross(v))))
                    })
                    .or_else(|| self.corner_arc(he))
                    .or_else(|| self.shared_meridian(edge_id))
            {
                self.write_arc_edge_curve(
                    self.vertex_map[&start_vid],
                    self.vertex_map[&end_vid],
                    self.solid.topology.vertices[start_vid].point,
                    center,
                    radius,
                    normal,
                )
            } else {
                self.write_line_edge_curve(start_vid, end_vid, Some(edge_id))
            };
            self.edge_map.insert(edge_id, step_edge);
        }

        // Emit one LINE or CIRCLE edge per reconstructed chain segment.
        let plan = std::mem::take(&mut self.plan);
        for chain in &plan.chains {
            let mut seg_ids = Vec::with_capacity(chain.segments.len());
            // Synthesized split vertices (closed single-edge circles) are
            // minted once per chain and shared between its segments.
            let mut synth_vertex_ids: Vec<Option<u64>> = vec![None; chain.synth_points.len()];
            self.share_curves = chain.edges.iter().any(|e| {
                let he = self.solid.topology.edges[*e].half_edge;
                self.solid.topology.half_edges[he].twin.is_none()
            });
            for seg in &chain.segments {
                let (start_vertex, start_pt) =
                    self.resolve_seg_end(seg.start, chain, &mut synth_vertex_ids);
                let (end_vertex, _end_pt) =
                    self.resolve_seg_end(seg.end, chain, &mut synth_vertex_ids);
                let id = match &chain.geom {
                    ChainGeom::Spline(curve, forward) => self.write_spline_edge(
                        chain.edges[0],
                        curve,
                        *forward,
                        start_vertex,
                        end_vertex,
                    ),
                    ChainGeom::Line => {
                        let end_pt = match seg.end {
                            SegEnd::Topo(v) => self.solid.topology.vertices[v].point,
                            SegEnd::Synth(i) => chain.synth_points[i],
                        };
                        self.write_line_edge_between(
                            start_vertex, end_vertex, start_pt, end_pt, Some(chain.edges[0]),
                        )
                    }
                    ChainGeom::Arc {
                        center,
                        radius,
                        normal,
                    } => self.write_arc_edge_curve(
                        start_vertex,
                        end_vertex,
                        start_pt,
                        *center,
                        *radius,
                        *normal,
                    ),
                };
                seg_ids.push(id);
            }
            self.chain_step.push(seg_ids);
        }
        self.plan = plan;
        self.share_curves = true;

        Ok(())
    }

    /// Resolve a segment endpoint to a STEP vertex ID and its 3D point,
    /// minting a VERTEX_POINT for synthesized split vertices on first use.
    fn resolve_seg_end(
        &mut self,
        end: SegEnd,
        chain: &ChainPlan,
        synth_ids: &mut [Option<u64>],
    ) -> (u64, Point3) {
        match end {
            SegEnd::Topo(v) => (self.vertex_map[&v], self.solid.topology.vertices[v].point),
            SegEnd::Synth(i) => {
                let p = chain.synth_points[i];
                if let Some(id) = synth_ids[i] {
                    return (id, p);
                }
                let point_id = self.alloc_id();
                self.emit(point_id, &self.point_text(&p));
                let vertex_id = self.alloc_id();
                self.emit(vertex_id, &write_vertex_point("", point_id));
                synth_ids[i] = Some(vertex_id);
                (vertex_id, p)
            }
        }
    }

    /// Look up an already-emitted EDGE_CURVE with the same vertices and
    /// geometry. Returns its id and whether it runs `start_vertex` →
    /// `end_vertex` (`false`: the request is its reverse).
    ///
    /// Twinless (orphan) half-edges leave both loops of a boundary to emit
    /// their own edge; without this the two copies are each used once and
    /// the shell is open (#880).
    ///
    /// A boundary has exactly two sides, so a hit is removed from the cache:
    /// no EDGE_CURVE is handed out a third time.
    fn take_cached_curve(
        &mut self,
        start_vertex: u64,
        end_vertex: u64,
        arc: Option<(Point3, f64, Dir3)>,
    ) -> Option<(u64, bool)> {
        if !self.share_curves {
            return None;
        }
        let key = (start_vertex.min(end_vertex), start_vertex.max(end_vertex));
        let closed = start_vertex == end_vertex;
        let entries = self.curve_cache.get_mut(&key)?;
        let (idx, hit) = entries.iter().enumerate().find_map(|(i, c)| {
            let same_dir = c.start_vertex == start_vertex;
            match (&c.geom, arc) {
                (CachedGeom::Line, None) if !closed => Some((c.id, same_dir)),
                (
                    CachedGeom::Arc {
                        center,
                        radius,
                        normal,
                    },
                    Some((ac, ar, an)),
                ) => {
                    let tol = fit_tol(ar);
                    if (center - ac).norm() > tol || (radius - ar).abs() > tol {
                        return None;
                    }
                    let d = normal.as_ref().dot(an.as_ref());
                    // An arc a→b about n is the arc b→a about -n; the arc a→b
                    // about -n is the complementary arc, a different edge.
                    if closed {
                        if d > 0.999 {
                            Some((c.id, true))
                        } else if d < -0.999 {
                            Some((c.id, false))
                        } else {
                            None
                        }
                    } else if same_dir && d > 0.999 {
                        Some((c.id, true))
                    } else if !same_dir && d < -0.999 {
                        Some((c.id, false))
                    } else {
                        None
                    }
                }
                _ => None,
            }
            .map(|hit| (i, hit))
        })?;
        entries.swap_remove(idx);
        Some(hit)
    }

    fn cache_curve(&mut self, id: u64, start_vertex: u64, end_vertex: u64, geom: CachedGeom) {
        if !self.share_curves {
            return;
        }
        let key = (start_vertex.min(end_vertex), start_vertex.max(end_vertex));
        self.curve_cache.entry(key).or_default().push(CachedCurve {
            id,
            start_vertex,
            end_vertex,
            geom,
        });
    }

    /// Emit (or reuse) a straight EDGE_CURVE between two STEP vertices at
    /// given points. Returns the edge id and whether it runs start → end.
    fn write_line_edge_between(
        &mut self,
        start_vertex: u64,
        end_vertex: u64,
        start_point: Point3,
        end_point: Point3,
        edge: Option<EdgeId>,
    ) -> (u64, bool) {
        if let Some(hit) = self.take_cached_curve(start_vertex, end_vertex, None) {
            return hit;
        }
        let dir_vec = end_point - start_point;
        let magnitude = dir_vec.norm();
        let dir = if let Some(axis) = edge.and_then(|e| {
            self.plane_intersection_direction(e, start_point, end_point)
        }) {
            axis
        } else if magnitude > 1e-15 {
            Dir3::new_normalize(dir_vec)
        } else {
            Dir3::new_normalize(Vec3::x())
        };

        let line_point_id = self.alloc_id();
        self.emit(line_point_id, &self.point_text(&start_point));

        let dir_id = self.alloc_id();
        self.emit(dir_id, &write_direction(&dir, ""));

        let vec_id = self.alloc_id();
        self.emit(
            vec_id,
            &format!("VECTOR('', #{}, {:.15E})", dir_id, magnitude),
        );

        let line_id = self.alloc_id();
        self.emit(
            line_id,
            &format!("LINE('', #{}, #{})", line_point_id, vec_id),
        );

        let seam = edge.and_then(|e| self.seams.get(&e).copied());
        let line_id = seam.map_or(line_id, |s| self.write_seam(line_id, s));
        let step_edge_id = self.alloc_id();
        let entity = write_edge_curve("", start_vertex, end_vertex, line_id, true);
        self.emit(step_edge_id, &entity);
        if start_vertex != end_vertex {
            self.cache_curve(step_edge_id, start_vertex, end_vertex, CachedGeom::Line);
        }
        (step_edge_id, true)
    }

    /// Emit (or reuse) an EDGE_CURVE over a CIRCLE from `start`
    /// counterclockwise about `normal` to the end vertex. The circle's ref
    /// direction is placed at the start point, so the edge parameterization
    /// begins at the start vertex. Returns the edge id and whether it runs
    /// start → end.
    fn write_arc_edge_curve(
        &mut self,
        start_vertex: u64,
        end_vertex: u64,
        start_point: Point3,
        center: Point3,
        radius: f64,
        normal: Dir3,
    ) -> (u64, bool) {
        if let Some(hit) =
            self.take_cached_curve(start_vertex, end_vertex, Some((center, radius, normal)))
        {
            return hit;
        }
        let normal = self
            .rim_axis(start_vertex, end_vertex, center, radius, normal)
            .unwrap_or(normal);
        let ref_dir = Dir3::new_normalize(start_point - center);
        let placement = AxisPlacement {
            location: center,
            axis: Some(normal),
            ref_direction: Some(ref_dir),
        };
        let placement_id = self
            .write_axis_placement(&placement)
            .expect("axis placement emission is infallible");

        let circle_id = self.alloc_id();
        self.emit(
            circle_id,
            &format!("CIRCLE('', #{}, {:.15E})", placement_id, radius),
        );

        let step_edge_id = self.alloc_id();
        let entity = write_edge_curve("", start_vertex, end_vertex, circle_id, true);
        self.emit(step_edge_id, &entity);
        self.cache_curve(
            step_edge_id,
            start_vertex,
            end_vertex,
            CachedGeom::Arc {
                center,
                radius,
                normal,
            },
        );
        (step_edge_id, true)
    }

    /// Emit a straight EDGE_CURVE between two vcad vertices and return its ID.
    ///
    /// Used by `write_edges` for proper edges and by `write_loops` to synthesize
    /// edges for orphan half-edges (those whose `parent_edge` link was severed
    /// by the boolean sewing pipeline — see crates/solidgrad-booleans/src/sew.rs).
    /// The geometry is approximated as a line segment regardless of the
    /// underlying surface's curvature; this matches `write_edges`'s existing
    /// limitation and keeps the writer's contract simple.
    fn write_line_edge_curve(
        &mut self,
        start_vid: VertexId,
        end_vid: VertexId,
        edge: Option<EdgeId>,
    ) -> (u64, bool) {
        let start_vertex = self.vertex_map[&start_vid];
        let end_vertex = self.vertex_map[&end_vid];
        let start_point = self.solid.topology.vertices[start_vid].point;
        let end_point = self.solid.topology.vertices[end_vid].point;
        self.write_line_edge_between(start_vertex, end_vertex, start_point, end_point, edge)
    }

    fn write_loops(&mut self) -> Result<(), StepError> {
        // Collect loops first so we can borrow self mutably inside. Loops
        // that are a bare full circle (a hole's whole boundary, free to start
        // anywhere) go last: by then the face on the other side, whose loop
        // is anchored at a seam vertex, has emitted the circle as one closed
        // edge, and the free loop reuses it instead of splitting its own.
        let (mut loop_ids, free_circles): (Vec<LoopId>, Vec<LoopId>) = self
            .solid
            .topology
            .loops
            .keys()
            .partition(|l| self.free_circle_loop(*l).is_none());
        loop_ids.extend(free_circles);
        let plan = std::mem::take(&mut self.plan);

        let chain_of = |he_id: HalfEdgeId, topo: &solidgrad_topo::Topology| -> Option<usize> {
            topo.half_edges[he_id]
                .edge
                .and_then(|e| plan.edge_chain.get(&e).copied())
        };

        for loop_id in loop_ids {
            if self.loop_map.contains_key(&loop_id) {
                continue;
            }
            let he_ids: Vec<HalfEdgeId> = self.solid.topology.loop_half_edges(loop_id).collect();
            let n = he_ids.len();

            if let Some((center, radius, normal)) = self.free_circle_loop(loop_id) {
                if let Some(cycle) = self.take_circle_cycle(center, radius, normal) {
                    let mut oes = Vec::with_capacity(cycle.len());
                    for (sid, sense) in cycle {
                        oes.push(self.oriented_edge(loop_id, sid, sense));
                    }
                    let el_id = self.alloc_id();
                    self.emit(el_id, &write_edge_loop("", &oes));
                    self.loop_map.insert(loop_id, el_id);
                    continue;
                }
            }

            // Degenerate "slit" loop on a cylindrical face: exactly two
            // half-edges that are twins of one axis-parallel seam edge. The
            // boolean sewing pipeline loses the circular boundaries of a full
            // cylindrical band, leaving a zero-area loop; rebuild the two
            // circles from the surface so the face is properly bounded.
            if n == 2 {
                if let Some(el_id) = self.try_write_slit_cylinder_loop(loop_id, &he_ids) {
                    self.loop_map.insert(loop_id, el_id);
                    continue;
                }
                // An abandoned slit reconstruction can leave unused entities.
                self.loop_uses.remove(&loop_id);
            }

            // Rotate so the walk never starts in the middle of a chain run
            // (a chain's edges appear as one cyclic block — validated during
            // planning) or an orphan half-edge run. If the whole loop is one
            // chain or all-orphan, 0 is fine (handled as a closed run).
            let is_orphan = |he: HalfEdgeId, topo: &solidgrad_topo::Topology| {
                topo.half_edges[he].edge.is_none()
            };
            let mut start = 0;
            for i in 0..n {
                let cur = chain_of(he_ids[i], &self.solid.topology);
                let prev = chain_of(he_ids[(i + n - 1) % n], &self.solid.topology);
                let mid_chain = cur.is_some() && cur == prev;
                let mid_orphan = is_orphan(he_ids[i], &self.solid.topology)
                    && is_orphan(he_ids[(i + n - 1) % n], &self.solid.topology);
                if !(mid_chain || mid_orphan) {
                    start = i;
                    break;
                }
            }
            let rotated: Vec<HalfEdgeId> = (0..n).map(|i| he_ids[(start + i) % n]).collect();

            let mut oriented_edge_ids = Vec::new();
            let mut i = 0;
            while i < n {
                let he_id = rotated[i];
                if let Some(ci) = chain_of(he_id, &self.solid.topology) {
                    // Consume the whole chain run and emit its segments.
                    let chain = &plan.chains[ci];
                    let run_len = chain.edges.len();
                    let forward = self.chain_run_is_forward(chain, &rotated[i..], run_len);
                    let seg_ids = self.chain_step[ci].clone();
                    if forward {
                        for (sid, sense) in seg_ids {
                            oriented_edge_ids.push(self.oriented_edge(loop_id, sid, sense));
                        }
                    } else {
                        for (sid, sense) in seg_ids.into_iter().rev() {
                            oriented_edge_ids.push(self.oriented_edge(loop_id, sid, !sense));
                        }
                    }
                    i += run_len;
                    continue;
                }

                if self.solid.topology.half_edges[he_id].edge.is_none() {
                    // Orphan half-edge — boolean sewing leaves these when face
                    // boundaries can't be paired (curved-vs-polygonal mismatch).
                    // Gather the maximal consecutive orphan run and try to
                    // reconstruct it as one LINE or CIRCLE; fall back to
                    // per-half-edge line segments.
                    let mut run_len = 1;
                    while i + run_len < n
                        && self.solid.topology.half_edges[rotated[i + run_len]]
                            .edge
                            .is_none()
                    {
                        run_len += 1;
                    }
                    let run = &rotated[i..i + run_len];
                    let edge_ids = self.write_orphan_run(run, run_len == n);
                    for (sid, sense) in edge_ids {
                        oriented_edge_ids.push(self.oriented_edge(loop_id, sid, sense));
                    }
                    i += run_len;
                    continue;
                }

                let he = &self.solid.topology.half_edges[he_id];
                let edge_id = he.edge.expect("checked above");
                let (step_edge_id, sense) = self.edge_map[&edge_id];
                let orientation = (self.solid.topology.edges[edge_id].half_edge == he_id) == sense;

                let oe_id = self.oriented_edge(loop_id, step_edge_id, orientation);
                self.oriented_edge_map.insert(he_id, oe_id);

                oriented_edge_ids.push(oe_id);
                i += 1;
            }

            let el_id = self.alloc_id();
            let entity = write_edge_loop("", &oriented_edge_ids);
            self.emit(el_id, &entity);
            self.loop_map.insert(loop_id, el_id);
        }

        self.plan = plan;
        Ok(())
    }

    /// Full revolutions encode each unpaired rim as a single half-edge
    /// returning to its origin. Recover the actual circle from the owning
    /// analytic face; the opposite face can reuse the closed EDGE_CURVE.
    fn revolution_rim(&self, he: HalfEdgeId) -> Option<(Point3, f64, Dir3)> {
        let topo = &self.solid.topology;
        let h = &topo.half_edges[he];
        if h.origin != topo.half_edge_dest(he) || h.edge.is_some() {
            return None;
        }
        let lid = h.loop_id?;
        let face = &topo.faces[topo.loops[lid].face?];
        let surface = self.solid.geometry.surfaces[face.surface_index].as_any();
        let p = topo.vertices[h.origin].point;
        let sense = if face.orientation == Orientation::Forward { 1.0 } else { -1.0 };
        let (center, normal) = if let Some(plane) = surface.downcast_ref::<Plane>() {
            // The annular face constructor places its plane origin on the
            // rotation axis. Only its outer loop uses this convention.
            if lid != face.outer_loop || h.next != Some(he) {
                return None;
            }
            (plane.origin, *plane.normal_dir.as_ref() * sense)
        } else {
            let (origin, axis, expected) = if let Some(c) = surface.downcast_ref::<CylinderSurface>() {
                (c.center, *c.axis.as_ref(), c.radius)
            } else {
                let c = surface.downcast_ref::<ConeSurface>()?;
                let axis = *c.axis.as_ref();
                (c.apex, axis, (p - c.apex).dot(axis) * c.half_angle.tan())
            };
            let center = origin + axis * (p - origin).dot(axis);
            let seam = h.next?;
            if topo.half_edges[seam].twin != h.prev || h.prev.is_none()
                || ((p - center).norm() - expected).abs() > fit_tol(expected)
            {
                return None;
            }
            let other = topo.vertices[topo.half_edge_dest(seam)].point;
            let rise = (other - p).dot(axis);
            if rise.abs() < 1e-12 {
                return None;
            }
            (center, axis * (sense * rise.signum()))
        };
        let radius = (p - center).norm();
        (radius > 1e-12).then(|| (center, radius, Dir3::new_normalize(normal)))
    }

    /// If `loop_id` is entirely twinless half-edges tracing one full circle
    /// with no corners, the circle (traversal normal included).
    fn free_circle_loop(&self, loop_id: LoopId) -> Option<(Point3, f64, Dir3)> {
        let topo = &self.solid.topology;
        let mut points = Vec::new();
        for he in topo.loop_half_edges(loop_id) {
            let h = &topo.half_edges[he];
            if h.edge.is_some() {
                return None;
            }
            points.push(topo.vertices[h.origin].point);
        }
        let n = points.len();
        if n < 3
            || (0..n).any(|i| is_sharp(points[(i + n - 1) % n], points[i], points[(i + 1) % n]))
        {
            return None;
        }
        match classify_chain(&points, true)? {
            ChainGeom::Arc {
                center,
                radius,
                normal,
            } => {
                // Revolved annuli sample their inner loop about the sweep
                // axis regardless of cap side. A hole winds opposite the
                // outer rim on the oriented cap.
                let face = &topo.faces[topo.loops[loop_id].face?];
                let outer = topo.loops[face.outer_loop].half_edge;
                if loop_id != face.outer_loop {
                    if let Some((_, _, n)) = self.revolution_rim(outer) {
                        return Some((center, radius, Dir3::new_normalize(-*n.as_ref())));
                    }
                }
                Some((center, radius, normal))
            }
            ChainGeom::Line | ChainGeom::Spline(..) => None,
        }
    }

    /// The already-emitted arcs on the given circle, if together they form
    /// exactly one full cycle, in traversal order CCW about `normal`, each
    /// with whether its EDGE_CURVE runs that way.
    ///
    /// A free circle loop (a hole's cap) is written after the faces on the
    /// other side of its boundary, which are anchored at seam vertices or cut
    /// into strips; reusing their arcs keeps the boundary one set of edges.
    fn take_circle_cycle(
        &mut self,
        center: Point3,
        radius: f64,
        normal: Dir3,
    ) -> Option<Vec<(u64, bool)>> {
        let tol = fit_tol(radius);
        // Traversal-direction start vertex -> (edge, sense, end vertex).
        let mut next: HashMap<u64, (u64, bool, u64)> = HashMap::new();
        for c in self.curve_cache.values().flatten() {
            let CachedGeom::Arc {
                center: cc,
                radius: cr,
                normal: cn,
            } = &c.geom
            else {
                continue;
            };
            if (cc - center).norm() > tol || (cr - radius).abs() > tol {
                continue;
            }
            let d = cn.as_ref().dot(normal.as_ref());
            let step = if d > 0.999 {
                (c.start_vertex, (c.id, true, c.end_vertex))
            } else if d < -0.999 {
                (c.end_vertex, (c.id, false, c.start_vertex))
            } else {
                continue; // coplanar-centred arc on a tilted circle
            };
            if next.insert(step.0, step.1).is_some() {
                return None; // two arcs leave one vertex: ambiguous
            }
        }
        let (&first, _) = next.iter().min_by_key(|(v, _)| **v)?;
        let mut cycle = Vec::new();
        let mut v = first;
        loop {
            let (id, sense, end) = *next.get(&v)?;
            cycle.push((id, sense));
            v = end;
            if v == first {
                break;
            }
            if cycle.len() > next.len() {
                return None;
            }
        }
        // Every arc on this circle must be in the one cycle; leftovers mean
        // the circle is not simply this hole's boundary.
        if cycle.len() != next.len() {
            return None;
        }
        for entries in self.curve_cache.values_mut() {
            entries.retain(|c| !cycle.iter().any(|(id, _)| *id == c.id));
        }
        Some(cycle)
    }

    /// Whether a loop's run of half-edges traverses the chain in its forward
    /// (as-emitted) direction.
    fn chain_run_is_forward(&self, chain: &ChainPlan, run: &[HalfEdgeId], run_len: usize) -> bool {
        let topo = &self.solid.topology;
        if chain.edges.len() == 1 {
            // Single closed edge: direction is the canonical half-edge's, by
            // the same convention the plan used to orient the circle.
            return topo.edges[chain.edges[0]].half_edge == run[0];
        }
        let first_origin = topo.half_edges[run[0]].origin;
        if !chain.closed {
            return first_origin == chain.vertices[0];
        }
        // Closed multi-edge chain: compare consecutive origins to chain order.
        let k = chain.vertices.len();
        let j = chain
            .vertices
            .iter()
            .position(|v| *v == first_origin)
            .expect("run origin must be a chain vertex");
        debug_assert!(run_len >= 2);
        let second_origin = topo.half_edges[run[1]].origin;
        second_origin == chain.vertices[(j + 1) % k]
    }

    /// Emit STEP edges for a maximal run of orphan half-edges, reconstructing
    /// the run as one LINE or CIRCLE when the whole run verifies as such
    /// (falling back to per-half-edge line segments otherwise). Returns the
    /// STEP edge IDs in traversal order, each with whether it runs
    /// traversal-forward.
    ///
    /// Orphan half-edges have no twins, so the two loops sharing a boundary
    /// each reach this independently; classification is purely point-based
    /// and the closed-circle split vertices are canonical, so both sides
    /// reconstruct identical geometry, and the curve cache then hands the
    /// second side the first side's EDGE_CURVE (reversed) instead of a copy.
    fn write_orphan_run(&mut self, run: &[HalfEdgeId], closed: bool) -> Vec<(u64, bool)> {
        if let &[he] = run {
            if let Some((center, radius, normal)) = self.revolution_rim(he) {
                let topo = &self.solid.topology;
                let v = topo.half_edges[he].origin;
                let sv = self.vertex_map[&v];
                let p = topo.vertices[v].point;
                return vec![self.write_arc_edge_curve(sv, sv, p, center, radius, normal)];
            }
        }
        let vids: Vec<VertexId> = {
            let topo = &self.solid.topology;
            let mut v: Vec<VertexId> = run.iter().map(|he| topo.half_edges[*he].origin).collect();
            if !closed {
                v.push(topo.half_edge_dest(*run.last().unwrap()));
            }
            v
        };
        let points: Vec<Point3> = vids
            .iter()
            .map(|v| self.solid.topology.vertices[*v].point)
            .collect();
        let n_v = vids.len();

        let sharp = is_sharp;

        if closed {
            // A closed run is the entire loop (maximality), so cyclic
            // rotation of the emitted edges is harmless.
            let corners: Vec<usize> = (0..n_v)
                .filter(|&i| {
                    self.junctions.contains(&vids[i])
                        || sharp(
                            points[(i + n_v - 1) % n_v],
                            points[i],
                            points[(i + 1) % n_v],
                        )
                })
                .collect();
            if corners.is_empty() {
                if let Some(ChainGeom::Arc {
                    center,
                    radius,
                    normal,
                }) = classify_chain(&points, true)
                {
                    // Full circle: split at canonical (direction-independent)
                    // vertices so both sides of the boundary agree.
                    let (a, b) = canonical_split(&points);
                    let arc = |w: &mut Self, s: usize, e: usize| {
                        let sv = w.vertex_map[&vids[s]];
                        let ev = w.vertex_map[&vids[e]];
                        w.write_arc_edge_curve(sv, ev, points[s], center, radius, normal)
                    };
                    // Traversal order is a → b → a (a < b or not, the two
                    // arcs form the same cycle).
                    return vec![arc(self, a, b), arc(self, b, a)];
                }
                return self.write_orphan_fallback(run);
            }
            // Segment cyclically between corners, starting at the first one.
            let mut out = Vec::new();
            for (k, &c) in corners.iter().enumerate() {
                let next_c = corners[(k + 1) % corners.len()];
                let span = if next_c > c {
                    next_c - c
                } else {
                    n_v - c + next_c
                };
                let piece_vids: Vec<VertexId> = (0..=span).map(|j| vids[(c + j) % n_v]).collect();
                let piece_pts: Vec<Point3> = (0..=span).map(|j| points[(c + j) % n_v]).collect();
                let piece_hes: Vec<HalfEdgeId> = (0..span).map(|j| run[(c + j) % n_v]).collect();
                out.extend(self.write_orphan_piece(&piece_hes, &piece_vids, &piece_pts));
            }
            return out;
        }

        // Open run: pieces between the endpoints and any sharp corners.
        let mut bounds = vec![0usize];
        for i in 1..n_v - 1 {
            if self.junctions.contains(&vids[i]) || sharp(points[i - 1], points[i], points[i + 1]) {
                bounds.push(i);
            }
        }
        bounds.push(n_v - 1);
        let mut out = Vec::new();
        for w in bounds.windows(2) {
            let (s, e) = (w[0], w[1]);
            out.extend(self.write_orphan_piece(&run[s..e], &vids[s..=e], &points[s..=e]));
        }
        out
    }

    /// Rebuild a degenerate slit loop (a seam edge and its twin as the only
    /// boundary of a full cylindrical band face) by inserting the band's two
    /// boundary circles, each split at a synthesized antipodal vertex.
    /// Returns the STEP EDGE_LOOP id on success.
    fn try_write_slit_cylinder_loop(
        &mut self,
        loop_id: LoopId,
        he_ids: &[HalfEdgeId],
    ) -> Option<u64> {
        let topo = &self.solid.topology;
        let (a, b) = (he_ids[0], he_ids[1]);
        if topo.half_edges[a].twin != Some(b) || topo.half_edges[a].edge.is_none() {
            return None;
        }
        let face_id = topo.loops[loop_id].face?;
        let face = &topo.faces[face_id];
        let surface = &self.solid.geometry.surfaces[face.surface_index];
        if surface.surface_type() != SurfaceKind::Cylinder {
            return None;
        }
        let cyl = surface.as_any().downcast_ref::<CylinderSurface>()?;
        let axis = *cyl.axis.as_ref();

        let p_a0 = topo.vertices[topo.half_edges[a].origin].point;
        let p_a1 = topo.vertices[topo.half_edge_dest(a)].point;
        let seam = p_a1 - p_a0;
        let seam_len = seam.norm();
        if seam_len < 1e-9 || seam.cross(axis).norm() > fit_tol(seam_len) {
            return None; // not an axis-parallel seam
        }

        // Sign conventions: the loop winds CCW about the face's outward
        // normal. At the band end reached along +axis the boundary circle
        // runs CCW about (-outward_radial x sign) — combined: the traversal
        // normal is axis * (-s_n * s_d) where s_n = +1 for an outward-radial
        // face normal and s_d = +1 at the +axis end.
        let s_n: f64 = if face.orientation == Orientation::Forward {
            1.0
        } else {
            -1.0
        };

        let edge_id = topo.half_edges[a].edge.expect("checked above");
        let (step_line_id, line_sense) = self.edge_map[&edge_id];
        let canonical_is_a = (self.solid.topology.edges[edge_id].half_edge == a) == line_sense;

        let mut oriented: Vec<u64> = Vec::new();
        // Emit: a, circle at dest(a), b, circle at dest(b).
        for this_he in [a, b] {
            let orientation = if this_he == a {
                canonical_is_a
            } else {
                !canonical_is_a
            };
            oriented.push(self.oriented_edge(loop_id, step_line_id, orientation));

            let v_end = self.solid.topology.half_edge_dest(this_he);
            let p_end = self.solid.topology.vertices[v_end].point;
            let p_other =
                self.solid.topology.vertices[self.solid.topology.half_edges[this_he].origin].point;
            let s_d = (p_end - p_other).dot(axis).signum();
            let normal = Dir3::new_normalize(axis * (-s_n * s_d));

            let center = cyl.center + axis * (p_end - cyl.center).dot(axis);
            let radius = (p_end - center).norm();
            if (radius - cyl.radius).abs() > fit_tol(cyl.radius) {
                return None;
            }
            let antipode = center + (center - p_end);

            let sv = self.vertex_map[&v_end];
            let anti_point_id = self.alloc_id();
            self.emit(anti_point_id, &self.point_text(&antipode));
            let anti_vertex_id = self.alloc_id();
            self.emit(anti_vertex_id, &write_vertex_point("", anti_point_id));

            let arc1 = self.write_arc_edge_curve(sv, anti_vertex_id, p_end, center, radius, normal);
            let arc2 =
                self.write_arc_edge_curve(anti_vertex_id, sv, antipode, center, radius, normal);
            for (arc, sense) in [arc1, arc2] {
                oriented.push(self.oriented_edge(loop_id, arc, sense));
            }
        }

        let el_id = self.alloc_id();
        self.emit(el_id, &write_edge_loop("", &oriented));
        Some(el_id)
    }

    /// Emit one smooth orphan piece: a single LINE or CIRCLE arc if the whole
    /// piece verifies as one, else per-half-edge lines.
    fn write_orphan_piece(
        &mut self,
        hes: &[HalfEdgeId],
        vids: &[VertexId],
        points: &[Point3],
    ) -> Vec<(u64, bool)> {
        if let Some((center, radius, normal)) = self.short_rim(vids, points) {
            let sv = self.vertex_map[&vids[0]];
            let ev = self.vertex_map[vids.last().unwrap()];
            return vec![self.write_arc_edge_curve(sv, ev, points[0], center, radius, normal)];
        }
        if hes.len() >= 3 && vids.first() == vids.last() {
            // The run leaves a vertex and comes back to it (a full circle
            // anchored at a seam): fit it as closed. As an open chain the
            // last point's angle sits on the 0/2π branch cut and the
            // monotonicity check rejects it by rounding luck.
            if let Some(ChainGeom::Arc {
                center,
                radius,
                normal,
            }) = classify_chain(&points[..points.len() - 1], true)
            {
                let v = self.vertex_map[&vids[0]];
                return vec![self.write_arc_edge_curve(v, v, points[0], center, radius, normal)];
            }
        }
        if hes.len() >= 2 {
            match classify_chain(points, false) {
                Some(ChainGeom::Line) => {
                    return vec![
                        self.write_line_edge_curve(*vids.first().unwrap(), *vids.last().unwrap(), None)
                    ];
                }
                Some(ChainGeom::Arc {
                    center,
                    radius,
                    normal,
                }) => {
                    let sv = self.vertex_map[vids.first().unwrap()];
                    let ev = self.vertex_map[vids.last().unwrap()];
                    return vec![
                        self.write_arc_edge_curve(sv, ev, points[0], center, radius, normal)
                    ];
                }
                Some(ChainGeom::Spline(..)) | None => {}
            }
        }
        self.write_orphan_fallback(hes)
    }

    /// One line edge per orphan half-edge (the pre-reconstruction behavior).
    fn write_orphan_fallback(&mut self, hes: &[HalfEdgeId]) -> Vec<(u64, bool)> {
        hes.iter()
            .map(|he_id| {
                let start_vid = self.solid.topology.half_edges[*he_id].origin;
                let end_vid = self.solid.topology.half_edge_dest(*he_id);
                self.write_line_edge_curve(start_vid, end_vid, None)
            })
            .collect()
    }

    fn write_faces(&mut self) -> Result<(), StepError> {
        let topo = &self.solid.topology;
        let mut reversed = HashMap::new();
        if self.check_incidence {
            let solid = &topo.solids[self.solid.solid_id];
            for &shell in std::iter::once(&solid.outer_shell).chain(&solid.void_shells) {
                self.orient_shell(shell, &mut reversed)?;
            }
        }

        for (face_id, face) in &topo.faces {
            let surface_id = if let Some((arc, axis)) = sketch::narrow_arc(self.solid, face_id) {
                let curve = self.write_spline(&arc, None);
                let surface = self.linear_extrusion(curve, &axis);
                let id = self.alloc_id();
                self.emit(id, &surface);
                id
            } else {
                self.surface_map[&face.surface_index]
            };

            // Write outer bound
            let direct = !reversed.get(&face_id).copied().unwrap_or(false);
            let outer_loop_id = self.loop_map[&face.outer_loop];
            let outer_bound_id = self.alloc_id();
            let entity = write_face_bound("", outer_loop_id, direct, true);
            self.emit(outer_bound_id, &entity);

            let mut bound_ids = vec![outer_bound_id];

            // Write inner bounds (holes)
            for inner_loop in &face.inner_loops {
                let inner_loop_id = self.loop_map[inner_loop];
                let inner_bound_id = self.alloc_id();
                let entity = write_face_bound("", inner_loop_id, direct, false);
                self.emit(inner_bound_id, &entity);
                bound_ids.push(inner_bound_id);
            }

            self.face_bound_map.insert(face_id, outer_bound_id);

            // Write face
            // ORIENTED_CLOSED_SHELL reverses the cavity as a whole.
            // Store its underlying CLOSED_SHELL outward-facing.
            let cavity = face.shell.is_some_and(|id| {
                matches!(topo.shells[id].shell_type, solidgrad_topo::ShellType::Void)
            });
            let reversed = cavity ^ (self.reversed_cap == Some(face.surface_index));
            let same_sense = (face.orientation == Orientation::Forward) != reversed;
            let step_face_id = self.alloc_id();
            let entity = write_advanced_face("", &bound_ids, surface_id, same_sense);
            self.emit(step_face_id, &entity);
            self.face_map.insert(face_id, step_face_id);
        }

        Ok(())
    }

    // Some Boolean walls retain the positive surface loop even when the
    // face is reversed. Orient all bounds of a face together. A paired edge
    // constrains the relative polarity of its two incident faces, including
    // the case where both sides of a seam belong to the same face.
    fn orient_shell(
        &self,
        id: solidgrad_topo::ShellId,
        reversed: &mut HashMap<FaceId, bool>,
    ) -> Result<(), StepError> {
        let topo = &self.solid.topology;
        let shell = &topo.shells[id];
        let mut incidence = HashMap::<u64, Vec<(FaceId, bool)>>::new();
        for &fid in &shell.faces {
            let face = &topo.faces[fid];
            for lid in std::iter::once(&face.outer_loop).chain(&face.inner_loops) {
                for &(edge, forward) in self.loop_uses.get(lid).into_iter().flatten() {
                    incidence.entry(edge).or_default().push((fid, forward));
                }
            }
        }
        let bad = incidence.values().filter(|uses| uses.len() != 2).count();
        if bad != 0 {
            return Err(StepError::InvalidGeometry(format!(
                "cannot write CLOSED_SHELL: {bad} of {} edges do not have exactly two uses",
                incidence.len()
            )));
        }
        let mut neighbors = HashMap::<FaceId, Vec<(FaceId, bool)>>::new();
        for uses in incidence.values() {
            let (a, u) = uses[0];
            let (b, v) = uses[1];
            neighbors.entry(a).or_default().push((b, u == v));
            neighbors.entry(b).or_default().push((a, u == v));
        }
        // Prefer an unreversed support as the anchor of each component.
        // Already consistent shells keep every original bound orientation.
        for orientation in [Orientation::Forward, Orientation::Reversed] {
            for &root in &shell.faces {
                if topo.faces[root].orientation != orientation || reversed.contains_key(&root) {
                    continue;
                }
                reversed.insert(root, false);
                let mut stack = vec![root];
                while let Some(face) = stack.pop() {
                    for &(other, flip) in neighbors.get(&face).into_iter().flatten() {
                        let needed = reversed[&face] ^ flip;
                        match reversed.insert(other, needed) {
                            Some(prev) if prev != needed => {
                                return Err(StepError::InvalidGeometry(
                                    "cannot write CLOSED_SHELL: inconsistent edge orientations".into(),
                                ));
                            }
                            None => stack.push(other),
                            _ => {}
                        }
                    }
                }
            }
        }
        Ok(())
    }

    /// OCCT can reverse an entire distant cylinder on import when its
    /// periodic wall is the first face it classifies. A planar cap gives
    /// the reader a stable first face. CLOSED_SHELL is a set, so changing
    /// its iteration order preserves all face senses and edge uses.
    fn prefer_caps_first(&self, faces: &[FaceId]) -> bool {
        let [wall, a, b] = faces else { return false; };
        let surface = |id: FaceId| {
            &self.solid.geometry.surfaces[self.solid.topology.faces[id].surface_index]
        };
        surface(*wall)
            .as_any()
            .downcast_ref::<CylinderSurface>()
            .is_some_and(distant_axis)
            && surface(*a).surface_type() == SurfaceKind::Plane
            && surface(*b).surface_type() == SurfaceKind::Plane
    }

    fn write_shell(&mut self, id: solidgrad_topo::ShellId) -> u64 {
        let shell = &self.solid.topology.shells[id];
        let mut face_ids: Vec<u64> = shell.faces.iter().map(|fid| self.face_map[fid]).collect();
        if let Some(first) = self.first_wall {
            if let Some(i) = shell.faces.iter().position(|&id| id == first) {
                face_ids[..=i].rotate_right(1);
            }
        } else if self.prefer_caps_first(&shell.faces) {
            face_ids.rotate_left(1);
        }

        let shell_id = self.alloc_id();
        let entity = write_closed_shell("", &face_ids);
        self.emit(shell_id, &entity);

        shell_id
    }

    fn write_solid(&mut self, name: &str) -> Result<u64, StepError> {
        let solid = &self.solid.topology.solids[self.solid.solid_id];
        let voids = solid.void_shells.clone();
        let shell_id = self.write_shell(solid.outer_shell);
        let mut refs = Vec::with_capacity(voids.len());
        for id in voids {
            let shell = self.write_shell(id);
            let oriented = self.alloc_id();
            self.emit(oriented, &format!("ORIENTED_CLOSED_SHELL('', *, #{shell}, .F.)"));
            refs.push(format!("#{oriented}"));
        }
        let solid_id = self.alloc_id();
        // STEP strings are single-quote delimited; strip quotes from names.
        let name = name.replace('\'', "");
        let entity = if refs.is_empty() {
            write_manifold_solid_brep(&name, shell_id)
        } else {
            format!("BREP_WITH_VOIDS('{name}', #{shell_id}, ({}))", refs.join(", "))
        };
        self.emit(solid_id, &entity);
        Ok(solid_id)
    }
}

/// Vertices where a twinless boundary must be cut: those incident to three
/// or more distinct faces (where the face across the boundary changes), and
/// those at the end of a real (non-orphan) edge, such as a cylinder's seam.
/// Interior chord vertices of a twinless boundary touch only orphan
/// half-edges of its two faces, so both sides cut it at the same vertices.
fn junction_vertices(
    solid: &BRepSolid,
    orphan_faces: &mut short_rim::OrphanFaces,
) -> std::collections::HashSet<VertexId> {
    let topo = &solid.topology;
    let mut faces: HashMap<VertexId, Vec<FaceId>> = HashMap::new();
    let mut out = std::collections::HashSet::new();
    for (he_id, he) in &topo.half_edges {
        let Some(face) = he.loop_id.and_then(|l| topo.loops[l].face) else {
            continue;
        };
        if he.edge.is_some() {
            out.insert(he.origin);
            out.insert(topo.half_edge_dest(he_id));
        } else if let Some(next) = he.next {
            orphan_faces.insert(he.origin, topo.half_edges[next].origin, face);
        }
        let fs = faces.entry(he.origin).or_default();
        if !fs.contains(&face) {
            fs.push(face);
        }
    }
    out.extend(
        faces
            .into_iter()
            .filter(|(_, fs)| fs.len() >= 3)
            .map(|(v, _)| v),
    );
    out
}

/// Whether the chord polyline turns sharply at `cur`.
///
/// Chords along a tessellated smooth curve turn by a small angle per step;
/// corners (tangent discontinuities) turn sharply. Splitting at sharp turns
/// is symmetric under traversal reversal, keeping the two sides of a
/// boundary consistent. cos(40°): full circles tessellated with ≥ 9
/// segments survive as one piece.
fn is_sharp(prev: Point3, cur: Point3, next: Point3) -> bool {
    const COS_SHARP: f64 = 0.766;
    let a = cur - prev;
    let b = next - cur;
    let (na, nb) = (a.norm(), b.norm());
    na < 1e-12 || nb < 1e-12 || a.dot(b) / (na * nb) < COS_SHARP
}

/// Simple date string without external chrono dependency.
fn chrono_lite_date() -> String {
    // Just return a placeholder - real implementation would use system time
    "2024-01-01T00:00:00".to_string()
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::reader::read_step_from_buffer;
    use solidgrad_geom::{BilinearSurface, GeometryStore, Surface};
    use solidgrad_math::Point3;
    use solidgrad_nurbs::BSplineSurface;
    use solidgrad_primitives::make_cube;
    use solidgrad_topo::{Orientation, ShellType, Topology};

    #[test]
    fn missing_shell_face_rejects_unpaired_step_edges() {
        let mut solid = make_cube(3., 4., 5.);
        let outer = solid.topology.solids[solid.solid_id].outer_shell;
        solid.topology.shells[outer].faces.pop().unwrap();
        let err = write_step_to_buffer_checked(&solid).unwrap_err();
        assert!(err.to_string().contains("4 of 12 edges"), "{err}");
    }

    #[test]
    fn cap_reference_uses_transverse_offset_independent_of_axis_sign() {
        let mut c = CylinderSurface::new(1.);
        c.center = Point3::new(2., -1e8, 1e12);
        assert_eq!(*cap_reference(&c).unwrap().as_ref(), Vec3::y());
        c.axis = Dir3::new_normalize(-Vec3::z());
        assert_eq!(*cap_reference(&c).unwrap().as_ref(), Vec3::y());
        c.axis = Dir3::new_normalize(Vec3::new(1., 1., 1.));
        assert!(cap_reference(&c).is_none());
    }

    #[test]
    fn circular_extrusion_only_for_distant_radial_offsets() {
        let mut c = CylinderSurface::new(3.);
        assert!(!use_circular_extrusion(&c));
        c.center.z = 1e9;
        assert!(!use_circular_extrusion(&c));
        c.center.x = 1e9;
        assert!(use_circular_extrusion(&c));
        c.axis = Dir3::new_normalize(Vec3::new(0., 1., 1.));
        assert!(!use_circular_extrusion(&c));
        c.center = Point3::new(1e7, 0., 0.);
        assert!(use_circular_extrusion(&c));
        c.radius = 100.;
        assert!(!use_circular_extrusion(&c));
    }

    #[test]
    fn distant_carrier_keeps_the_circle_frame_and_unit_axis() {
        let mut solid = solidgrad_primitives::make_cylinder(3., 8., 32);
        let mut c = CylinderSurface::with_axis(Point3::new(1e9, 0., 0.), -Vec3::y(), 3.);
        c.ref_dir = Dir3::new_normalize(Vec3::z());
        // Exercise the surface table alone, independently of edge fitting.
        solid.geometry.surfaces[0] = Box::new(c.clone());
        let mut writer = StepWriter::with_start_id(&solid, 1);
        writer.write_surfaces().unwrap();
        let entities = parse_entities(&writer.output.join("\n"));
        let id = writer.surface_map[&0];
        assert!(entities[&id].starts_with("SURFACE_OF_LINEAR_EXTRUSION("));
        assert_eq!(ids_of_type(&entities, "CIRCLE").len(), 1);
        assert_eq!(ids_of_type(&entities, "VECTOR").len(), 1);
        assert!(entities.values().any(|v| v.starts_with("VECTOR(") && v.ends_with(", 1.)")));
        assert_eq!(
            entities.values().filter(|v| **v == write_direction(&c.axis, "")).count(),
            2
        );
        assert!(entities.values().any(|v| *v == write_direction(&c.ref_dir, "")));
    }

    #[test]
    fn periodic_primitives_do_not_export_collapsed_lines() {
        use solidgrad_primitives::{make_sphere, make_torus};
        let sphere = write_step_to_buffer(&make_sphere(7.0, 24)).unwrap();
        let text = String::from_utf8_lossy(&sphere);
        assert!(text.contains("= VERTEX_LOOP("));
        assert!(!text.contains("= LINE("));
        let imported = read_step_from_buffer(&sphere).unwrap();
        assert_eq!(imported.len(), 1);
        assert_eq!(imported[0].topology.faces.len(), 1);
        assert_eq!(imported[0].topology.edges.len(), 2);

        let torus = write_step_to_buffer(&make_torus(10.0, 2.0, 24)).unwrap();
        let text = String::from_utf8_lossy(&torus);
        assert_eq!(text.matches("= CIRCLE(").count(), 2);
        assert!(!text.contains("= LINE("));
        assert_eq!(text.matches("= ORIENTED_EDGE(").count(), 4);
    }

    #[test]
    fn test_write_cube() {
        let cube = make_cube(10.0, 10.0, 10.0);
        let buffer = write_step_to_buffer(&cube).unwrap();
        let content = String::from_utf8_lossy(&buffer);

        // Check essential content
        assert!(content.contains("ISO-10303-21"));
        assert!(content.contains("MANIFOLD_SOLID_BREP"));
        assert!(content.contains("CLOSED_SHELL"));
        assert!(content.contains("ADVANCED_FACE"));
        assert!(content.contains("PLANE("));
        assert!(content.contains("CARTESIAN_POINT"));
    }

    /// Parse the DATA section into `id -> entity body` (text after `=`,
    /// trailing `;` stripped). Deliberately independent of vcad's own STEP
    /// parser: these conformance tests must not share an oracle with the
    /// reader, or a layer both sides skip goes untested (the round-trip
    /// tests passed for months on files every conforming importer rejected).
    fn parse_entities(content: &str) -> HashMap<u64, String> {
        let mut map = HashMap::new();
        for line in content.lines() {
            let Some(rest) = line.strip_prefix('#') else {
                continue;
            };
            let Some((id, body)) = rest.split_once('=') else {
                continue;
            };
            let Ok(id) = id.trim().parse::<u64>() else {
                continue;
            };
            map.insert(id, body.trim().trim_end_matches(';').trim().to_string());
        }
        map
    }

    fn ids_of_type(map: &HashMap<u64, String>, ty: &str) -> Vec<u64> {
        let mut ids: Vec<u64> = map
            .iter()
            .filter(|(_, body)| {
                body.strip_prefix(ty)
                    .map(|rest| rest.trim_start().starts_with('('))
                    .unwrap_or(false)
            })
            .map(|(&id, _)| id)
            .collect();
        ids.sort_unstable();
        ids
    }

    /// Entity ids referenced (as `#N`) inside a body string.
    fn refs_in(body: &str) -> Vec<u64> {
        let mut refs = Vec::new();
        let bytes = body.as_bytes();
        let mut i = 0;
        while i < bytes.len() {
            if bytes[i] == b'#' {
                let start = i + 1;
                let mut end = start;
                while end < bytes.len() && bytes[end].is_ascii_digit() {
                    end += 1;
                }
                if end > start {
                    refs.push(body[start..end].parse().unwrap());
                }
                i = end;
            } else {
                i += 1;
            }
        }
        refs
    }

    /// Assert the product/representation anchor a conforming importer
    /// traverses: PRODUCT -> ... -> SDR -> ABSR(all solids, unit context).
    fn assert_anchor_graph(content: &str) {
        let map = parse_entities(content);

        // Header: FILE_SCHEMA must carry the AP214 object identifier.
        assert!(
            content.contains("FILE_SCHEMA(('AUTOMOTIVE_DESIGN { 1 0 10303 214 3 1 1 }'));"),
            "FILE_SCHEMA must include the AP214 object-identifier suffix"
        );

        // Exactly one SDR per file.
        let sdrs = ids_of_type(&map, "SHAPE_DEFINITION_REPRESENTATION");
        assert_eq!(sdrs.len(), 1, "expected exactly one SDR, got {sdrs:?}");
        let sdr_refs = refs_in(&map[&sdrs[0]]);
        assert_eq!(
            sdr_refs.len(),
            2,
            "SDR must reference (PDS, representation)"
        );

        // SDR arg 0 chains PDS -> PD -> PDF -> PRODUCT.
        let pds = &map[&sdr_refs[0]];
        assert!(
            pds.starts_with("PRODUCT_DEFINITION_SHAPE"),
            "SDR arg0: {pds}"
        );
        let pd = &map[refs_in(pds).last().unwrap()];
        assert!(pd.starts_with("PRODUCT_DEFINITION"), "PDS ref: {pd}");
        let pdf = &map[&refs_in(pd)[0]];
        assert!(
            pdf.starts_with("PRODUCT_DEFINITION_FORMATION"),
            "PD arg2: {pdf}"
        );
        let product = &map[refs_in(pdf).last().unwrap()];
        assert!(product.starts_with("PRODUCT"), "PDF ref: {product}");

        // SDR arg 1 is the ABSR; it must reference every MANIFOLD_SOLID_BREP.
        let absr = &map[&sdr_refs[1]];
        assert!(
            absr.starts_with("ADVANCED_BREP_SHAPE_REPRESENTATION"),
            "SDR arg1: {absr}"
        );
        let absr_refs = refs_in(absr);
        let solids = ids_of_type(&map, "MANIFOLD_SOLID_BREP");
        assert!(!solids.is_empty(), "no MANIFOLD_SOLID_BREP entities");
        for solid in &solids {
            assert!(
                absr_refs.contains(solid),
                "ABSR does not reference solid #{solid}: {absr}"
            );
        }

        // The ABSR's last ref is the geometric context; it must be the
        // complex instance carrying GLOBAL_UNIT_ASSIGNED_CONTEXT, and that
        // context must reference a LENGTH_UNIT.
        let ctx = &map[absr_refs.last().unwrap()];
        assert!(
            ctx.contains("GEOMETRIC_REPRESENTATION_CONTEXT")
                && ctx.contains("GLOBAL_UNIT_ASSIGNED_CONTEXT")
                && ctx.contains("GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT"),
            "ABSR context is not a unit-assigned representation context: {ctx}"
        );
        let has_length_unit = refs_in(ctx)
            .iter()
            .any(|r| map[r].contains("LENGTH_UNIT()") && map[r].contains("SI_UNIT"));
        assert!(
            has_length_unit,
            "context does not reference an SI LENGTH_UNIT: {ctx}"
        );
    }

    #[test]
    fn test_anchor_graph_single_body() {
        let cube = make_cube(10.0, 10.0, 10.0);
        let buffer = write_step_to_buffer(&cube).unwrap();
        assert_anchor_graph(&String::from_utf8_lossy(&buffer));
    }

    #[test]
    fn test_anchor_graph_multi_body() {
        let a = make_cube(10.0, 10.0, 10.0);
        let b = make_cube(5.0, 5.0, 20.0);
        let buffer = write_step_solids_to_buffer(&[(&a, "A"), (&b, "B")]).unwrap();
        let content = String::from_utf8_lossy(&buffer);
        assert_anchor_graph(&content);
        let map = parse_entities(&content);
        assert_eq!(ids_of_type(&map, "MANIFOLD_SOLID_BREP").len(), 2);
    }

    #[test]
    fn test_roundtrip_cube() {
        // Create a cube
        let original = make_cube(10.0, 20.0, 30.0);

        // Write to STEP
        let buffer = write_step_to_buffer(&original).unwrap();

        // Read back
        let solids = read_step_from_buffer(&buffer).unwrap();
        assert_eq!(solids.len(), 1);

        let imported = &solids[0];

        // Verify topology matches
        assert_eq!(
            original.topology.vertices.len(),
            imported.topology.vertices.len()
        );
        assert_eq!(original.topology.faces.len(), imported.topology.faces.len());
        assert_eq!(original.topology.edges.len(), imported.topology.edges.len());

        // Verify geometry matches
        assert_eq!(
            original.geometry.surfaces.len(),
            imported.geometry.surfaces.len()
        );
    }

    /// Helper: build a minimal BRepSolid with a single face using the given surface.
    fn make_single_face_solid(surface: Box<dyn Surface>, corners: [Point3; 4]) -> BRepSolid {
        let mut topo = Topology::new();
        let mut geom = GeometryStore::new();

        let surf_idx = geom.add_surface(surface);

        let v0 = topo.add_vertex(corners[0]);
        let v1 = topo.add_vertex(corners[1]);
        let v2 = topo.add_vertex(corners[2]);
        let v3 = topo.add_vertex(corners[3]);

        let he0 = topo.add_half_edge(v0);
        let he1 = topo.add_half_edge(v1);
        let he2 = topo.add_half_edge(v2);
        let he3 = topo.add_half_edge(v3);

        let loop_id = topo.add_loop(&[he0, he1, he2, he3]);
        let face_id = topo.add_face(loop_id, surf_idx, Orientation::Forward);

        // Create twin half-edges for edge pairing
        let he0t = topo.add_half_edge(v1);
        let he1t = topo.add_half_edge(v2);
        let he2t = topo.add_half_edge(v3);
        let he3t = topo.add_half_edge(v0);

        topo.add_edge(he0, he0t);
        topo.add_edge(he1, he1t);
        topo.add_edge(he2, he2t);
        topo.add_edge(he3, he3t);

        let shell_id = topo.add_shell(vec![face_id], ShellType::Outer);
        let solid_id = topo.add_solid(shell_id);

        BRepSolid {
            topology: topo,
            geometry: geom,
            solid_id,
        }
    }

    #[test]
    fn test_write_bspline_surface() {
        // Create a simple bicubic B-spline surface (4x4 control points)
        let mut control_points = Vec::new();
        for v in 0..4 {
            for u in 0..4 {
                control_points.push(Point3::new(
                    u as f64 * 10.0,
                    v as f64 * 10.0,
                    if u == 1 && v == 1 { 5.0 } else { 0.0 },
                ));
            }
        }
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let bspline = BSplineSurface::new(control_points, 4, 4, knots.clone(), knots, 3, 3);

        let corners = [
            bspline.eval(0.0, 0.0),
            bspline.eval(1.0, 0.0),
            bspline.eval(1.0, 1.0),
            bspline.eval(0.0, 1.0),
        ];

        let solid = make_single_face_solid(Box::new(bspline), corners);
        let buffer = write_step_to_buffer(&solid).unwrap();
        let content = String::from_utf8_lossy(&buffer);

        // Must contain B_SPLINE_SURFACE_WITH_KNOTS, not PLANE
        assert!(
            content.contains("B_SPLINE_SURFACE_WITH_KNOTS"),
            "B-spline surface should be written as B_SPLINE_SURFACE_WITH_KNOTS, got:\n{}",
            content
        );
        assert!(
            !content.contains("PLANE('"),
            "B-spline surface should NOT be written as PLANE"
        );
    }

    #[test]
    fn test_write_bilinear_planar() {
        // A planar bilinear surface should export as PLANE
        let bilinear = BilinearSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
        );
        assert!(bilinear.is_planar());

        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
        ];

        let solid = make_single_face_solid(Box::new(bilinear), corners);
        let buffer = write_step_to_buffer(&solid).unwrap();
        let content = String::from_utf8_lossy(&buffer);

        assert!(
            content.contains("PLANE('"),
            "Planar bilinear should be written as PLANE"
        );
        assert!(
            !content.contains("B_SPLINE_SURFACE_WITH_KNOTS"),
            "Planar bilinear should NOT be written as B_SPLINE_SURFACE_WITH_KNOTS"
        );
    }

    #[test]
    fn test_write_bilinear_nonplanar() {
        // A non-planar bilinear surface should export as B_SPLINE degree 1
        let bilinear = BilinearSurface::new(
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(0.0, 10.0, 0.0),
            Point3::new(10.0, 10.0, 5.0), // Not coplanar
        );
        assert!(!bilinear.is_planar());

        let corners = [
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(10.0, 0.0, 0.0),
            Point3::new(10.0, 10.0, 5.0),
            Point3::new(0.0, 10.0, 0.0),
        ];

        let solid = make_single_face_solid(Box::new(bilinear), corners);
        let buffer = write_step_to_buffer(&solid).unwrap();
        let content = String::from_utf8_lossy(&buffer);

        assert!(
            content.contains("B_SPLINE_SURFACE_WITH_KNOTS"),
            "Non-planar bilinear should be written as B_SPLINE_SURFACE_WITH_KNOTS"
        );
        assert!(
            !content.contains("PLANE('"),
            "Non-planar bilinear should NOT be written as PLANE"
        );
    }

    /// A rational patch (quarter-cylinder, weights 1, √½, 1) exports as the
    /// RATIONAL complex entity and reads back as the same surface. It used
    /// to abort the export: "failed to downcast BSpline surface".
    #[test]
    fn test_roundtrip_rational_surface() {
        use solidgrad_nurbs::WeightedPoint;
        let w = std::f64::consts::FRAC_1_SQRT_2;
        let arc = [(10.0, 0.0, 1.0), (10.0, 10.0, w), (0.0, 10.0, 1.0)];
        let mut cps = Vec::new();
        for z in [0.0, 20.0] {
            for (x, y, wt) in arc {
                cps.push(WeightedPoint::new(Point3::new(x, y, z), wt));
            }
        }
        let k2 = vec![0.0, 0.0, 0.0, 1.0, 1.0, 1.0];
        let k1 = vec![0.0, 0.0, 1.0, 1.0];
        let nurbs = NurbsSurface::new(cps, 3, 2, k2, k1, 2, 1);
        let probe =
            |s: &dyn solidgrad_geom::Surface| s.evaluate(solidgrad_math::Point2::new(0.5, 0.5));
        let want = probe(&nurbs);
        assert!(((want.x.powi(2) + want.y.powi(2)).sqrt() - 10.0).abs() < 1e-9);
        let corners = [
            probe_at(&nurbs, 0.0, 0.0),
            probe_at(&nurbs, 1.0, 0.0),
            probe_at(&nurbs, 1.0, 1.0),
            probe_at(&nurbs, 0.0, 1.0),
        ];
        let solid = make_single_face_solid(Box::new(nurbs), corners);
        let buffer = write_step_to_buffer(&solid).unwrap();
        let text = String::from_utf8_lossy(&buffer);
        assert!(text.contains("RATIONAL_B_SPLINE_SURFACE"));
        let solids = read_step_from_buffer(&buffer).unwrap();
        let back = solids[0]
            .geometry
            .surfaces
            .iter()
            .find(|s| s.surface_type() == SurfaceKind::BSpline)
            .expect("rational patch after round trip");
        let got = probe(back.as_ref());
        assert!((got - want).norm() < 1e-6, "{got:?} vs {want:?}");
    }

    fn probe_at(s: &dyn solidgrad_geom::Surface, u: f64, v: f64) -> Point3 {
        s.evaluate(solidgrad_math::Point2::new(u, v))
    }

    #[test]
    fn test_roundtrip_bspline_surface() {
        // Create a B-spline surface, write to STEP, read back, verify geometry preserved
        let mut control_points = Vec::new();
        for v in 0..4 {
            for u in 0..4 {
                control_points.push(Point3::new(
                    u as f64 * 10.0,
                    v as f64 * 10.0,
                    if (u == 1 || u == 2) && (v == 1 || v == 2) {
                        5.0
                    } else {
                        0.0
                    },
                ));
            }
        }
        let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
        let bspline = BSplineSurface::new(
            control_points.clone(),
            4,
            4,
            knots.clone(),
            knots.clone(),
            3,
            3,
        );

        let corners = [
            bspline.eval(0.0, 0.0),
            bspline.eval(1.0, 0.0),
            bspline.eval(1.0, 1.0),
            bspline.eval(0.0, 1.0),
        ];

        let solid = make_single_face_solid(Box::new(bspline), corners);
        let buffer = write_step_to_buffer(&solid).unwrap();

        // Read back
        let solids = read_step_from_buffer(&buffer).unwrap();
        assert_eq!(solids.len(), 1);

        let imported = &solids[0];

        // Find the B-spline surface in imported geometry
        let imported_bspline = imported
            .geometry
            .surfaces
            .iter()
            .find(|s| s.surface_type() == SurfaceKind::BSpline)
            .expect("Should have a BSpline surface after roundtrip");

        let imported_bspline = imported_bspline
            .as_any()
            .downcast_ref::<BSplineSurface>()
            .unwrap();

        // Verify control points match
        assert_eq!(imported_bspline.n_u, 4);
        assert_eq!(imported_bspline.n_v, 4);
        assert_eq!(imported_bspline.degree_u, 3);
        assert_eq!(imported_bspline.degree_v, 3);
        assert_eq!(imported_bspline.control_points.len(), 16);

        for (orig, imported) in control_points
            .iter()
            .zip(imported_bspline.control_points.iter())
        {
            assert!(
                (orig.x - imported.x).abs() < 1e-6
                    && (orig.y - imported.y).abs() < 1e-6
                    && (orig.z - imported.z).abs() < 1e-6,
                "Control point mismatch: {:?} vs {:?}",
                orig,
                imported
            );
        }

        // Verify surface evaluates to same points
        for &(u, v) in &[(0.0, 0.0), (0.5, 0.5), (1.0, 1.0), (0.25, 0.75)] {
            let orig_pt = {
                let knots = vec![0.0, 0.0, 0.0, 0.0, 1.0, 1.0, 1.0, 1.0];
                let orig =
                    BSplineSurface::new(control_points.clone(), 4, 4, knots.clone(), knots, 3, 3);
                orig.eval(u, v)
            };
            let imported_pt = imported_bspline.eval(u, v);
            assert!(
                (orig_pt.x - imported_pt.x).abs() < 1e-6
                    && (orig_pt.y - imported_pt.y).abs() < 1e-6
                    && (orig_pt.z - imported_pt.z).abs() < 1e-6,
                "Surface eval mismatch at ({}, {}): {:?} vs {:?}",
                u,
                v,
                orig_pt,
                imported_pt
            );
        }
    }
}
