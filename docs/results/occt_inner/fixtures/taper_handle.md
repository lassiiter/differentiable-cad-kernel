# Tapered vessel and high handle

The [reported dimensions and polygon](../../../../validation/occt_inner/handle218.json) reproduce a silent error on CPU package 210 at kernel `54bcdcc6`. A CadQuery Boolean of two frusta followed by a fuse with a planar extrusion gives 299816.3233682 mm³. The direct STEP import measured 299465.6347208 mm³, **0.11697% low**. The shape passed OCCT validity and contained one solid.

## Why the solid count was insufficient

The [complete import](whole219.json) contains a solid **and a separate shell**. The [isolated solid](handle218.json) measures 289860.8951808 mm³, matching the cup alone. The [STEP graph](incidence219.json) declares a single closed shell but uses 72 of its 248 edges just once. All 72 belong to planar faces. The independent reference includes four hyperbolic edges where the side planes of the handle meet the tapered wall. The [cone splitter](../../../../crates/vcad-kernel-booleans/src/split.rs) returns an unchanged conical face for sampled intersections. The [intersection routine](../../../../crates/vcad-kernel-booleans/src/ssi.rs) currently samples planes parallel to the cone axis and displaced from its apex.

The [first diagnostic](../../../../validation/occt_inner/taper_handle.py) deliberately records the solid alone. For the taller reverse-order case it reports an assertion because no solid was present. Its mesh volumes are separate estimates. For example, the nominal joined mesh measured 299860.1060140 mm³ at all three requested densities. Neither a mesh volume nor the number of solids certifies a complete exchange file.

## Variations

The [full comparison](../../../../validation/occt_inner/join_export.py) records the complete root, its children and its only solid when present. It exercises direct and captured exports, both operand orders, four rotations around the axisymmetric cup's axis and the original height plus a 10% increase. The polygon is regenerated for the taller fixture. Of the [32 attempts](join219.json), 14 reported Boolean fallback. The other 18 produced incorrect files. Ten had a separate shell and eight contained no solid. All 14 positive controls passed, including the two components at each height and three cylindrical mugs through both APIs.

[Notched and bored cube controls](quarter219.json) show a separate orientation issue. All 16 imported correctly. On three representative cuts [edge inspection](pair222.json) found both adjacent faces traversing some edges in the same direction. Rejecting every such pair without repairing orientation would lose usable geometry.

[Exact PowerShell commands](handle_commands219.json) include the extraction and STEP graph checks. The committed inputs can be used without the renderer.
