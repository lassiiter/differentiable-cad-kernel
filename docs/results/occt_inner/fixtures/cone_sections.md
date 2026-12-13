# Finite sections of conical walls

The [tapered handle](taper_handle.md) has side planes at Y = +/-5 mm. The cone's original angular sweep supplied **no points on the finite wall** for the positive offset in any of the 24 combinations of placement, reference angle and operand order. OCCT found two distinct hyperbolic arcs. The new bounded section gives nine points on each arc in the local example. The largest sampled OCCT-to-polyline distance there was 0.0000441 mm. The two curves still require a downstream conical face split before the handle can be joined.

## Intersection results

The [Rust probe](../../../../validation/occt_inner/cone_section.rs) covers three frusta including an inverted taper, three world translations (0, 1e8 and 1e10 mm per coordinate with opposite sign on Y), four cone reference angles, six offsets and both surface orders. The [OCCT comparison](../../../../validation/occt_inner/cone_section.py) uses BRepAlgoAPI_Section on the lateral face and a plane larger than the part. The references stay in local coordinates while the kernel solves at the specified placement. The input height limits in this probe come from the frustum dimensions. The Boolean pipeline derives its own limits from both rims of the conical face.

| Infinite surface check | [Parent](section230.json) | [Updated](section231.json) |
| --- | ---: | ---: |
| Offset plane collapsed to rulings | 96/432 | 0/432 |
| Nonmonotone path along the hyperbola | 108/432 | 0/432 |
| Through-apex pairs identified as rulings | 72/72 | 72/72 |

The [surface intersection code](../../../../crates/vcad-kernel-booleans/src/ssi.rs) uses a rounding allowance projected onto the plane normal. Scaling the geometric tolerance by the full world position previously classified some 5 mm offsets as zero. Open samples now begin after the excluded angular range to avoid a chord across the two asymptotes. The unbounded sweep alone still misses the example's height interval.

The new axial section computes both ends of the bounded intersection before sampling. With signed transverse coordinate x, absolute plane offset d and axial distance z from the apex, it uses x = d sinh(t) and z = d cosh(t) / tan(half-angle). The chord is parallel to the tangent at its parameter midpoint. Subdivision tests the midpoint distance to the chord line against 0.0001 mm. The [Boolean pipeline](../../../../crates/vcad-kernel-booleans/src/pipeline.rs) handles the two open spans independently. Other orientations and unsupported bounds keep the general path.

All 45 distinct offset and placement checks passed. The other seven angle and order combinations for each gave identical finite point arrays. There were 27 two-branch, nine connected and nine separated sections. The comparison uses all endpoints, 65 samples per OCCT edge against the polyline and a subset of native vertices against OCCT, plus support residuals at every vertex.

| Maximum | Local frame (mm) | All placements (mm) |
| --- | ---: | ---: |
| Endpoint distance | 5.98e-13 | 1.23e-6 |
| Native sample to OCCT | 1.25e-12 | 1.79e-6 |
| OCCT sample to native chords | 9.63e-5 | 9.63e-5 |

The point tolerance was 1e-7 mm or 16 floating-point spacings of the translation, whichever was larger. The chord comparison adds 0.0001 mm. The largest relative length difference was 7.49e-7. The initial length check failed at three placements of one connected section. CadQuery's default returned 241.23560575 mm. OCCT arc length with explicit tolerance 1e-11 and independent quadrature of the section graph both gave 240.87355890 mm. The measurements retain both results. The two higher precision references differed by at most 1.77e-12 mm across this set.

## Differential checks

The [velocity probe](../../../../validation/occt_inner/cone_velocity.rs) evaluates both signs of the cap endpoint for three slopes, three offsets and four directions, including one combined direction. It uses the kernel's constraint rows for the cone, axial plane and cap, the forward solve, reverse row pullbacks and the second-order solve. The analytic comparison differentiates x squared = z squared times tan squared of the half-angle minus the squared offset. Each error is normalized componentwise by the larger of one and the absolute reference.

- [Analytic and three-point comparisons](cone_derivatives231.json) gave maximum scaled errors against the formula of 6.93e-13 for velocity, 2.97e-11 for acceleration and 1.09e-15 for the projected reverse derivative. Fresh OCCT central differences gave 1.51e-7 and 0.00267 for velocity and acceleration.
- [Five-point differences](cone_five231.json) on fresh OCCT intersections with tenfold larger steps reduced these maxima to 3.87e-9 and 1.49e-5. Both sets include two step sizes and raw perturbed endpoints.

These checks cover 72 endpoint and direction combinations at transverse intersections. They exclude tangencies, changes in adaptive sample count and complete Boolean gradients.

## Complete-operation limits

The [tab controls](../../../../validation/occt_inner/cone_tabs.py) still report 36 explicit refusals on the [parent](tabs229.json) and [updated build](tabs231.json) across union, difference and intersection. All [32 tapered handle attempts](join231.json) now reject during Boolean construction, 24 for watertightness and eight for volume disagreement. The existing files were preserved on rejection. Fourteen export controls passed. The [conical face splitter](../../../../crates/vcad-kernel-booleans/src/split.rs) still leaves sampled sections unsplit. These are unresolved modeling failures.

The [post](crest_fixed231.json), [jars](jar231.json), [posed cuts](posed_cut231.json) and [spin tests](spin231.json) passed. [Release regressions](section_regression231.json) include 1,101 passing Rust tests, four ignored, 34 passing CPU Python tests and 27 passing operation checks. [Summary](section_summary231.json) and [PowerShell commands](section_commands231.json) include the extension fingerprints and reproduction steps.
