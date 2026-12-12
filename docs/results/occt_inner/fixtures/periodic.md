# Shared rims on imported periodic faces

The cylinder and curved roof with a round opening both lost volume accuracy on refinement at `7ada13f3`. The new wall mesh shares the exact samples used by its neighbours. It connects narrow bands along those trims to straight generators on the surface. On suitable four-sided spline patches with one star-shaped opening, a ring mesh also resolves the roof around the hole.

## What changed in the measurements

The [eight CadQuery and OpenCASCADE fixtures](periodic_sources146.json) include a rational cylinder, a rational elliptical extrusion, short and tall cylinders, and a round cut through a polynomial roof. Three are repeats in a different pose. Each STEP file passed OCCT validity with one solid and imported cleanly as one solid here. The largest difference between adaptive OCCT and analytic volume was 0.00000391 mm³. The [raw runs](periodic149.json) record the requested segment count, actual node counts, per-face diagnostics and derivative checks.

| Absolute mesh volume error in mm³ | 24 | 64 | 128 | 256 |
|---|---:|---:|---:|---:|
| Cylinder before | 0.520409 | 0.200234 | 0.398500 | 0.391661 |
| Cylinder after | 0.122681 | 0.017653 | 0.004757 | 0.001533 |
| Round cut before | 0.044248 | 0.017124 | 0.345086 | 0.544292 |
| Round cut after | 0.021109 | 0.003471 | 0.000895 | 0.000273 |
| Largest after, all eight parts | 0.275761 | 0.039681 | 0.010693 | 0.003446 |

The [quality probe](../../../../validation/occt_inner/mesh_quality.rs) checks all 32 final meshes. Every frozen edge had one incident triangle in each direction. Display meshes had zero boundary and non-manifold edges. All frozen triangles had positive area. No wall or roof triangles reversed against their expected directions. Display and frozen volumes differed by at most 0.0000221 mm³.

After undoing the pose, the probe measures wall deviation along the radial line and vertical error on the roof. The largest vertex errors were 5.43e-8 and 4.47e-8 mm respectively. Edge midpoints and triangle centroids at 256 segments reached 0.001735 mm on the wall and 0.000169 mm on the roof. The elliptical rim still limits the wall result at both 128 and 256. The samples do not bound the whole surface. A zero error on a face marked `other` means that metric was skipped.

## Why geometry checks alone missed the gradient defect

The first wall attempt (`quality146`) omitted extra edge samples on the adjacent cap. It left 192 and 320 open display edges on the round cut at 128 and 256. Sharing samples (`mt147`) closed them, but the 128-segment volume still missed by 0.164171 mm³. Resolving the roof (`mt148`) reduced this to 0.000895 mm³.

At that point the cylinder translation still missed 288 nodes, with a maximum velocity error of 0.438292. On the round cut the analytic translation was right, yet frozen replay lost the 0.47 axial component. Curved spline extrusions now carry the material coordinate along an underdetermined rim. Planar caps use a stable fan when the centre sees every edge. Replay keeps the local cylinder coordinates of the new strips. The [regression](../../../../crates/vcad-kernel-diff/src/seam.rs) exercises the translated rational cylinder and rejects inconsistent paired weights.

The [motion probe](../../../../validation/occt_inner/mesh_motion.rs) ran at 24 and 128 segments. All parts translate at (0.25, -0.36, 0.47) mm per step. The six all-spline parts also scale in world coordinates at (0.04, -0.02, 0.03) per step, seeding each control point. For all 28 motions, both sides of central steps 0.00025 and 0.000125 retained identical triangle indexing on recapture. The maximum recapture distance from frozen replay was 1.02e-13 mm.

| Comparison | Largest absolute difference |
|---|---:|
| Node velocity against prescribed motion | 3.76e-14 |
| Node velocity against frozen central differences | 7.73e-11 |
| Reverse weighted sum against analytic motion | 2.24e-14 |
| Reverse weighted sum against frozen differences | 2.77e-9 |
| First volume derivative against fresh captures | 1.01e-7 |
| First and second volume derivatives against the affine mesh formula | 4.94e-13 and 2.23e-14 |

The mesh formula scales captured volume by the product of the three axis factors. To include discretization error, [42 additional central pairs](periodic_occt149.json) transform each OCCT reference directly, check its validity and integrate the resulting solid. At steps 0.02, 0.01 and 0.005 the worst OCCT differences from analytic derivatives were 3.47e-6 first and 1.37e-8 second. The largest gaps between kernel derivatives and OCCT differences fell from 0.013789 to 0.000535 first and from 0.000111 to 0.00000428 second as resolution increased from 24 to 128. Units are mm³ per step and per step squared.

These are affine motions of imported solids. The probes do not exercise an independently moving hole, a change of trim topology, or native construction of a round cut on the curved roof. The [moving rectangular opening](opening.md) has separate tests. The new paths require compatible sampled boundaries and reject unsuitable geometry. Mesh indices may change from earlier releases.

## Replay and integration

Use the [PowerShell commands](periodic_commands149.json) and [audit script](../../../../validation/occt_inner/periodic_check.py) from the CAD root. For the final meshes alone run `roof138`, `fixtures146`, `link149`, `qc149`, `matrix149`, `mc149`, `mx149`, then `final149`. The historical reconstruction commands modify a disposable baseline copy. The STEP hashes bind measurements within each run. Export headers can change between runs.

The [release audit](periodic_report149.json) reports 1,070 Rust passes, four ignored tests, 28 Python passes and 27 operation checks. The CPU extension in `target/occt_inner/pkg149` has SHA-256 `732bc78a0b7b5dcef8fe971c37ff2eb4cf3445a4a898bba577056627e1ba1cb1`. The [integration audit](integration_report149.json) checks the same binary. The [short tangent edge](stub_native149.json) produced 55 vertices and a maximum gradient error of 3.99e-8. The [post](crest_fixed149.json) and [eight jar variants](jar149.json) passed. The [taper](step_repeat149.json) produced one hash in 32 exports. The [cone](bindings149.json), [loft objective](loft_objective149.json), [loft profiles](loft_points149.json) and [three six-arc fillet controls](six_fields149.json) also passed.
