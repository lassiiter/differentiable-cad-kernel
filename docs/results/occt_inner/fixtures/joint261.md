# Multi-wall revolutions under scale and pose

After the [single-wall correction](meridian260.md), five full-turn profiles still had incorrect sampled motion. In the program path the kernel now uses a common angular rate on intact circular walls. Two coaxial supports can constrain their shared latitude even when neither is planar. Annular caps with matching angular grids connect the two rims directly. This removes interior triangulation points that did not track radial or tangential motion. It also changes the vertex count on these caps. The direction marker is absent on raw solids by default.

[Exact PowerShell commands](joint_commands261.json) · [Summary, suite and operation survey](joint_checks261.json) · [Rust motion tests](../../../../crates/solidgrad-core/src/lib.rs)

## Comparisons with OCCT

| Experiment | 08f12c18 | Round 261 |
| --- | ---: | ---: |
| [Tube, cup, step, cylinder to cone, cone to cone](../../../../validation/occt_inner/multi_revolve.py) | [0/5](multi260.json) | [5/5](multi261.json) |
| [Tilt and stretch, also reversed and mirrored](../../../../validation/occt_inner/multi_pose.py) | [0/10](multi_pose260.json) | [10/10](multi_pose261.json) |
| [Noiseless landmark recovery](../../../../validation/occt_inner/multi_fit.py) | [0/10](multi_fit260.json) | [10/10](multi_fit261.json) |

All 15 forward configurations produced valid single-solid STEP reimports and closed meshes on both builds. The maximum sampled two-way gap to OCCT was below 1.86e−14 mm. Mass property derivatives failed on all six configurations with direct wall joins on the baseline and passed on all 15 after the change. Central differences use freshly built OCCT and native shapes at steps of 1e−4 and 5e−5.

The two groups check fields at 64 and 128, then 31 and 64 angular samples. The 360 parameter, resolution and step combinations use 1e−5 and 5e−6 steps. The maximum differences between matched fresh and frozen derivatives were 2.50e−9 for positions and 2.17e−10 for normals. Random reverse projections differed from central differences by at most 2.60e−9 and 8.63e−11 respectively.

The optimizer sees OCCT seam vertices and two imperfect starts per profile. It matches native indices at the start using an OCCT model at that same start, then keeps the correspondence fixed. It assumes known construction, fixed scale, stable OCCT vertex order and noiseless labels. The five reference parameters are used to generate the target and score the result. All trial states and residuals are stored. The baseline final Jacobians had rank four. Round 261 reached rank five and recovered radius, height, yaw, X shift and tilt in 7–10 evaluations. Maximum coordinate error was below 2.31e−14 mm, worst parameter error below 2.28e−13 in the respective units and maximum sampled gap after STEP below 4.10e−13 mm.

## Controls and limits

- [Axial scale](axial_scale261.json), [rigid transforms](tilt261.json), [18 previous fits](scale_fit261.json) and [15 partial turns](sector261.json) passed.
- [Direct sketch frames](../../../../validation/occt_inner/turn_frame.py) expose a separate issue on [260](frame260.json) and [261](frame261.json). At 128 segments the tilted cylinder has 512 unmatched directed edges. The tube, step and cylinder-to-cone profile also fail closure. The cup fails a covariance derivative against OCCT but agrees with fresh mesh differences. These cases are outside the pass counts above.
- This round checks sampled boundaries and local gradients at stable topology. It does not cover all possible profile compositions. Revolve dimension derivatives may use local surface probes.

## Reproduction

Run command strings separately in PowerShell from the CAD root. Use the adjacent Python environment and an empty target/occt_inner/pkg189 directory if needed for Cargo. Use the parent 08f12c18 for the 260 build with the new scripts available. The multi-wall baseline and both direct frame probes return 1 after saving discrepancies. Use the revision adding this report for 261. The CPU extension SHA-256 is `b294a70aaf4f47f62c37ec4bf50ac7a78484654eece276ec2efac0bed838f92b`.

The workspace passed 1,114 tests with four ignored. I ran the ignored external STEP test separately with [six OCCT references](voidref261.json) and it passed. The 34 selected Python tests and 27 operation survey rows passed.
