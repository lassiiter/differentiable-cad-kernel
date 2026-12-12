# Inverse recovery on all 27 operation controls

On `c41956aa`, two imperfect starts per operation gave **54/54 recovered within 0.1%** at a request of 128 circle segments. Extrapolating measurements from requests of 64 and 128 also passed all 54, lowering worst relative parameter error from 0.0764% to 0.0166%. See the [single-resolution histories](operation_fit176.json), [paired histories](operation_fit177.json), [summary](operation_summary177.json) and [PowerShell commands](operation_commands179.json).

## What the solver knows

The [test](../../../../validation/occt_inner/operation_fit.py) uses the [survey programs](../../../../validation/occt_inner/operations.py) and checks their names against every public NodeOp variant. One dimension or angle is unknown, with all other inputs, family and pose fixed except when pose is the unknown. Some operations vary a child dimension. The independent target consists of OCCT volume, center of mass and six independent entries of the covariance matrix. The solver gets these ten values, the program initialized at the starting point and the sampling policy. The reference parameter enters target generation and scoring only.

The optimizer divides residuals by the same fixed scales throughout (10,000 mm³, 10 mm, 100 mm²). Each iteration takes a scalar Gauss–Newton step computed from ten native autograd derivatives. It halves the step until squared residual decreases. The stationarity test is an absolute proposed change below 1e−9 times the greater of one and the current parameter magnitude. All 108 runs met it within six Jacobian evaluations.

The two-resolution estimates combine each measurement and each derivative as (4 × fine − coarse)/3. This cancels a leading quadratic sampling error when the sample spacing halves. The estimator lives in validation code. Both sets of results also check the unmodified 128-request mesh and the reimported STEP against fresh OCCT controls built at the recovered dimensions. These checks test consistency of the recovered geometry. The parameter comparison separately tests recovery of the original design.

At the start and end of every fit the ten derivatives were checked at fresh central steps 1e−4 and 5e−5. The maximum error divided by (1e−7 times the observable scale plus 1e−5 times the absolute numerical derivative) was below 0.00125. The [separate survey](far_regression175.json) checks derivatives against OCCT as well.

## Worst absolute relative parameter error across starts

| Operation | 128 | 64 and 128 |
|---|---:|---:|
| SweepHelix | 7.640e−4 | 1.083e−6 |
| Fillet | 7.152e−4 | 4.867e−7 |
| Torus | 4.078e−4 | 2.060e−7 |
| SweepCircle | 4.078e−4 | 2.052e−7 |
| Sphere | 2.763e−4 | 2.127e−5 |
| Extrude | 2.009e−4 | 1.081e−7 |
| Cylinder | 2.009e−4 | 1.200e−7 |
| Difference | 1.656e−4 | 1.656e−4 |
| Revolve | 1.294e−4 | 7.984e−8 |
| Cone | 1.294e−4 | 7.378e−8 |
| EdgeBlend | 4.542e−5 | 4.542e−5 |

Bounds rounded up. The other 16 controls stayed below 4.09e−10 in both runs. The result covers specific scalar paths through each family. It leaves multiple simultaneous unknowns and topology transitions untested in this matrix.

## When the resolution request does not control the mesh

At the reference dimensions the [sample-count probe](operation_counts177.json) measured 431 vertices for the drilled Difference at requests 64 and 128, then 854 and 1,700 at 256 and 512. All four EdgeBlend meshes had 1,540 vertices and essentially the same volume error of −0.0017742 mm³. The [selective plane fillet](../../../../crates/vcad-kernel-fillet/src/fillet_subset.rs) samples each quarter arc with 128 segments during construction. Equal counts do not imply identical array ordering.

The [128 and 256 pair](operation_fit178.json) reduced worst relative error to 5.13e−9 for Difference and 2.38e−6 for Sphere. The [256 and 512 pair](operation_fit179.json) reached 8.26e−10 and 1.35e−9 respectively. EdgeBlend stayed near 4.54e−5 for both pairs. All twelve follow-ups passed fresh derivative and STEP checks. Mesh comparison in this runner is limited to the 128 request, so it applies to the first six follow-ups only.
