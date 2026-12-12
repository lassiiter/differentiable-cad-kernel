# Replaying split normals across a change in face order

A 90° sector cut by a cylinder at the moving end exposed two independent correspondence problems. [Vertex replay](clipped_replay.md) restored the correct positions. The split-normal evaluator still indexed the rebuilt face array by the original slot. At +0.0001° this assigned the wrong face to 585 corners.

For clipped sectors the evaluator now intersects the sets of faces incident to each replayed topology vertex of the captured patch. It requires a unique one-to-one assignment. When a small patch shares every sampled boundary vertex with another patch, the other patch's remaining witnesses can force the assignment. If the mapping remains ambiguous the evaluator reports an error.

The [first trial](last_meridian80.json) rejected the 227.5° blind case. The [diagnostic](normal_replay_report81.json) shows two possible owners for one patch and a single owner for its neighbor. Removing each forced owner from the other candidate sets resolves this case. The [Rust tests](../../../../crates/vcad-kernel-diff/tests/replay_normals.rs) check end-plane rotation through 90° and unchanged normals under an outer-radius edit of a reversed blind sector.

## Field and geometry checks

The [six end-plane controls](last_meridian81.json) passed all 84 position and split-normal field stencils and 84 integrated derivative comparisons. All six STEP files returned one valid solid with one shell and passed the sampled boundary checks. Worst relative STEP volume error was 5.20e−16. The largest relative mesh volume error was 6.98e−5 and the largest scaled difference between integrated mesh derivatives and OpenCASCADE differences was 1.40e−4.

The [earlier 21 cases](trim_incident81.json) cover the same seven parameters at three resolutions. They passed all 882 stencils. Each stencil compares fresh and frozen derivatives pointwise and checks three seeded reverse-mode projections per field. The fresh comparisons use reciprocal vertex matches and split-corner groups, with the [half-turn disambiguation](projected_cut.md) based on triangle incidence.

| Maximum absolute discrepancy | Earlier 21 cases | Moving end, six cases |
|---|---:|---:|
| Fresh vs frozen position | 2.28e−9 | 7.13e−10 |
| Fresh vs frozen normal | 2.52e−9 | 7.93e−10 |
| Reverse projection vs either position difference | 6.74e−10 | 6.78e−10 |
| Reverse projection vs either normal difference | 3.89e−10 | 3.44e−10 |

## OpenCASCADE normal directions

The [independent comparison](../../../../validation/occt_inner/occt_trim_normals.py) constructs CadQuery solids for all 27 inputs and evaluates oriented normals with `Face.normalAt` at the native mesh coordinates. It selects candidate surfaces from vertex positions and connectivity before comparing normals. The tolerance is 1e−8 in Euclidean norm.

| Surface identification | Cases passing | Triangles with multiple supports |
|---|---:|---:|
| [All three triangle vertices](occt_trim_normals81.json) | 18/27 | 15,299 |
| [Also require agreement across split-corner components](occt_connected81.json) | 21/27 | 15,153 |
| [Also test triangle interiors for unresolved components](occt_interior81.json) | 27/27 | 14,412 |

The first two procedures include spurious matches. Three vertices along a circular rim can belong to both cap and wall. A rectangle below a blind opening can have all four corners on the extended cutter cylinder. Testing whether a candidate also contains every triangle centroid of a tied component identifies the plane in these cases. If no candidate contains every centroid, retain all candidates. This avoids requiring a curved face to contain the interior of a flat triangle.

The final comparison covered **62,248 split corners** at 192 segments. It checked every remaining tied surface, giving 73,292 comparisons and a maximum normal error of 8.33e−16. This checks directions on analytical supports. It does not establish unique trimmed-face identity where multiple supports coincide. The separate STEP, mesh and boundary tests cover shape validity.

## Reproduction

[PowerShell commands, trial source replacement and base revision](normal_replay_commands81.json) · [Verifier](../../../../validation/occt_inner/normal_replay_report.py) · [Results and binary digests](normal_replay_report81.json). The final CPU run passed the 27-operation matrix, 1,020 Rust tests and 28 Python tests. Four Rust tests were ignored. All finite-difference claims apply to these stable sampling and topology regimes.
