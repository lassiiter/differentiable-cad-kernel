# Repeatable STEP for revolved seams

**The hollow taper produced one byte sequence in 96 exports across three processes.** The fix visits the directed half-edges in construction order when creating edges of a revolved sketch. Iterating the hash map directly had let the random seed select both the order and representative direction of seam edges. The [exact commands](repeat_commands58.json) and [checked summary](repeat_summary58.json) include pinned binaries, independent geometry checks and the broader CPU regression results.

| Package | Fresh processes | Exports | Distinct SHA-256 values |
|---|---:|---:|---:|
| [Reported 6097cc97](step_repeat5.json) | 1 | 32 | 8 |
| [Parent f5280d4f](step_repeat57.json) | 1 | 32 | 8 |
| This revision, runs [1](step_repeat58.json), [2](step_repeat58a.json), [3](step_repeat58b.json) | 3 | 96 | 1 |

The reported binary matched SHA-256 `51a2a057ee1934145657af1fa9751dbbd33bd39f19c7210c4b14e91e9c6d9fc9`. The corrected Windows extension in `target/occt_inner/pkg58` has SHA-256 `f5d3389dddbc60bba676933490c06fb84d3a1e43a16f7b10f967be99d9b62748`. The fixed STEP digest `f278d586417f7a70f089bb0d634d9b7cd699a4c4b7ebebbcf942d416f2ee6bcd` was already one of the old variants. These observations apply to the tested builds and inputs. Cross-platform and cross-version byte stability remain unverified.

The self-contained reproducer uses the five original parameters and bounds. The reports include each digest in export order and line diffs for new variants. Each distinct byte sequence per process imported as one valid solid with one shell. Compared with the independent CadQuery revolution, the measured OCCT symmetric difference volume was zero, relative volume error below 2.56e−15 and maximum two-way sampled boundary distance below 2.26e−14 mm.

## Additional profiles and a separate accuracy defect

The [parent](step_profiles57.json) and [fixed](step_profiles58.json) runs export a tube, frustum, stepped shoulder and cup eight times each at three angles. Each of the twelve combinations now has one digest. The first export of each combination imported as a valid solid on both versions. All four complete turns pass the OCCT property gates. **Eight partial turns still fail geometric accuracy on both versions.** These scripts retain nonzero status.

| Angle | Angular intervals | Relative volume deficit |
|---|---:|---:|
| 90° | 8 | 0.641315% |
| 227.5° | 21 | 0.594773% |

The partial sweep constructs planar facets. For interval angle δ in radians, the circular sector area is replaced by a triangle of area fraction sin(δ)/δ. The observed absolute relative volume errors match 1 − sin(δ)/δ within 1e−12. Stable bytes do not imply exact curved surfaces.

## Derivative and regression checks

* [Three hollow tapers](taper_motion58.json) compare five parameters against the signed volume and axial moments of two frusta, OCCT cone subtraction, and frozen and rebuilt differences. At 192 segments all 30 probes passed. Maximum scaled error was below 0.000179 against OCCT and below 5.39e−8 against native differences.
* The [cone and cylinder](rulings58.json) and [revolved frustum](revolved58.json) checks passed 21 cases. For radii 32 and 33, height 97 and 194 vertices, the mean radius derivative was [0.49484536082459, 0.49484536082489, −1.5e−15]. The expected values are [96/194, 96/194, 0]. The [dense volume and normal checks](dense_fd58.json) also passed all nine cases.
* The focused revolve suite passed 15 tests. The full release suite passed 1,009 with four ignored, the Python selection passed 28, and the 27-operation survey passed. These are finite regression sets.
