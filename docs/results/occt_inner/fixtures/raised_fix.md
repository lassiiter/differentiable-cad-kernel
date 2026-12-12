# Trimmed sketch gradients and dense planar caps

These are CPU tests of the [short upright and twelve boss arrays](raised.md) on build 113. See the [checked summary](raised_report113.json) and [replay commands](raised_commands113.json). The Python 3.12 extension SHA-256 is `d5d19e9bae441d41c85d2d027e4d641506247a5a5910fdfa82aa2e7dc1db2985`.

## Shoulder ending 0.05 mm above the base

The extra constraint on the base corner came from the continuation of a cylindrical wall beyond its trimmed arc. A chord test now excludes points beyond the trim during the search for additional incidences. It applies only when a single marked wall has two intact matching rails on the cylinder and all intermediate stations lie on the same side of the chord. Topological incidences and the solver's residual tolerance are unchanged.

The [original program](stub_native113.json) produces 55 vertices. Backward for the mean squared coordinates gives (6.048743, 3.988366, 12.083584, −1.307898, −4.006603) in width, depth, height, inset and drop order. Maximum absolute difference from fresh central differences was 3.99e−8. All twelve [rotated and unrotated controls](short_side113.json) passed, including 120 derivative probes. The worst sampled boundary distance was 2.59e−14 mm. The maximum scaled derivative error was 3.04e−8 against fresh meshes and 0.001126 against OCCT.

## Hollow bosses on shoulders and bridges

The first candidate added a separate repair pass for collinear bridges remaining after the flip budget. Its [72 meshes](raised_density112.json) had positive triangle areas. Build 113 also processes the initial interior edges before revisiting neighbors for caps with several holes. This keeps a dense ring from using up the budget before another ring gets a turn.

| Test | Build 110 | Build 113 |
| --- | ---: | ---: |
| Nonpositive triangles, float64 | 12 | 0 |
| Nonpositive triangles, float32 | 16 | 0 |
| Meshes with any failure in either precision | 10 of 72 | 0 of 72 |
| Failed derivative probes at 192 segments | 2 of 240 | 0 of 240 |

The [before](raised_quality110.json) and [after](raised_quality113.json) tests check each triangle against each of its three corner normals, covering 1,668,816 triangles per precision per build. All [16 original radius edits](raised_move113.json) retained orientation. The [192-segment derivatives](raised_grad113.json) include central differences on fresh and frozen meshes, OCCT and the continuous formula. The maximum scaled discrepancy against frozen differences fell from 1.31e−4 to 1.90e−8.

The [96-segment field checks on 110](raised_fields110.json) already passed 240 probes. For an independent test on 113, a [NumPy model](../../../../validation/occt_inner/raised_motion.py) reads integer subdivision counts and constructs the expected positions and normal slots. It matches 59,202 vertices and 98,910 slots across twelve parts. Against complex-step derivatives, the [120 probes](raised_motion113.json) gave maximum projected differences of 1.80e−9 for positions and 7.83e−12 for normals.

All twelve [renderer STEP files](raised_native113.json) matched the hashes of the [OCCT-verified exports](raised_before110.json). The [mesh study](raised_density113.json) found zero directed edge errors. The largest discrepancy from the polygon integrals was 1.61e−10 over volume, centroid and covariance in their respective units. Resolution still matters. All twelve parts met the continuous OCCT limits at 384 and 512 segments. At 128 segments six bridges exceeded the 0.05 mm² covariance threshold, with a maximum of 0.15394 mm².

## Remaining failure

The [annular cap study](annulus.md) extends this test to all parts and resolutions.

A [wider edit check](raised_trust113.json) selected the resolution with the thinnest triangles for each of four fitted parts. Of 16 edits, two inverted two triangles each on the top annulus of H01 at 384 segments. Decreasing the post radius by 0.0009 mm or increasing the bore radius by that amount triggered it. The cap has just one hole. The nominal mesh passes at both precisions. A local derivative check alone does not guarantee orientation over the full edit interval.

## Reproduction

Run the named PowerShell commands from the repository root. Build 113 uses this commit. The command file includes the intermediate source changes and identifies the baseline for [build 110](raised_commands110.json). The native renderer invocations use local cached inputs. The standalone [boss](../../../../validation/occt_inner/raised.py) and [short side](../../../../validation/occt_inner/short_side.py) tests use saved dimensions. The summary verifies the binary hashes, native regressions, 27-operation survey and 54 control records across eight suites.
