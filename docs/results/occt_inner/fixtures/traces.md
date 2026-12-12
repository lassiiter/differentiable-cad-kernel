# Separating placement errors from STEP trim errors

The 54 extreme poses from the [compound rotation study](compound.md) were checked twice, on direct exports and on files read and rewritten by the native kernel. They contain 84 classification probes each. The [local translation control](traces212.json) subtracts only the recorded translation from serialized 3D coordinates with decimal arithmetic before OCCT reads the file. It preserves 2D coordinates, rotations and all topology. This is a diagnostic on these flat one-solid files.

| Measurement | World direct | Local direct | World rewritten | Local rewritten |
|---|---:|---:|---:|---:|
| Wrong labels | 174 | 0 | 189 | 0 |
| Largest relative volume error, rounded up | 0.000561 | 1.21e−7 | 0.001909 | 1.16e−7 |
| Largest imported edge tolerance, mm, rounded up | 0.002947 | 1.24e−6 | 0.004019 | 1.41e−6 |

All 216 imports were valid and positive. [Independent OCCT solids](control213.json) at the same 90 poses including the 36 less extreme controls were also measured without any STEP conversion. Rotated local solids were all valid and correctly classified. Both translating coordinates and applying a location produced 53 invalid solids and 3,664 wrong labels per method. Location gave much better volume accuracy, with maximum relative error below 5.01e−9. OCCT itself is sensitive to these placements. This does not establish that all errors in the STEP path are external.

## Alternatives tested and discarded

The [scratch experiments](../../../../validation/occt_inner/rim_traces.py) leave production geometry untouched. The [first probe](traces212.json) assumed diametrically opposed rim splits and rejected nine tubes per stage. The [second probe](traces214.json) measures their angles. Supplying only a planar circle left the same volume maxima and label counts. A horizontal wall trace increased total wrong labels to 198 direct and 194 rewritten. Pairing the two did not improve them. See the [2D curve and tolerance checks](trim_diag215.json) for the high-error rims. These experimental traces test importer behavior and do not establish consistent parameter directions on opposite supports.

[Axis and origin substitutions](traces216.json) and higher declared uncertainty also failed to resolve the errors. Matching nearby cap origins and raising uncertainty each introduced negative direct volumes. The [summary](traces_summary216.json) counts invalid solids, orientation, classifications and maximum errors separately. Zero edge tolerance entries for independent solids indicate an unmeasured field.

A [separate writer trial](precision_summary217.json) used 17 significant digits for 3D points at or beyond 10⁸ mm and their full-precision seam projections. The 90 [direct](compound_direct217.json) and [rewritten](compound_repeat217.json) controls gained one and two negative volumes respectively. On the 144 [tilted originals](tilt_direct217.json) and [rewrites](tilt_repeat217.json), two imports per stage became invalid. The patch was removed. The [commands and experimental patch](traces_commands217.json) preserve the trials. The world-coordinate issue remains open.
