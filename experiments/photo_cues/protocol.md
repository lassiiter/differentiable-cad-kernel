# Decision rule before scan access

Test all nine named calibrated view-00 packets and one fixed, hand-chosen program each.
Compare the landmark seed, an outline-only fit and six additions to that fit.
DSINE, Depth Anything V2 Small, or both use either the 320 crop or a tighter crop
from the original JPEG. Keep the same mask, camera, dimensions, pose initialization,
regularization and 36 Adam proposals. No program selection or per-part cue choices.
Record all accepted best-so-far changes and all failed proposals. Freeze before scoring.

For every scan, take the first intersection on each input ray more than four
pixels inside its rendered silhouette. Average absolute optical-depth errors in
mm after subtracting the median signed offset on jointly hit interior pixels.
This removes uniform range bias so that within-outline shape drives the score.
Charge 50 mm for a missed interior ray. Also report uncentered error and coverage.
Measure recess depth separately on bowl, mug and plate as the absolute error
of the height difference between the 95th percentile and the central floor of
the visible surface in world Z. Use a fixed center patch inside the scan mask
(center of its bounding box, radius 8% of its smaller extent), and report
both values. This is a visible relief proxy subject to scan holes and occlusion.
Measure bidirectional 3D surface error against the full registered TSDF in mm
with 20,000 area samples per side and no alignment.

Recommend a single fixed variant for further testing only if, against outline,
it lowers mean centered error by at least 5%, improves at least 6/9 objects
and 2/3 recess errors, and does not raise mean full-surface error. Otherwise
discard for integration. Show the landmark seed separately. These are
development comparisons with six related variants, not a confirmation set.
