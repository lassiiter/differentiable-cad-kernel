# Short tangent edge after the distance changes

The [renderer input](stub_native188.json) with height 35.64152880768148 mm and drop 35.591528807681485 mm returned 55 vertices on CPU. Backward evaluation of their mean squared coordinates succeeded. The largest absolute difference across five derivatives and two fresh central steps was 3.96 × 10⁻⁸, rounded up.

All [12 shoulder controls](short_side188.json) passed, including 120 integral and 120 field probes. They cover six lengths between 0.002 and 0.5 mm with and without a 23° rotation. The [independent OCCT construction](../../../../validation/occt_inner/short_side.py) intersects a cylinder with the shoulder stock. See the [original repair](raised_fix.md) for the support selection change.

Use the [build command](distance_commands185.json) and [replay commands](shoulder_commands188.json) from the CAD root at `e4eba2a1`. The cached photo program has changed since [round 119](integration119.md). Only the first replay needs that external file. Both runs used `target/occt_inner/pkg185`, native SHA-256 `b1e9c445f6eb0c884bf2e212c293d04b6dc4017869344feace76daf545e74143`.
