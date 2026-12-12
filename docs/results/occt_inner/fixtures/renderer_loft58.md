# Renderer loft replay on c0a08ed5

The [STEP ordering build](step_repeat.md) also passes the original five-profile elliptical shoulder probe. The CPU extension used for all three replays has SHA-256 `f5d3389dddbc60bba676933490c06fb84d3a1e43a16f7b10f967be99d9b62748`. [Exact commands](loft_commands58.json) include an independent check of the raw results and the source hash of the renderer probe.

At height 200 mm, radius 48 mm and depth ratio 0.6, both the [renderer probe](loft_probe58.json) and the [standalone CAD reproducer](loft58.json) complete backward in both precisions. The maximum relative discrepancy compares each gradient component against freshly rebuilt float64 differences at [0.001, 0.001, 0.00001].

| Vertices per profile | Mesh vertices | Triangles | Float32 | Float64 |
|---|---:|---:|---:|---:|
| 16 | 10,080 | 20,156 | 2.25e−9 or less | 6.81e−10 or less |
| 32 | 20,160 | 40,316 | 2.24e−9 or less | 3.96e−10 or less |

The sum of squared positions depends on mesh density. For comparison with the original 160-vertex result, the [landmark check](landmark58.json) evaluates the five authored rings separately. The 32-point gradients are [27018.23999131, 7190.17574024, 125915.62751949] against analytic [27018.24, 7190.175744, 125915.62752]. Both sample counts also pass the volume, frozen and fresh differences, and STEP checks in the [ruled loft protocol](../ruled/README.md).
