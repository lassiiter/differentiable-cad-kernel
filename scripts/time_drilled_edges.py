"""Time the same two drilled-plate requests and retain the old approximation error."""
import argparse
import json
from pathlib import Path
import random
import sys
import resource
from statistics import median
from time import perf_counter_ns

import torch

from probe_bore_rims import header, model, outside, volume


def sample(p):
    t = p.initial_theta(dtype=torch.float64)
    start = perf_counter_ns()
    v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    end_capture = perf_counter_ns()
    loss = volume(v, f)
    rates, = torch.autograd.grad(loss, t)
    end_gradient = perf_counter_ns()
    data = meta.handle.export_step_bytes()
    end_export = perf_counter_ns()
    return dict(capture=(end_capture-start)*1e-6, gradient=(end_gradient-end_capture)*1e-6,
                step=(end_export-end_gradient)*1e-6, total=(end_export-start)*1e-6,
                vertices=len(v), faces=len(f), step_bytes=len(data), volume=loss.item(),
                rates=rates.tolist(), seeding=meta.handle.analytical_seeding_stats())


def bars():
    """Repeat the synthesis timing case in tests/test_gradcheck.py without concurrent studies."""
    sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"tests"))
    from test_gradcheck import dc, mesh_objective
    m4 = dc.Model()
    bx = m4.param("bx", 4.0)
    sp = m4.param("sp", 7.0)
    ang = m4.param("ang_deg", 27.0)
    ax_tilt = m4.param("ax_tilt", 0.35)
    piv_x = m4.param("piv_x", 2.5)
    yaw = m4.param("yaw_deg", 19.0)
    bars = (
        m4.cube(bx, 3.0, 2.0)
        .linear_pattern((1.0, 0.0, 0.0), 3, sp)
        .rotate_axis((dc.sin(ax_tilt), 0.2, dc.cos(ax_tilt)), ang, origin=(piv_x, 1.5, 1.0))
        .rotate_zyx(yaw, 8.0, -5.0)
    )
    p4 = m4.compile(bars)
    th4 = p4.initial_theta(dtype=torch.float64, requires_grad=True)
    v4, f4, meta4 = p4(th4, circle_segments=12, height_segments=1, retain_handle=True)
    loss4 = mesh_objective(v4, f4)
    loss4.backward()
    return meta4.backward_timing_ms["synthesis_ms"]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--chain", action="store_true")
    args = parser.parse_args()
    cases = [s for s in outside() if s["rounded"] == args.chain]
    programs = [model(s) for s in cases]
    rng = random.Random(86382)
    data = dict(**header(), rows=[dict(spec=s, first=sample(p), repeats=[])
                                  for s, p in zip(cases, programs, strict=True)])
    for _ in range(12):
        for i in rng.sample(range(2), 2):
            data["rows"][i]["repeats"].append(sample(programs[i]))
    data["bars_ms"] = [bars() for _ in range(100)]
    print("bars", median(data["bars_ms"]), max(data["bars_ms"]))
    data["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
    for row in data["rows"]:
        print(row["spec"]["treatment"], {k: median(r[k] for r in row["repeats"]) for k in
              ("capture", "gradient", "step", "total", "step_bytes", "vertices", "faces")})
