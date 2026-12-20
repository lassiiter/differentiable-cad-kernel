"""Compare azimuth slopes at one, two and four stock rows on a development sweep."""

import argparse
import json
import math
from pathlib import Path

import torch

from probe_crossing_motion import analytical, header, measure, model, valid, volume
from probe_drill_crossings import reference


def fixtures():
    for angle in range(60, 121):
        for d in (.24, 1., 2.26):
            yield dict(angle=float(angle), distance=d, radii=[1.25, 1.], spins=[19., 19.], order=[0, 1])


def compare(row):
    angle, d = row["angle"], row["distance"]
    target = reference(d, angle=angle)
    rate = row["target"] = -math.radians(target["overlap"])/math.tan(math.radians(angle))
    p = model(row)
    t = p.initial_theta(dtype=torch.float64)
    for count in (1, 2, 4):
        q = row[str(count)] = {}
        try:
            v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=48, height_segments=count,
                                                        mesh_dtype=t.dtype, retain_handle=True)
            mesh = q["mesh"] = measure(v.detach(), f, n.detach(), a)
            q["seeding"] = meta.handle.analytical_seeding_stats()
            q["valid"] = valid(mesh) and analytical(q["seeding"])
            q["volume_error"] = abs(mesh["signed_mm3"]/target["volume"]-1.)
            grad, = torch.autograd.grad(volume(v, f), t)
            q["rate"] = float(grad[-1])
            q["error"] = abs(q["rate"]-rate)
        except Exception as exc:
            q["exception"] = repr(exc)[:300]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for item in fixtures():
        compare(item)
        data["rows"].append(item)
        print(item["angle"], item["distance"], *(item[k].get("error") for k in ("1", "2", "4")), flush=True)
        args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
