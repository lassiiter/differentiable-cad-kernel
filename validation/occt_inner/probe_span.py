"""Test representable central differences of an extrusion's height."""
import json
from pathlib import Path
import sys

import torch

from arc_blend import CENTERS, program
from models import environment, moments, serialize
from resolution import polygon


def probe(model, height, h):
    k = 128
    _, target = polygon(k, height)
    slope = target[0]/height
    ratio = ((height+h)-(height-h))/(2*h)
    collapsed = height+h == height or height-h == height
    row = dict(height=height, probe_h=h, expected=slope, span_ratio=ratio,
               collapsed=collapsed, prediction_if_nominal=slope*ratio)
    t = torch.tensor([height], dtype=torch.float64, requires_grad=True)
    v, f, _ = model(t, circle_segments=k, probe_h=h, mesh_dtype=torch.float64)
    try:
        g = torch.autograd.grad(moments(v, f)[0], t)[0].item()
        row.update(grad=g, absolute=abs(g-slope), relative=abs(g/slope-1),
                   error_vs_nominal=abs(g-slope*ratio),
                   ok=not collapsed and abs(g-slope) < 1e-7)
    except Exception as exc:
        row.update(exception=repr(exc), ok=collapsed and "representable" in str(exc))
    return row


if __name__ == "__main__":
    m = program(CENTERS, False)
    data = dict(environment=environment(), segments=128, cases=[])
    for height in [18., 32.]:
        for h in [1e-4, 1e-6, 1e-8, 1e-10, 1e-12, 1e-20]:
            row = probe(m, height, h)
            data["cases"].append(row)
            print(height, h, row["ok"], row.get("relative", row.get("exception")), flush=True)
    Path(sys.argv[1]).write_text(json.dumps(data, indent=2, default=serialize, allow_nan=False)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))
