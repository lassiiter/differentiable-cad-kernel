"""Translation must move every sample, even the centers of planar fan caps."""
import json
from pathlib import Path
import sys

import solidgrad
import numpy as np
import torch

from models import environment, serialize


def test(kind, segments):
    m = solidgrad.Model()
    shift = m.param("shift", 1.125)
    base = m.cone(3., 5., 10.) if kind == "cone" else m.cylinder(3., 10.)
    p = m.compile(base.rotate(12., -21., 4.).translate(shift, .3, -.7))
    x = torch.tensor([1.125], dtype=torch.float64, requires_grad=True)
    v, _, meta = p(x, circle_segments=segments, height_segments=3, retain_handle=True)
    mean = torch.autograd.grad(v[:, 0].mean(), x)[0].item()
    rows = []
    for mode in ("fresh", "frozen"):
        def evaluate(t):
            if mode == "fresh":
                return p(t, circle_segments=segments, height_segments=3)[0].numpy()
            return np.frombuffer(meta.handle.evaluate_frozen_f64_bytes(t.tolist()), np.float64).reshape(-1, 3)
        for h in (5e-6, 1e-6):
            fd = (evaluate(x.detach()+h)-evaluate(x.detach()-h))/(2*h)
            error = np.linalg.norm(fd-[1., 0., 0.], axis=1)
            rows.append(dict(mode=mode, h=h, max_error=error.max(), mean=fd[:, 0].mean(),
                             failures=np.where(error > 1e-7)[0], ok=bool(error.max() < 1e-7)))
    return dict(kind=kind, segments=segments, vertices=len(v), mean_dx=mean, expected=1.,
                rows=rows, ok=bool(abs(mean-1) < 1e-10 and all(r["ok"] for r in rows)))


if __name__ == "__main__":
    data = dict(environment=environment(), cases=[test(k, s) for k in ("cone", "cylinder")
                                                   for s in (17, 32)])
    Path(sys.argv[1]).write_text(json.dumps(data, default=serialize, indent=2,
                                           allow_nan=False)+"\n", encoding="utf8")
    for row in data["cases"]:
        print(row["kind"], row["segments"], row["mean_dx"], [r["max_error"] for r in row["rows"]])
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))
