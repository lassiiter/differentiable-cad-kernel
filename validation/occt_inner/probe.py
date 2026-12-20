"""Isolate d Cov(x,z) / d height on straight extrusions at 96 segments."""

import json

import solidgrad
import numpy as np
import torch

from models import OUT, TARGETS, environment, moments, serialize


def program(rounded, bored):
    m = solidgrad.Model()
    w, h, d, r = [m.param(key, 10.) for key in ("width", "height", "depth", "bore_r")]
    sketch = m.sketch()
    if rounded:
        sketch.rounded_rect(0, 0, w, h, 6)
    else:
        sketch.rect(0, 0, w, h)
    if bored:
        sketch.circle_hole(12, 13, r)
    return m.compile(sketch.extrude(d))


def trial(p, x):
    theta = torch.tensor(x, dtype=torch.float64, requires_grad=True)
    v, f, meta = p(theta, circle_segments=96, retain_handle=True)
    rows = []
    for h in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
        def values(delta):
            t = theta.detach().clone()
            t[1] += delta
            vr, fr, _ = p(t, circle_segments=96)
            try:
                frozen = meta.handle.evaluate_frozen_f64_bytes(t.tolist())
                vf = torch.from_numpy(np.frombuffer(frozen, np.float64).copy().reshape(-1, 3))
                value = moments(vf, f)[6].item()
            except solidgrad.SolidGradError as e:
                value = repr(e)
            return [value, moments(vr, fr)[6].item()]

        vp, fp, _ = p(theta, circle_segments=96, probe_h=h)
        try:
            grad = torch.autograd.grad(moments(vp, fp)[6], theta)[0][1].item()
        except solidgrad.SolidGradError as e:
            grad = repr(e)
        plus, minus = values(h), values(-h)
        frozen = None
        if isinstance(plus[0], float) and isinstance(minus[0], float):
            frozen = (plus[0] - minus[0]) / (2 * h)
        rebuilt = (plus[1] - minus[1]) / (2 * h)
        rows.append(dict(h=h, autograd=grad, frozen_fd=frozen, rebuilt_fd=rebuilt,
                         plus=plus, minus=minus))
    return dict(x=x, xz=moments(v, f)[6].item(), analytic_derivative=0., sweep=rows)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    results = []
    for i, x in enumerate(TARGETS["round"]):
        for rounded in (False, True):
            for bored in (False, True):
                row = trial(program(rounded, bored), x)
                row.update(index=i, rounded=rounded, bored=bored)
                results.append(row)
                print(i, rounded, bored, [r["autograd"] for r in row["sweep"]])
    (OUT / "probe.json").write_text(json.dumps(dict(environment=environment(), results=results),
                                             default=serialize, allow_nan=False, indent=2) + "\n",
                                  encoding="utf8")


if __name__ == "__main__":
    main()
