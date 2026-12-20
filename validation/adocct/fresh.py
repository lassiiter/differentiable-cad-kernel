"""Independent central differences on fixed cases, for diagnosis only."""

import json

import numpy as np
import torch
from solidgrad.sim import mass_properties

from bench import Driver, cases, program, scaled


def selected(c):
    if c["family"] == "wall":
        return abs(c["gap"]) >= 1e-4
    if c["family"] == "inertia":
        return c["id"] in [f"inertia-confirmation-{i}" for i in range(4)]
    return int(c["id"].split("-")[-1]) in (
        [0, 5, 10, 15] if c["family"] == "original" else range(4)
    )


def check(c, driver):
    t = np.array(c["theta"])
    clip = c["family"] == "posed135"
    wall = c["family"] == "wall"
    inertia = c["family"] == "inertia"
    p, t0 = program(c)

    def dc(u):
        v = t0.new_tensor(u)
        if inertia:
            pts, faces, _ = p(v, circle_segments=128, mesh_dtype=v.dtype)
            m = mass_properties(pts, faces)["inertia"]
            return np.array(
                [
                    m[i, k].item()
                    for i, k in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]
                ]
            )
        y = p.capture(v, circle_segments=48, retain_for_grad=False).plate_moments()
        return np.array(y[:1] if wall else y)

    def ad(u):
        y = driver.call(c, 4 if inertia else 0, u)["values"]
        return np.array(y[:1] if wall else y)

    steps = [
        1e-4
        if j in ((3, 6) if clip else (2, 4))
        else (1e-6 if wall else 1e-5 * c["spec"].get("scale", 1.0))
        for j in range(len(t))
    ]
    row = {"id": c["id"], "steps": steps}
    for k, f in (("dcad128" if inertia else "dcad", dc), ("adocct", ad)):
        try:
            j = np.stack(
                [
                    (f(t + delta) - f(t - delta)) / (2 * h)
                    for h, delta in zip(steps, np.diag(steps), strict=True)
                ]
            ).T
            row[k] = {"jac": j.tolist(), "scaled_vs_exact": float(scaled(j, c["jac"]))}
        except Exception as e:
            row[k] = {"error": repr(e)[:260]}
    return row


if __name__ == "__main__":
    worker = Driver()
    with torch.no_grad():
        for case in cases():
            if selected(case):
                print(json.dumps(check(case, worker), allow_nan=False), flush=True)
    worker.close()
