"""Check both ordered mesh rims and measure chord error between trim stations."""

import argparse
from collections import Counter
import json
import math
from pathlib import Path

import numpy as np
import torch

from validate_oblique_motion import configurations, header, model, undo_turn


def rings(x, vertices, triangles):
    big, r, offset, z, _, pose, tx, tilt = x
    a, b, h = vertices.T
    c, s = math.cos(math.radians(pose)), math.sin(math.radians(pose))
    ct, st = math.cos(math.radians(tilt)), math.sin(math.radians(tilt))
    u, y, l = a-tx, c*b+s*h, c*h-s*b-z
    w = l*ct-u*st
    edges = Counter(tuple(sorted((i, j))) for tri in triangles
                    for i, j in zip(tri, np.roll(tri, -1)))
    rows = []
    for sign in (-1, 1):
        # Interior heights select the whole rim independently of
        # distance to either support on these ungraded, one-row cases.
        ids, = np.where((u*sign > 0.) & (np.abs(l+z-8.) < 7.999999))
        phase = np.arctan2(y[ids]-offset, w[ids])
        ids = ids[np.argsort(phase)]
        theta = np.sort(phase)
        step = np.diff(np.append(theta, theta[0]+math.tau))
        following = np.roll(ids, -1)
        uses = [edges[tuple(sorted((i, j)))] for i, j in zip(ids, following)]
        first = np.column_stack((u[ids], y[ids], l[ids]))
        last = np.roll(first, -1, axis=0)
        # The middle of a circle chord attains the largest inward
        # deviation after projection normal to either cylinder axis.
        mx, my, mz = ((first+last)*.5).T
        # Independently evaluate the analytic branch at the middle
        # of the tool's angular interval, not at interpolated height.
        phi = theta+step*.5
        ey = offset+r*np.sin(phi)
        ex = sign*np.sqrt(big*big-ey*ey)
        ez = (r*np.cos(phi)+ex*st)/ct
        rows.append(dict(sign=sign, count=len(ids), shared=all(n == 2 for n in uses),
                         turns=float(step.sum()/math.tau), min_step=float(step.min()),
                         max_step=float(step.max()),
                         stock=float(np.abs(np.hypot(u[ids], y[ids])-big).max()),
                         drill=float(np.abs(np.hypot(y[ids]-offset, w[ids])-r).max()),
                         stock_sag=float(np.abs(np.hypot(mx, my)-big).max()),
                         drill_sag=float(np.abs(np.hypot(my-offset, mz*ct-mx*st)-r).max()),
                         midpoint=float(np.linalg.norm(np.column_stack((ex-mx, ey-my, ez-mz)), axis=1).max())))
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for reserved, confirm in ((False, False), (True, False), (False, True)):
        for i, (x, sign) in enumerate(configurations(reserved, confirm=confirm)):
            p = model(x, sign, confirm=confirm)
            t = p.initial_theta(dtype=torch.float64)
            for n in (24, 48):
                record = dict(confirm=confirm, reserved=reserved, id=i, x=x, sign=sign, segments=n)
                try:
                    v, f, *_ = p.forward_with_normals(
                        t, circle_segments=n, height_segments=1, mesh_dtype=t.dtype, retain_handle=True)
                    if confirm:
                        v = undo_turn(v)
                    record["rings"] = rings(x, v.detach().numpy(), f.numpy())
                except Exception as exc:
                    record["error"] = repr(exc)[:500]
                data["rows"].append(record)
    args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
