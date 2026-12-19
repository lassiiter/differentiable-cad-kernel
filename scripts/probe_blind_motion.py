"""Compare perpendicular blind drill speeds to a fixed-angle rim and planar floor."""

import argparse
import json
import math
from pathlib import Path

import torch

from probe_blind_drill import build, cases, header, quality, target, valid
from probe_cross_drill_motion import vectors


def motion(row):
    y, sign, floor = row["y"], row["sign"], row["floor"]
    p = build(0., y, sign, floor)
    t = p.initial_theta(dtype=torch.float64)

    def sample(u):
        return p.forward_with_normals(u, circle_segments=48, height_segments=1,
                                      mesh_dtype=t.dtype, retain_handle=True)

    v, f, m, a, _, meta = sample(t)
    row["mesh"] = quality(v.detach(), f, m.detach(), a)
    handle = meta.handle
    row["seeding"] = handle.analytical_seeding_stats()
    x, b, h = v.detach().T
    h = h-8.
    on_tool = (torch.hypot(b-y, h)-1.5).abs() < 1e-8
    rim = on_tool & ((torch.hypot(x, b)-5.).abs() < 1e-8) & (sign*x < 0.)
    cap = on_tool & ((x-sign*floor).abs() < 1e-8)
    row["counts"] = [int(mask.sum()) for mask in (rim, cap)]
    row["probes"] = []
    for i, name in enumerate(("radius", "floor", "tilt")):
        velocity = vectors(handle.forward_velocities_bytes(i))
        # Along the stock rim x²+b²=R². The disk at the tool
        # end rotates with angular velocity -Y per radian.
        dr, dl, da = (float(i == k) for k in range(3))
        db = dr*(b-y)/1.5
        dx = torch.where(rim, -b*db/x, sign*dl-h*math.radians(da))
        dh = dr*h/1.5+x*math.radians(da)
        expected = torch.stack((dx, db, dh), dim=1)
        q = dict(name=name, differences=[])
        row["probes"].append(q)
        for key, mask in (("rim", rim), ("floor", cap)):
            if mask.any():
                q[key] = float((velocity[mask]-expected[mask]).abs().max())
        for hstep in (5e-6, 1e-6):
            check = dict(step=hstep, ends=[])
            q["differences"].append(check)
            samples = []
            for side in (1, -1):
                u = t.detach().clone()
                u[i] += side*hstep
                e = dict(side=side)
                check["ends"].append(e)
                try:
                    w, g, n, attr, _, fresh = sample(u)
                    mesh = quality(w, g, n, attr)
                    e.update(signature=meta.signature == fresh.signature,
                             layout=handle.same_mesh_layout(fresh.handle),
                             mesh=valid(mesh), signed_mm3=mesh["signed_mm3"])
                    if name == "tilt":
                        ref = target(float(u[i]), y, floor)
                        e["volume_rel"] = abs(mesh["signed_mm3"]/ref["volume"]-1.)
                    frozen = vectors(handle.evaluate_frozen_f64_bytes(u.tolist()))
                    if e["layout"]:
                        e["replay"] = float((w-frozen).abs().max())
                        samples.append((w, frozen))
                except Exception as exc:
                    e["error"] = repr(exc)[:300]
            if len(samples) == 2:
                for j, k in enumerate(("fresh", "frozen")):
                    dv = (samples[0][j]-samples[1][j])/(2*hstep)
                    errors = (velocity-dv).abs().amax(dim=1)
                    index = int(errors.argmax())
                    check[k] = float(errors[index])
                    if j == 0:
                        check["worst"] = dict(index=index, xyz=v[index].tolist(),
                                              native=velocity[index].tolist(), fresh=dv[index].tolist(),
                                              above_1em5=int((errors > 1e-5).sum()))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for row in cases():
        if row["tilt"] != 0.:
            continue
        try:
            motion(row)
        except Exception as exc:
            row["error"] = repr(exc)[:300]
        data["rows"].append(row)
        args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
        print(row["y"], row["floor"], row["sign"], row.get("counts"), row.get("error", ""),
              [(q.get("rim"), q.get("floor")) for q in row.get("probes", [])], flush=True)
