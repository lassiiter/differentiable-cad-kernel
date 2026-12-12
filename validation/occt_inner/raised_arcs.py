"""Integrate missing circular segments on two orthogonal extrusion axes."""
from pathlib import Path
import json
import sys

import numpy as np
import torch

from models import SCRATCH, environment, serialize
from operations import attempt
from raised import INPUT, program, reference
from raised_fit import OBS, SCALE, KEYS, STARTS, physical, observe, measure, fit


def corrections(v, f, normals, corner, axis):
    """Signed sector minus triangle on each cap, with the cap winding."""
    # Adjacent wall triangles traverse the same edge backwards. Take
    # the reverse of each triangle side in the split normal field.
    i = f.roll(-1, 1).flatten()
    j = f.flatten()
    ni = normals[corner.roll(-1, 1).flatten()]
    nj = normals[corner.flatten()]
    # Select angular steps along constant axial stations. Axial edges
    # have equal normals, and diagonals have different stations.
    keep = ((ni[:, axis].abs() < 1e-8) & (nj[:, axis].abs() < 1e-8)
            & ((v[i, axis]-v[j, axis]).abs() < 1e-8)
            & ((ni-nj).norm(dim=1) > 1e-7))
    i, j, ni, nj = i[keep], j[keep], ni[keep], nj[keep]
    # Interior height rows contribute the same chord from two wall
    # triangles. Retain only edges with one curved incident triangle.
    key = torch.minimum(i, j)*len(v)+torch.maximum(i, j)
    _, inv, count = torch.unique(key, return_inverse=True, return_counts=True)
    assert count.max() <= 2
    rim = count[inv] == 1
    i, j, ni, nj = i[rim], j[rim], ni[rim], nj[rim]
    theta = torch.atan2(torch.linalg.cross(ni, nj)[:, axis], (ni*nj).sum(dim=1))
    chord = (v[i]-v[j]).norm(dim=1)
    radius = chord/(ni-nj).norm(dim=1)
    assert len(i) and theta.abs().amax() < torch.pi/2
    area = .5*radius.square()*(theta-theta.sin())
    return (v[i, axis]+v[j, axis])/2, area, radius*theta.abs()-chord


def circular(model, t, count):
    x = torch.stack(list(physical(t).values()))
    v, f, normals, corner, *_ = model.forward_with_normals(
        x, circle_segments=count, height_segments=2, mesh_dtype=torch.float64)
    # Reuse exactly the same triangles in the chord-only measurement.
    base = measure(lambda *a, **kw: (v, f, None), t, count)
    dy, ay, _ = corrections(v, f.long(), normals, corner.long(), 1)
    dz, az, dl = corrections(v, f.long(), normals, corner.long(), 2)
    top, floor = (dz-v[:, 2].max()).abs() < 1e-7, (dz-base[7]).abs() < 1e-7
    assert (top ^ floor).all()
    diff = torch.zeros_like(base)
    diff[3] = az[top].sum()
    diff[4] = dl[top].sum()
    diff[6] = az[floor].sum()
    diff[8] = ay@dy + az@dz
    return base+diff


def probe(seed, count):
    model = program(physical(seed))
    x = torch.tensor(seed, dtype=torch.float64, requires_grad=True)
    y = circular(model, x, count)
    jac = torch.stack([torch.autograd.grad(value, x, retain_graph=True)[0] for value in y]).numpy()
    scale = np.array(SCALE[:len(seed)])
    def occt(t):
        return observe(reference(physical(t)))
    def native(t):
        return circular(model, torch.tensor(t), count).numpy()
    target = occt(seed)
    value = abs(y.detach().numpy()-target)/scale
    tests = []
    for h in (.0001, .00005):
        for j,e in enumerate(h*np.eye(len(seed))):
            sides = [dict(occt=occt(z), native=native(z)) for z in (seed-e, seed+e)]
            diffs = {k: (sides[1][k]-sides[0][k])/(2*h) for k in sides[0]}
            errors = {k: abs(jac[:, j]-d)/scale for k,d in diffs.items()}
            tests.append(dict(parameter=KEYS[j], step=h, sides=sides, differences=diffs, errors=errors,
                              ok=all(max(q)<1e-5 for q in errors.values())))
    return dict(start=seed, jac=jac, target=target, measured=y.detach().numpy(), error=value, tests=tests,
                ok=max(value)<1e-8 and all(r["ok"] for r in tests))


if __name__ == "__main__":
    out, n, mode = Path(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
    assert mode in ("grad", "fit")
    data = dict(environment=environment(), cases=[], keys=KEYS, observations=OBS, scale=SCALE,
                segments=n, mode=mode)
    for key in ("H01_fit", "I01_fit"):
        withheld = INPUT[key]["dimensions_mm"]
        target = observe(reference(withheld))
        for init in STARTS:
            seed = init[:len(target)]
            if mode == "grad":
                row = attempt(lambda: probe(np.array(seed), n))
            else:
                row = attempt(lambda: fit(seed, target, n, "dcad", SCRATCH/f"{out.stem}.step", circular))
                if "dimensions" in row:
                    errors = {k: abs(v-withheld[k]) for k,v in row["dimensions"].items()}
                    row.update(error_mm=errors, target=target, withheld=withheld)
                    row["ok"] &= max(errors.values())<1e-5
            row.update(key=key, start=seed)
            print(key, row["ok"], row.get("exception","")[:220], max(row.get("error_mm",{}).values(), default=0.),
                  max(row.get("error", [0.])), [q["parameter"] for q in row.get("tests",[]) if not q["ok"]])
            data["cases"].append(row)
            out.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")
    raise SystemExit(int(not all(r["ok"] for r in data["cases"])))
