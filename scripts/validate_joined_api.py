"""Validate all placement subsets against explicit completion and fitted STEP."""

import argparse
from hashlib import sha256
import json
from pathlib import Path
import resource
import tempfile
from time import perf_counter

import cadquery as cq
import numpy as np
from scipy.spatial import cKDTree
import torch

from solidgrad import TrustRegionAdam
from check_bore_study import require
from joined_fields import backward, buffers, xyz
from probe_joined_api import cases, completion, fingerprint, header, program
from validate_joined_bores import geometry
from validate_joined_motion import maximum
from validate_joined_solver import BACKTRACKS, BETAS, BOUNDS, RATIO, STEPS, TOL, points, positions
from validate_joined_stock import reference
from validate_joined_torch import capture, theta


def compare(row, columns, p, q, full, control, x):
    n = row["segments"]
    values = x+row["shift"]
    params = [values[i] for i in columns]
    full_params = theta(row, values)
    mapping = theta(row, list(range(15)))
    a, b, ids, owners = buffers(q)
    c, d, other_ids, other_owners = buffers(control)
    require(np.array_equal(ids, other_ids) and np.array_equal(owners, other_owners)
            and q.attr_triangles_u32_bytes() == control.attr_triangles_u32_bytes()
            and q.signature == control.signature, "incidence")
    gp, gv, fw, rev = backward(p, q, params, n)
    fp, fv, _, _ = backward(full, control, full_params, n)
    errors = []
    for j, column in enumerate(columns):
        k = mapping.index(column)
        small = q.directional_bytes(np.eye(len(params))[j].tolist())
        big = control.directional_bytes(np.eye(len(full_params))[k].tolist())
        dp, dn = [maximum(xyz(m)-xyz(f)) for m, f in zip(small, big, strict=True)]
        errors.append([dp, dn, abs(gp[j]-fp[k]), abs(gv[j]-fv[k])])
    return dict(mesh=fingerprint(q), explicit=fingerprint(control), fields=[maximum(a-c), maximum(b-d)],
                signature=q.signature.as_tuple(), errors=errors, forward_s=fw, reverse_s=rev)


def fit(row, p, q):
    start = p.initial_theta()
    x, shift = row["x"], row["shift"]
    distance, ids = cKDTree(positions(q)).query(points(x, shift))
    require(max(distance) < 1e-7 and len(set(ids)) == len(ids) == 384, "station pairing")
    goal = x.copy()
    goal[2] += .137
    target = torch.from_numpy(points(goal, shift))
    slots = torch.from_numpy(ids)
    bounds = [(v, v) for v in start.tolist()]
    bounds[2] = BOUNDS[2]
    solver = TrustRegionAdam(p, circle_segments=int(row["segments"]), height_segments=1,
                             bounds=bounds, lr=.06, betas=BETAS, max_loss_ratio=RATIO,
                             max_backtracks=BACKTRACKS)

    def loss(v, f, meta):
        require(q.same_mesh_layout(meta.handle), "lost material plan")
        return (v[slots]-target).square().sum(dim=1).mean()

    t = perf_counter()
    result = solver.optimize(start, loss, steps=STEPS, tol=TOL, initial_capture=q)
    elapsed = perf_counter()-t
    best = result.best_capture
    values = result.best_theta.tolist()
    require(all(lo <= v <= hi for v, (lo, hi) in zip(values, bounds, strict=True)), "priors")
    require(q.same_mesh_layout(best) and not result.topology_transitions, "solver state")
    params = x.copy()
    params[2] = values[2]
    residual = maximum(positions(best)[ids]-points(params, shift))
    return best, dict(x=params, error=abs(params[2]-goal[2]), field=residual, loss=result.best_loss,
                      seconds=elapsed, backtracks=result.total_backtracks,
                      history=[s.loss for s in result.history])


def evaluate(row, path):
    n = row["segments"]
    p, columns = program(row)
    start = perf_counter()
    q = p.capture_joined(p.initial_theta(), circle_segments=int(n))
    elapsed = perf_counter()-start
    full = completion(row)
    control = capture(full, full.initial_theta().tolist(), n)
    base = compare(row, columns, p, q, full, control, row["x"])
    best, recovery = fit(row, p, q)
    x = recovery["x"]
    other = control.trial(theta(row, x+row["shift"]))
    edited = compare(row, columns, p, best, full, other, x)
    expected = reference(row["scope"], x, row["shift"])["mm3"]
    path.write_bytes(best.export_step_bytes())
    shape = geometry(cq.importers.importStep(str(path)).val(), dict(row, x=x, expected=expected))
    return dict(columns=columns, capture_s=elapsed, base=base, best=edited, recovery=recovery,
                step=shape, peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def run(output):
    meta = dict(**header(), driver=sha256(Path(__file__).read_bytes()).hexdigest(),
                cadquery=cq.__version__, torch=torch.__version__)
    rows = []
    if output.exists():
        old = json.loads(output.read_bytes())
        rows = old.pop("rows")
        require(old == meta, "different build or driver")
    with tempfile.TemporaryDirectory() as tmp:
        for i, case in enumerate(cases()):
            if i < len(rows):
                require(rows[i]["case"] == case, i)
                continue
            try:
                result = evaluate(case, Path(tmp)/"best.step")
            except Exception as exc:
                result = dict(failure=repr(exc))
            rows.append(dict(case=case, result=result))
            temp = output.with_suffix(".tmp")
            temp.write_text(json.dumps(dict(**meta, rows=rows), separators=(",", ":"), allow_nan=False)+"\n")
            temp.replace(output)
            print(i, result.get("failure", result.get("recovery", {}).get("error")), flush=True)
    require(not any("failure" in z["result"] for z in rows), "failed cases")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    run(args.output)
