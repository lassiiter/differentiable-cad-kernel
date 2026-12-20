"""Fit independent rim targets with a fixed SolidGrad material plan on CPU."""

import argparse
import json
import os
import random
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
from probe_joined_solver import header, inputs
from validate_drilled_rounds import matrix
from validate_joined_bores import geometry
from validate_joined_motion import K, sample
from validate_joined_stock import reference, RES
from validate_joined_torch import capture, part, theta

# Physical parameter index -> offset. Inactive parameters have equal bounds.
MODES = {
    "height": ({2: .137}, .06),
    "radius": ({4: .023}, .01),
    "yaw": ({8: 1.37}, .6),
    "coupled": ({2: .137, 4: .023, 8: .237}, .03),
    "vary": ({}, .03),
    "second": ({2: .137, 9: .023, 8: .237}, .03),
}
BOUNDS = {2: (7.5, 8.5), 4: (.96, 1.08), 9: (.96, 1.08), 8: (-2., 2.)}
TOL = 1e-9
STEPS = 200
BETAS = (0., .95)
RATIO = 1.25
BACKTRACKS = 6


def points(x, shift):
    # Remove the duplicate endpoint from each exposed arc.
    xy = np.delete(sample(np.array(x))[:, :3], (K-1, 2*K-1), axis=0)
    local = np.vstack((xy, xy+[0., 0., x[2]]))
    return local @ matrix([*x[:4], *x[7:9]]).T+shift


def plan(row, mode):
    offsets, lr = MODES[mode]
    if mode == "vary":
        offsets = dict(zip((2, 4, 8), row["delta"], strict=True))
    start = row["x"]
    goal = [v+offsets.get(i, 0.) for i, v in enumerate(start)]
    bounds = [BOUNDS[i] if i in offsets else (v, v) for i, v in enumerate(start)]
    return goal, theta(row, bounds), lr


def physical(row, x):
    values = x.tolist()
    if row["scope"] == "plain":
        values.insert(3, row["x"][3])
    return values


def positions(q):
    return np.frombuffer(q.vertices_f64_bytes(), dtype="<f8").reshape(-1, 3)


def fit(row, mode, n, root):
    base, shift, scope = row["x"], row["shift"], row["scope"]
    p = part(scope, base, shift)
    start = perf_counter()
    q = capture(p, theta(row, base), n)
    build = perf_counter()-start
    result, stats = solve(row, mode, n, p, q)
    best = stats["best"]
    x = best["x"]
    expected = reference(scope, x, shift)["mm3"]
    path = root/"best.step"
    path.write_bytes(result.best_capture.export_step_bytes())
    shape = geometry(cq.importers.importStep(str(path)).val(), dict(row, x=x, expected=expected))
    path.unlink()
    return dict(**stats, step=shape, expected=expected, build=build,
                peak_kib=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def solve(row, mode, n, p, q, *, variable_shift=False):
    base, shift = row["x"], row["shift"]
    distance, ids = cKDTree(positions(q)).query(points(base, shift))
    require(max(distance) < 1e-7 and len(set(ids)) == len(ids) == 384, row["id"])
    goal, bounds, lr = plan(row, mode)
    if variable_shift:
        bounds.extend((v, v) for v in shift)
    target = torch.from_numpy(points(goal, shift))
    slots = torch.from_numpy(ids)
    opt = TrustRegionAdam(p, lr=lr, betas=BETAS, circle_segments=int(n), height_segments=1,
                          bounds=bounds, max_loss_ratio=RATIO, max_backtracks=BACKTRACKS)
    current, proposed = None, None
    trace = []

    def loss(v, f, meta):
        nonlocal current, proposed
        h = meta.handle
        require(q.same_mesh_layout(h), "loss reached with incompatible plan")
        if torch.is_grad_enabled():
            if current is None:
                require(h is q, "missing initial handle")
            else:
                require(h is current or h is proposed, "lost accepted handle")
                trace[-1]["advanced"] = h is proposed
            current, proposed = h, None
            trace.append(dict(calls=0))
        else:
            proposed = h
            trace[-1]["calls"] += 1
        return (v[slots]-target).square().sum(dim=1).mean()

    start = perf_counter()
    result = opt.optimize(p.initial_theta(), loss, steps=STEPS, tol=TOL, initial_capture=q)
    elapsed = perf_counter()-start
    require(result.topology_transitions == 0, "topology")
    require(result.final_capture is current or result.final_capture is proposed, "lost last handle")
    trace[-1]["advanced"] = result.final_capture is proposed
    history = []
    for rec, item in zip(result.history, trace, strict=True):
        require(bool(rec.trial_accepted) == item["advanced"], "stale parent")
        history.append([rec.loss, rec.backtracks, rec.layout_rejections, rec.loss_rejections,
                        rec.trial_accepted, item["calls"]])

    def check(handle, x):
        handle.validate_reuse(p.rust_program, x.tolist(), int(n), 1, True, q.signature)
        params = physical(row, x[:-3] if variable_shift else x)
        v = positions(handle)[ids]
        error = float(np.max(np.abs(v-points(params, shift))))
        require(error < 1e-7 and all(lo <= a <= hi for a, (lo, hi) in zip(x.tolist(), bounds, strict=True)),
                "retained geometry")
        residual = float(np.mean(np.sum((v-target.numpy())**2, axis=1)))
        return dict(x=params, field=error, loss=residual)

    best = check(result.best_capture, result.best_theta)
    final = check(result.final_capture, result.theta)
    require(abs(best["loss"]-result.best_loss) < 1e-12, "inconsistent best")
    err = max(abs(a-b) for a, b in zip(goal, best["x"], strict=True))
    return result, dict(goal=goal, best=best, final=final, error=err, reached=err < .001,
                        stopped=history[-1][4] is None, history=history,
                        backtracks=result.total_backtracks, seconds=elapsed)


def variations():
    # Additional development cases only. Choose geometry once per stock
    # and evaluate both orders on the same physical pair.
    seed = 814563
    rng = random.Random(seed)
    for i, scope in enumerate(("plain", "one", "vertical", "all")):
        u, v = rng.uniform(5., 7.), rng.uniform(4., 6.)
        angle = rng.uniform(-160., 160.)
        a, b = rng.uniform(.985, 1.045), rng.uniform(.985, 1.045)
        gap = -rng.uniform(.09, .24)
        dx, dy = .5*(a+b+gap)*np.array([np.cos(np.deg2rad(angle)), np.sin(np.deg2rad(angle))])
        tools = ([a, float(u-dx), float(v-dy)], [b, float(u+dx), float(v+dy)])
        pose = [rng.uniform(-35., 35.), rng.uniform(-1., 1.)]
        shift = [rng.uniform(-5., 5.) for _ in range(3)]
        delta = [rng.choice((-1, 1))*rng.uniform(lo, hi) for lo, hi in
                 ((.07, .17), (.011, .022), (.12, .35))]
        for reverse in (False, True):
            first, second = tools[::-1] if reverse else tools
            yield dict(scope=scope, id=i, seed=seed, gap=gap, reverse=reverse, angle=angle,
                       shift=shift, delta=delta, x=[12., 10., 8., 1.25, *first, *pose, *second])


def cases(mode):
    for row in variations() if mode == "vary" else inputs():
        for n in RES:
            yield dict(**row, segments=n)


def run(mode, output, root):
    cpu = sorted(os.sched_getaffinity(0))[list(MODES).index(mode) % len(os.sched_getaffinity(0))]
    os.sched_setaffinity(0, {cpu})
    info = dict(**header(), mode=mode, cpu=cpu, steps=STEPS, tol=TOL, betas=list(BETAS),
                ratio=RATIO, backtracks=BACKTRACKS, lr=MODES[mode][1])
    rows = []
    if output.exists():
        saved = json.loads(output.read_bytes())
        rows = saved.pop("rows")
        require(info == saved, "different build or settings")
    for i, case in enumerate(cases(mode)):
        if i < len(rows):
            require(all(rows[i][k] == v for k, v in case.items()), "changed input")
            continue
        result = fit(case, mode, case["segments"], root)
        rows.append(dict(**case, result=result))
        tmp = output.with_suffix(".tmp")
        tmp.write_text(json.dumps(dict(**info, rows=rows), allow_nan=False, separators=(",", ":"))+"\n")
        tmp.replace(output)
        print(i, case["scope"], len(result["history"]), result["backtracks"], result["error"],
              result["step"]["ok"], result["seconds"], flush=True)
    return all(r["result"]["step"]["ok"] and r["result"]["reached"] for r in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("mode", choices=MODES)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        ok = run(args.mode, args.output, Path(tmp))
    raise SystemExit(0 if ok else 1)
