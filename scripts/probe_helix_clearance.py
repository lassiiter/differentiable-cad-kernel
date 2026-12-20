"""Screen finite helical sweeps for intersecting normal disks on adjacent turns."""

import argparse
import json
import math
import random
from pathlib import Path
import tempfile

import cadquery as cq
import numpy as np
from OCP.BOPAlgo import BOPAlgo_ArgumentAnalyzer
from scipy.optimize import minimize_scalar
import torch

import solidgrad as dc
from probe_joined_solver import header


def cases():
    # The third input is the signed total height. The compatibility
    # pitch argument never sets the path in SolidGrad.
    for height in (3., 4., 4.002, 4.004, 12.):
        yield 1., 8., height, 2.
    yield 1., 8., -3., 2.
    yield 1., 8., 3., -2.
    yield 1., 8., -12., -2.
    for turns in (.999, .99905, .9995, 1.):
        yield 1., 8., 1.5, turns


def reserved(seed=791483):
    draw = random.Random(seed).uniform
    for i in range(12):
        radius = draw(5., 14.)
        r = radius*draw(.06, .2)
        turns = draw(1.1, 2.6)
        spacing = draw(1.01, 1.4) if i % 2 else draw(.75, .99)
        height = 2*r*turns*spacing
        yield r, radius, -height if i & 2 else height, -turns if i & 4 else turns


def witness(r, radius, height, turns):
    """Intersect the two normal planes in world coordinates.

    For the small rises in this screen search half a turn to one
    full turn. The midpoint projected onto the planes' intersection
    gives equal distances to both centers by helical symmetry.
    A positive clearance here alone does not certify a general sweep.
    """
    stop = min(1., abs(turns))
    angle = math.tau*turns

    def pose(t):
        s, c = math.sin(t*angle), math.cos(t*angle)
        x = np.array((radius*c, radius*s, height*t))
        v = np.array((-radius*s*angle, radius*c*angle, height))
        return x, v/np.linalg.norm(v)

    def intersect(span):
        start = .5*(1.-span/abs(turns))
        x, u = pose(start)
        y, v = pose(1.-start)
        mid = (x+y)/2
        A = np.array([u, v])
        rhs = [u@(x-mid), v@(y-mid)]
        delta = np.linalg.lstsq(A, rhs, rcond=None)[0]
        p = mid+delta
        return dict(span=float(span), point=p.tolist(), residual=float(np.max(abs(A@delta-rhs))),
                    radius=float(max(np.linalg.norm(x-p), np.linalg.norm(y-p))))

    result = minimize_scalar(lambda z: intersect(z)["radius"], bounds=(.5, stop),
                             method="bounded", options={"xatol": 1e-13})
    if not result.success:
        raise ValueError(result.message)
    record = intersect(result.x)
    if stop < 1.:
        record = min(record, intersect(stop), key=lambda q: q["radius"])
    if record["residual"] > 1e-10:
        raise ValueError(record)
    return dict(**record, clearance=record["radius"]-r)


def inspect(spec, path):
    r, radius, height, turns = spec
    row = dict(spec=spec, witness=witness(*spec))
    m = dc.Model()
    wire = m.param("wire", r)
    program = m.compile(m.sweep_helix(wire, radius, 6., height, turns))
    theta = program.initial_theta(dtype=torch.float64)
    try:
        cap = program.capture(theta, circle_segments=24)
        row["capture"] = dict(vertices=cap.num_vertices, volume=cap.volume)
    except dc.SolidGradError as exc:
        row["capture"] = dict(refusal=str(exc)[:300])
    try:
        program.export_step(theta, path)
    except dc.SolidGradError as exc:
        row["step"] = dict(refusal=str(exc)[:300])
    else:
        row["step"] = dict(size=path.stat().st_size)
        try:
            obj = cq.importers.importStep(str(path)).val()
            row["step"].update(solids=len(obj.Solids()), valid=obj.isValid(), volume=obj.Volume())
            check = BOPAlgo_ArgumentAnalyzer()
            check.SetShape1(obj.wrapped)
            check.SelfInterMode = True
            check.StopOnFirstFaulty = True
            check.SetRunParallel(False)
            check.Perform()
            row["step"]["self_check"] = dict(
                error=check.HasErrors(), faulty=check.HasFaulty(),
                reports=sorted({item.GetCheckStatus().name for item in check.GetCheckResult()}))
        except Exception as exc:
            row["step"]["import_error"] = repr(exc)[:300]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--reserved", action="store_true")
    group.add_argument("--layout", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    specs = reserved() if args.reserved else cases()
    if args.layout:
        specs = list(reserved(801483))[1::2]
    with tempfile.TemporaryDirectory() as tmp:
        for i, spec in enumerate(specs):
            row = inspect(spec, Path(tmp)/f"part{i}.step")
            data["rows"].append(row)
            print(spec, row["witness"]["clearance"], row["capture"], row["step"], flush=True)
            args.output.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")
