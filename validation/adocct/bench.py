"""Paired comparisons on SolidGrad's committed analytical fixtures. See README.md."""

import argparse
import gzip
import hashlib
import itertools
import json
import math
import os
import resource
import select
import subprocess
import sys
import tempfile
from pathlib import Path
from time import perf_counter_ns as now

import solidgrad._solidgrad
import numpy as np
import torch
from solidgrad.sim import mass_properties

HERE = Path(__file__).resolve().parent
D = Path(os.environ.get("D", HERE.parents[1])).resolve()
sys.path.insert(0, str(D))
import cadquery as cq
from tests.geometry.test_clip_moments import clipped
from tests.geometry.test_slot_moments import profile
import solidgrad as dc

torch.set_num_threads(1)
torch.set_num_interop_threads(1)
TOL = 1e-8


RESULTS = Path(os.environ.get(
    "SOLIDGRAD_RESULTS",
    D.parent / "solidgrad-benchmarks/historical/0ddbd2714/docs/results",
))


def scaled(actual, expected):
    a, b = np.asarray(actual), np.asarray(expected)
    if a.shape != b.shape or not (np.isfinite(a).all() and np.isfinite(b).all()):
        raise ValueError("Invalid comparison", a, b)
    return np.max(abs(a - b) / np.maximum(1., abs(b)))


def slot_plan(s, *, pose=False):
    m = dc.Model()
    r, length = [m.param(k, v) for k, v in zip(("radius", "span"), s["q"], strict=True)]
    angle = m.param("angle", s["angle"]) if pose else s["angle"]
    x = 10.+m.param("shift", s["shift"]) if pose else 10.
    a = length/2.
    path = m.sketch().move_to(-a, -r).line_to(a, -r)
    if s["split"]:
        path.arc_to(a+r, 0., center=(a, 0.))
    path.arc_to(a, r, center=(a, 0.)).line_to(-a, r)
    if s["split"]:
        path.arc_to(-a-r, 0., center=(-a, 0.))
    path.arc_to(-a, -r, center=(-a, 0.))
    tool = path.extrude(12.).rotate(0., 0., angle).translate(x, 7.5, -1.)
    return m.compile(m.cube(20., 15., 10.)-tool if s["cut"] else tool)


def read(name, family="slot"):
    with gzip.open(RESULTS / f"{family}-moments/after/{name}.json.gz") as f:
        return json.load(f)["rows"]


def cases():
    for group in ["original", "confirmation", "taper", "posed135"]:
        for a in read(group, "clip" if group == "posed135" else "slot"):
            yield {
                "id": f"{group}-{a['index']}",
                "family": group,
                "spec": a["spec"],
                "theta": a["theta"],
                "values": a.get("target", a.get("expected")),
                "jac": a["rates"],
            }
    for a in read("inertia136"):
        s = a["spec"]
        yield {
            "id": f"inertia-{a['source']}-{a['index']}",
            "family": "inertia",
            "spec": s,
            "theta": [*s["q"], s["angle"], s["shift"]],
            "values": a["target"][4:],
            "jac": a["rates"][4:],
        }
    # wall136 already includes all eight wall crossings of the earlier comparison.
    # Repeat the eight positive-clearance controls alongside them.
    walls = [(row["spec"], row["gap"]) for row in read("wall136")]
    for r, split, g in itertools.product([1.0, 2.0], [False, True], [0.0001, 0.1]):
        walls.append(
            (
                {
                    "cut": True,
                    "split": split,
                    "q": [r, 6.0],
                    "angle": 0.0,
                    "shift": 7.0 - r - g,
                },
                g,
            )
        )
    for i, (s, g) in enumerate(walls):
        r, L = s["q"]
        d = r + g
        # Volume from a stadium minus the circular segment outside the box.
        b = math.sqrt(max(0.0, (r - d) * (r + d)))
        beta = math.atan2(b, d)
        area = math.pi * r * r + 2 * r * L - (r * r * beta - d * b)
        j = [
            -10 * (2 * math.pi * r + 2 * L - 2 * r * beta),
            -10 * (2 * r - b),
            0.0,
            20 * b,
        ]
        yield {
            "id": f"wall-{i}",
            "family": "wall",
            "gap": g,
            "spec": s,
            "theta": [r, L, s["angle"], s["shift"]],
            "values": [3000.0 - 10 * area],
            "jac": [j],
        }


def weight(c):
    if c["family"] == "inertia":
        return [1.0] * 6
    if c["family"] == "posed135":
        return [0.2, -0.5, 0.6, 0.1]
    return [-0.2, 0.4, 0.3, -0.6]


def program(c):
    s = c["spec"]
    p = (
        clipped(**s)
        if c["family"] == "posed135"
        else profile(**s)
        if c["family"] == "taper"
        else slot_plan(s, pose=True)
    )
    t = p.initial_theta(dtype=torch.float64)
    np.testing.assert_allclose(t.tolist(), c["theta"], atol=1e-14, rtol=1e-14)
    return p, t


def solidgrad_run(c, p, t, w, check, folder, n=48):
    if c["family"] == "inertia":
        v, f, _ = p(t, circle_segments=n, mesh_dtype=t.dtype)
        m = mass_properties(v, f)["inertia"]
        y = torch.stack(
            [m[i, k] for i, k in [(0, 0), (1, 1), (2, 2), (0, 1), (0, 2), (1, 2)]]
        )
        jac = torch.stack([torch.autograd.grad(z, t, retain_graph=True)[0] for z in y])
        return {
            "values": y.tolist(),
            "jac": jac.tolist(),
            "vjp": torch.autograd.grad(w @ y, t)[0].tolist(),
            "n": n,
        }
    t0 = now()
    h = p.capture(t, circle_segments=n)
    t1 = now()
    y = p.plate_moments(t, circle_segments=n, pre_captured=h)
    t2 = now()
    (grad,) = torch.autograd.grad(w @ y, t)
    t3 = now()
    result = {
        "values": y.tolist(),
        "vjp": grad.tolist(),
        "us": [(t1 - t0) / 1e3, (t2 - t1) / 1e3, (t3 - t2) / 1e3],
    }
    if check:
        result.update(
            jac=np.asarray(h.plate_moments_jacobian()).T.tolist(),
            stats=h.analytical_seeding_stats(),
        )
        try:
            path = Path(folder) / "fresh.step"
            path.write_bytes(h.export_step_bytes())
            shape = cq.importers.importStep(str(path)).val()
            result.update(valid=shape.isValid(), solids=len(shape.Solids()))
        except Exception as e:
            result.update(valid=False, step_error=repr(e)[:240])
    return result


class Driver:
    def __init__(self):
        self.p = None

    def close(self):
        if self.p is not None:
            self.p.stdin.close()
            if self.p.poll() is None:
                try:
                    self.p.wait(timeout=3)
                except subprocess.TimeoutExpired:
                    self.p.kill()
                    self.p.wait()
            self.p = None

    def call(self, c, mode, theta=None):
        if self.p is None or self.p.poll() is not None:
            lib = HERE / "build/lin64/gcc/lib"
            self.p = subprocess.Popen(
                [HERE / "moments"],
                stdin=subprocess.PIPE,
                stdout=subprocess.PIPE,
                text=True,
                env=dict(os.environ, LD_LIBRARY_PATH=str(lib)),
            )
        s = c["spec"]
        v = c["theta"] if theta is None else theta
        args = [
            mode,
            int("c" in s),
            *[int(s.get(k, 0)) for k in ("cut", "split", "reverse", "swap")],
            s.get("slope", s.get("c", 0.0)),
            s.get("scale", 1.0),
            len(v),
            *v,
        ]
        print(*args, file=self.p.stdin, flush=True)
        if not select.select([self.p.stdout], [], [], 30)[0]:
            self.close()
            raise TimeoutError("adOCCT")
        line = self.p.stdout.readline()
        if not line:
            raise RuntimeError(f"adOCCT exit {self.p.wait()}")
        if not line.startswith("ROW "):
            raise RuntimeError(line[:240])
        a = list(map(float, line.split()[1:]))
        size = 6 if mode in (3, 4) else 4
        res = {"us": a[2:5], "values": a[5 : 5 + size]}
        if mode in (1, 2, 3):
            res.update(vjp=a[5 + size : 5 + size + len(v)])
        if mode in (2, 3):
            jac = np.array(a[5 + size + len(v) :]).reshape(size, len(v))
            res.update(valid=bool(a[0]), solids=int(a[1]), jac=jac.tolist())
        return res


def score(c, res):
    wall = c["family"] == "wall"
    if wall:
        res["values"] = res["values"][:1]
        res["jac"] = res["jac"][:1]
        res.pop("vjp", None)
    errors = {}
    for k in ["values", "jac"] + ([] if wall else ["vjp"]):
        ref = c[k] if k != "vjp" else np.array(weight(c)) @ c["jac"]
        if res[k] is None or not np.isfinite(res[k]).all():
            res[k] = None
            errors[k] = None
        else:
            errors[k] = float(scaled(res[k], ref))
    res["errors"] = errors
    res["passed"] = all(e is not None and e < TOL for e in errors.values())
    return res


def timed(r, warmup, count, reference):
    for _ in range(warmup):
        r()
    times = []
    for _ in range(count):
        a = r()
        for key in ("values", "vjp"):
            if reference[key] is None or scaled(a[key], reference[key]) > 1.0e-10:
                raise ValueError("non-repeatable " + key)
        times.append(a["us"])
    return times


def run(c, driver, kind, tmp, repeats, n):
    if kind == "dcad":
        p, t = program(c)
        w = t.new_tensor(weight(c))
        run_one = lambda check: solidgrad_run(
            c, p, t, w, check, tmp, n if c["family"] == "inertia" else 48
        )
    else:
        run_one = lambda check: driver.call(
            c, 3 if c["family"] == "inertia" else 2 if check else 1
        )
    res = score(c, run_one(True))
    if repeats and c["family"] not in ("wall", "inertia"):
        try:
            res["times"] = timed(lambda: run_one(False), 1, repeats, res)
        except Exception as e:
            res["timing_error"] = repr(e)[:240]
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out", type=Path)
    ap.add_argument("--only", choices=["solidgrad", "dcad", "adocct", "both"], default="both")
    ap.add_argument("--repeats", type=int, default=5)
    ap.add_argument("--groups", nargs="+")
    ap.add_argument("--ids", nargs="+")
    opt = ap.parse_args()
    if opt.only == "solidgrad":
        opt.only = "dcad"  # Preserve the archived JSON schema.
    driver = Driver()
    print(
        "SolidGrad",
        subprocess.check_output(
            ["git", "-C", D, "rev-parse", "HEAD"], text=True
        ).strip(),
        hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest(),
        torch.__version__,
        flush=True,
    )
    allcases = list(cases())
    assert len(allcases) == len({c["id"] for c in allcases}) == 672
    with tempfile.TemporaryDirectory() as tmp, opt.out.open("x") as file:
        for i, c in enumerate(allcases):
            if opt.groups and c["family"] not in opt.groups:
                continue
            if opt.ids and c["id"] not in opt.ids:
                continue
            kinds = ["adocct", "dcad"] if i % 2 else ["dcad", "adocct"]
            for kind in kinds:
                if opt.only not in ("both", kind):
                    continue
                for n in (
                    [48, 128] if kind == "dcad" and c["family"] == "inertia" else [48]
                ):
                    key = kind if n == 48 else "dcad128"
                    try:
                        c[key] = run(c, driver, kind, tmp, opt.repeats, n)
                    except Exception as e:
                        c[key] = {"passed": False, "error": repr(e)[:360]}
            print(json.dumps(c, allow_nan=False), file=file, flush=True)
            if i % 25 == 0 or opt.ids:
                print(
                    i,
                    c["id"],
                    [
                        c.get(k, {}).get("errors", c.get(k, {}).get("error", "-"))
                        for k in kinds
                    ],
                    flush=True,
                )
    driver.close()
    print(
        "peak KiB (python, largest child)",
        resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
    )


if __name__ == "__main__":
    main()
