"""One-parameter inverse tests across the public operation survey, CPU only."""
import argparse
import json
import re
from pathlib import Path

import solidgrad
import numpy as np

from geometry import central
from models import LABELS, SCRATCH, UNITS, environment, exact, measure as native_measure, serialize
from operations import (LIMITS, SEGMENTS, START, STEPS, attempt, build, mesh_check,
                        reference, step_check)
from rational_reference import OUT

# Starts are explicit inputs. Neither the model nor the solver sees the survey
# parameter used for generating the independent observations.
INITIAL = dict(
    Cube=(12., 27.), Cylinder=(3.5, 9.), Sphere=(4., 10.), Cone=(2.3, 5.8),
    Torus=(1.1, 3.4), Wedge=(14., 25.), Prism=(4., 11.), Extrude=(2.4, 5.6),
    Revolve=(4.7, 8.1), Loft=(7., 17.), SweepCircle=(1.4, 3.1), SweepHelix=(.7, 1.4),
    Union=(6., 13.), Difference=(2., 5.8), Intersection=(5.5, 14.),
    Fillet=(.8, 2.4), Chamfer=(1., 2.8), EdgeBlend=(.75, 2.7),
    Shell=(.9, 2.1), ShellOpen=(1., 2.6), Translate=(1., 7.), Rotate=(-8., 51.),
    Scale=(.8, 1.7), Mirror=(.5, 9.), RotateAxis=(-5., 50.),
    LinearPattern=(21., 33.), CircularPattern=(220., 330.))
FIT_LIMIT = .001


def measure(program, x, segments, grad=False):
    if isinstance(segments, int):
        return native_measure(program, x, segments, grad)
    low, high = (native_measure(program, x, n, grad) for n in segments)
    if grad:
        return tuple((4*b-a)/3 for a, b in zip(low, high, strict=True))
    return (4*high-low)/3


def optimize(program, observed, initial, segments, evaluator=measure):
    x = float(initial)
    history = []
    reason = "budget"
    for _ in range(15):
        y, jac = evaluator(program, [x], segments, True)
        residual = (y-observed)/UNITS
        direction = jac[:, 0]/UNITS
        loss = float(residual @ residual)
        assert np.isfinite(loss) and np.isfinite(direction).all()
        step = -float(direction @ residual)/float(direction @ direction)
        item = dict(x=x, y=y, jac=jac[:, 0], loss=loss, step=step)
        history.append(item)
        if abs(step) < 1e-9 * max(1., abs(x)):
            reason = "stationary"
            break
        if len(history) == 15:
            break
        rejected = []
        for k in range(10):
            trial = x + step/2**k
            try:
                trial_y = evaluator(program, [trial], segments)
                norm = np.linalg.norm((trial_y-observed)/UNITS)
                if norm**2 < loss:
                    x = trial
                    break
                rejected.append([trial, float(norm**2)])
            except Exception as exc:
                rejected.append([trial, repr(exc)])
        else:
            item["rejected"] = rejected
            reason = "no_decrease"
            break
        if rejected:
            item["rejected"] = rejected
    return dict(history=history, reason=reason)


def compare_fd(program, item, segments, evaluator=measure):
    x = np.array([item["x"]])
    fn = lambda t: evaluator(program, t, segments)
    fd = np.array([central(fn, x, h)[:, 0] for h in STEPS])
    lim = LIMITS["rebuilt"]
    ratio = abs(fd-item["jac"])/(lim["atol"]*UNITS+lim["rtol"]*abs(fd))
    return dict(ok=bool(np.all(ratio <= 1)), fd=fd, max_ratio=ratio.max())


def run(name, initial, observed, segments, out):
    m = solidgrad.Model()
    program = m.compile(build(name, m.param("t", initial), m))
    result = optimize(program, observed, initial, segments)
    first, last = result["history"][0], result["history"][-1]
    result["initial_fd"] = attempt(lambda: compare_fd(program, first, segments))
    result["final_fd"] = attempt(lambda: compare_fd(program, last, segments))
    x = last["x"]
    ref = reference(name, x)
    result["recovered_occt"] = exact(ref)
    result["step"] = attempt(lambda: step_check(program, [x], out, ref))
    if segments == SEGMENTS or (isinstance(segments, list) and SEGMENTS in segments):
        result["mesh"] = attempt(lambda: mesh_check(program, [x], ref))
    return result


def main(version, selected, segments):
    source = Path("crates/solidgrad-core/src/program.rs").read_text(encoding="utf8")
    variants = re.findall(r"^    (\w+) \{", source.split("pub enum NodeOp {")[1].split("\n}")[0], re.M)
    assert set(variants) == set(START) == set(INITIAL)
    rows = {}
    data = dict(environment=environment(), limits=LIMITS, relative_parameter_limit=FIT_LIMIT,
                segments=segments, units=UNITS, labels=LABELS, fd_steps=STEPS, cases=rows)
    path = OUT/f"operation_fit{version}.json"
    SCRATCH.mkdir(parents=True, exist_ok=True)
    for name in selected or variants:
        observed = exact(reference(name, START[name]))
        trials = []
        for i, initial in enumerate(INITIAL[name]):
            out = SCRATCH/f"operation_fit{version}_{name}_{i}.step"
            row = attempt(lambda: run(name, initial, observed, segments, out))
            row.update(initial=initial)
            if "history" in row:
                last = row["history"][-1]
                err = (last["x"]-START[name])/abs(START[name])
                row.update(relative_error=err, recovered=bool(abs(err) <= FIT_LIMIT),
                           occt_residual=(row["recovered_occt"]-observed)/UNITS)
            trials.append(row)
        rows[name] = dict(reference_parameter=START[name], observations=observed, trials=trials)
        print(name, [(r.get("relative_error"), r.get("reason"),
                      [k for k, v in r.items() if isinstance(v, dict) and not v.get("ok")],
                      r.get("exception", "")[:100]) for r in trials], flush=True)
        path.write_text(json.dumps(data, indent=2, allow_nan=False, default=serialize)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("version", type=int)
    parser.add_argument("selected", nargs="*")
    parser.add_argument("--extrapolate", action="store_true")
    parser.add_argument("--fine", type=int, choices=(128, 256, 512), default=SEGMENTS)
    args = parser.parse_args()
    main(args.version, args.selected, [args.fine//2, args.fine] if args.extrapolate else args.fine)
