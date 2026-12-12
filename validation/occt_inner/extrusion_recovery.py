"""Replay every distinct signed probe set from the triangle experiment."""
import json
import sys

from distance_fit import DT, OUT, PARAMS, STARTS, environment, np, occt, probes, program, torch
from distance_phase import oracle, points


def solve(start, t, pts, measured):
    # No use of the target dimensions or the previous fits in this solver.
    model = program("round", t, start)
    p = torch.tensor(pts + [t, -2*t, 3*t], dtype=DT)
    x = torch.tensor(start, dtype=DT)
    history = []
    for _ in range(10):
        x.requires_grad_(True)
        y = model.extrusion_distance(x, p)
        jac = torch.stack([torch.autograd.grad(q, x, retain_graph=True)[0] for q in y])
        residual = y.detach()-measured
        change = torch.linalg.lstsq(jac, residual).solution
        history.append(dict(x=x.tolist(), predicted=y.tolist(), jac=jac.tolist(),
                            error=residual.tolist(), update=change.tolist()))
        if change.abs().max() < 1e-8:
            break
        x = x.detach()-change
    return history


def main(version):
    trials = []
    for phase in (None, 0., .9375, 1.875, 2.8125):
        p = probes() if phase is None else points(phase)
        def measure(x):
            return occt(x) if phase is None else oracle(x, p)
        y = torch.tensor(measure(PARAMS), dtype=DT)
        for t in (0., 1e7, 1e9):
            for start in STARTS:
                hist = solve(start, t, p, y)
                x = hist[-1]["x"]
                trials.append(dict(phase=phase, t=t, start=start, history=hist,
                                   observations=y.tolist(), points=p.tolist(),
                                   error=(x-PARAMS).tolist(), occt_error=(measure(x)-y.numpy()).tolist()))
        print(phase, np.max(np.abs([r["error"] for r in trials[-6:]]), axis=0), flush=True)
    (OUT/f"extrusion_recovery{version}.json").write_text(json.dumps(dict(
        environment=environment(), reference=PARAMS.tolist(), trials=trials),
        indent=2, allow_nan=False)+"\n")
    assert len(trials) == 30 and all(np.max(np.abs(r["history"][-1]["update"])) < 1e-8
                                    and np.max(np.abs(r["error"])) < (1e-6 if r["t"] else 1e-10)
                                    for r in trials)


if __name__ == "__main__":
    main(int(sys.argv[1]))
