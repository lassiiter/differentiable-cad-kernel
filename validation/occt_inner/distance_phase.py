"""Hold the bore sampling phase fixed or shift the material-side probes."""
import json
import sys

from distance_fit import ANGLE, DT, OUT, PARAMS, STARTS, cq, environment, np, program, reference, torch


def points(phase):
    # The center is a known property of the sketch. Neither the radius
    # nor the width or thickness of the target determines the probe jig.
    a = np.radians(np.arange(4)*90 + phase)
    p = np.array([[19., 2., 2.], [2., 2., 10.]] +
                 [[3+2.2*np.cos(t), 6.5+2.2*np.sin(t), 2.] for t in a])
    angle = np.radians(ANGLE)
    p[:, :2] = p[:, :2] @ [[np.cos(angle), np.sin(angle)], [-np.sin(angle), np.cos(angle)]]
    return p


def oracle(x, p):
    s = reference("round", x)
    shell = cq.Compound.makeCompound(s.Faces())
    signs = [-1. if s.isInside(tuple(u), 1e-7) else 1. for u in p]
    assert signs == [1., 1., -1., -1., -1., -1.]
    return np.array([k * cq.Vertex.makeVertex(*u).distance(shell) for k, u in zip(signs, p)])


def fit(start, t, pts, measured, n, local=False):
    model = program("round", 0. if local else t, start)
    offset = np.array([t, -2*t, 3*t])
    world = pts + offset
    p = torch.tensor(world-offset if local else world, dtype=DT)
    x = torch.tensor(start, dtype=DT)
    history = []
    for _ in range(10):
        x.requires_grad_(True)
        y = model.signed_distance(x, p, circle_segments=n)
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
    cases = []
    for phase in (0., 0.9375, 1.875, 2.8125):
        p = points(phase)
        y = torch.tensor(oracle(PARAMS, p), dtype=DT)
        for n in (96, 192):
            for t in (0., 1e7, 1e9):
                for start in STARTS:
                    history = fit(start, t, p, y, n)
                    x = history[-1]["x"]
                    cases.append(dict(phase=phase, n=n, t=t, start=start, probes=p.tolist(),
                                      observed=y.tolist(), history=history, error=(x-PARAMS).tolist(),
                                      occt_error=(oracle(x, p)-y.numpy()).tolist()))
            print(phase, n, max(abs(r["error"][2]) for r in cases[-6:]), flush=True)
    (OUT/f"distance_phase{version}.json").write_text(json.dumps(dict(
        environment=environment(), target=PARAMS.tolist(), cases=cases), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
