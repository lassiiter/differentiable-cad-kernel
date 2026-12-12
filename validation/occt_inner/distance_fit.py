"""Fit dimensions using signed point distances measured on an independent OCCT part."""
import json
import sys

from far_profiles import ANGLE, OUT, PARAMS, cq, environment, np, program, reference, torch

STARTS = [[12., 6., 1.6], [16., 3.5, .9]]
DT = torch.float64


def probes():
    # Fixed measuring jig in the local pose, independent of target dimensions.
    xyz = np.array([[19., 2., 2.], [2., 2., 10.], [2.65, 6.37, 2.],
                    [2.85, 6.9, 2.], [3.21, 6.02, 2.]])
    a = np.radians(ANGLE)
    xyz[:, :2] = xyz[:, :2] @ [[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]]
    return xyz


def occt(x):
    shape = reference("round", x)
    shell = cq.Compound.makeCompound(shape.Faces())
    return np.array([(-1 if shape.isInside(tuple(p), 1e-7) else 1)
                     * cq.Vertex.makeVertex(*p).distance(shell) for p in probes()])


def values(model, x, points, n):
    if isinstance(n, list):
        a, b = (values(model, x, points, k) for k in n)
        return (4*b-a)/3
    return model.signed_distance(x, points, circle_segments=n)


def solve(start, observed, t, n, local=False):
    model = program("round", 0. if local else t, start)
    offset = np.array([t, -2*t, 3*t])
    world = probes()+offset
    pts = torch.tensor(world-offset if local else world, dtype=DT)
    history = []
    x = torch.tensor(start, dtype=DT)
    for _ in range(10):
        x.requires_grad_(True)
        y = values(model, x, pts, n)
        jac = torch.stack([torch.autograd.grad(item, x, retain_graph=True)[0] for item in y])
        r = y.detach()-observed
        update = torch.linalg.lstsq(jac, r).solution
        history.append(dict(x=x.tolist(), y=y.tolist(), jac=jac.tolist(), residual=r.tolist(),
                            update=update.tolist()))
        if update.abs().max() < 1e-8:
            break
        x = x.detach()-update
    return history


def gradients(x, t, n):
    model = program("round", t, x)
    xx = torch.tensor(x, dtype=DT, requires_grad=True)
    pp = torch.tensor(probes()+[t, -2*t, 3*t], dtype=DT, requires_grad=True)
    w = torch.tensor([.81, -.74, .57, -.32, 1.13], dtype=DT)
    def f(a, b):
        return values(model, a, b, n) @ w
    grad, dp = torch.autograd.grad(f(xx, pp), [xx, pp])
    a, b = xx.detach(), pp.detach()
    rows = []
    for h in [1/512, 1/1024]:
        steps = h*torch.eye(3, dtype=DT)
        fd = torch.stack([(f(a+d, b)-f(a-d, b))/(2*h) for d in steps])
        # Independent queries. A single shift along an axis measures each point's partial.
        qfd = torch.stack([(values(model, a, b+d, n)-values(model, a, b-d, n))/(2*h)
                           for d in steps], dim=1)*w[:, None]
        rows.append(dict(h=h, fd=fd.tolist(), point_fd=qfd.tolist(),
                         max_dim=float((fd-grad).abs().max()), max_point=float((qfd-dp).abs().max())))
    return dict(x=x, t=t, segments=n, weights=w.tolist(), grad=grad.tolist(), point=dp.tolist(),
                checks=rows)


def main(version):
    target = occt(PARAMS)
    observed = torch.tensor(target, dtype=DT)
    trials, checks = [], []
    for t in [0., 1e7, 1e9]:
        for n in [96, 192, [96, 192]]:
            for start in STARTS:
                hist = solve(start, observed, t, n)
                end = hist[-1]["x"]
                trials.append(dict(t=t, segments=n, start=start, history=hist,
                                   error=(end-PARAMS).tolist(), occt_error=(occt(end)-target).tolist()))
            print(t, n, trials[-1]["error"], flush=True)
        for x in STARTS:
            checks.append(gradients(x, t, 96))
    (OUT/f"distance_fit{version}.json").write_text(json.dumps(
        dict(environment=environment(), reference=PARAMS.tolist(), observations=target.tolist(),
             points=probes().tolist(), trials=trials, checks=checks), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
