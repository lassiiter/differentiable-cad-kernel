"""Fit sector sweep and yaw using only the target's two planar centroid coordinates."""
import hashlib
import json
import sys
from pathlib import Path
import subprocess

import cadquery as cq
import numpy as np

ROOT = Path("target/occt_inner")
EXE = ROOT/"angular126.exe"
OUT = Path("docs/results/occt_inner/fixtures")
STARTS = [(89., -32.), (238., 32.)]
LIMITS = np.radians([[50., -100.], [275., 100.]])
N = int(sys.argv[1]) if len(sys.argv) > 1 else 256
assert N in (256, 1024)
OUT = OUT / ("angular_fit126.json" if N == 256 else "angular_dense126.json")


def occt(x):
    span, yaw = np.degrees(x)
    ref = cq.Solid.makeCylinder(12, 14, angleDegrees=span).cut(
        cq.Solid.makeCylinder(7, 16, (0, 0, -1)))
    ref = ref.rotate((0, 0, 0), (0, 0, 1), yaw)
    assert ref.isValid() and len(ref.Solids()) == 1
    return ref


def center(s):
    return np.array(s.Center().toTuple())[:2]


def native(x, path=None, *, resolution=N):
    args = [EXE, *map(str, x), str(resolution)]
    if path:
        args.append(path)
    raw = subprocess.check_output(args)
    n, m = map(int, np.frombuffer(raw, "<u4", count=2))
    tri = np.frombuffer(raw, "<u4", count=3*m, offset=8).reshape(m, 3)
    data = np.frombuffer(raw, "<f8", offset=8+12*m).reshape(3, n, 3, 3)
    assert np.isfinite(data).all() and np.array_equal(data[:, :, 0], np.broadcast_to(
        data[0, :, 0], (3, n, 3)))
    # Tetrahedral volumes and first moments, evaluated with the
    # native position, velocity and acceleration in each direction.
    def dot(a, b):
        return np.einsum("ijk,ijk->ij", a, b)
    (a, u, p), (b, v, q), (c, w, r) = [
        np.moveaxis(data[:, idx], 2, 0) for idx in tri.T]
    normal = np.cross(b, c)
    dn = np.cross(v, c) + np.cross(b, w)
    ddn = np.cross(q, c) + 2*np.cross(v, w) + np.cross(b, r)
    f = dot(a, normal)
    df = dot(u, normal) + dot(a, dn)
    ddf = dot(p, normal) + 2*dot(u, dn) + dot(a, ddn)
    def moment(weights, nodes):
        return np.einsum("ij,ijk->ik", weights, nodes)/4
    t, dt = a+b+c, u+v+w
    s = f.sum(axis=1, keepdims=True)
    ds = df.sum(axis=1, keepdims=True)
    assert np.all(s > 0)
    value = moment(f, t)/s
    vel = (moment(df, t)+moment(f, dt)-value*ds)/s
    acc = (moment(ddf, t)+2*moment(df, dt)+moment(f, p+q+r)
           -2*vel*ds-value*ddf.sum(axis=1, keepdims=True))/s
    assert np.max(abs(vel[2]-vel[0]-vel[1])) < 1e-9
    mixed = (acc[2]-acc[0]-acc[1])/2
    hess = np.array([[acc[0], mixed], [mixed, acc[1]]]).transpose(2, 0, 1)
    return value[0, :2], vel[:2, :2].T, hess[:2], n


def numerical(x):
    # OCCT-only control. Compute all differences on rebuilt solids.
    step = .001
    value = center(occt(x))
    jac, second = [], []
    for d in np.array([[1., 0.], [0., 1.], [1., 1.]]):
        left, right = [center(occt(x+k*step*d)) for k in [-1, 1]]
        jac.append((right-left)/(2*step))
        second.append(((right-value)+(left-value))/step**2)
    a, b, ab = second
    mixed = (ab-a-b)/2
    hess = np.array([[a, mixed], [mixed, b]]).transpose(2, 0, 1)
    return value, np.stack(jac[:2], axis=1), hess, None


def fit(start, target, evaluate=native):
    x = np.radians(start)
    trace = []
    for _ in range(25):
        y, j, hh, n = evaluate(x)
        residual = y-target
        cost = residual@residual/2
        g = j.T@residual
        h = j.T@j + np.einsum("i,ijk->jk", residual, hh)
        eig = np.linalg.eigvalsh(h)
        row = dict(degrees=np.degrees(x).tolist(), value=y.tolist(), n=n, loss=cost,
                   gradient=g.tolist(), hessian=h.tolist(), eigenvalues=eig.tolist())
        trace.append(row)
        if np.linalg.norm(residual) < 1e-9:
            break
        # Shift just enough to get a positive definite descent model.
        shift = max(0., .05-eig[0])
        d = np.linalg.solve(h+shift*np.eye(2), -g)
        d /= max(1., np.linalg.norm(d)/.65)
        row.update(shift=shift, tries=[])
        for i in range(20):
            trial = np.clip(x + 2.**(-i)*d, *LIMITS)
            r = evaluate(trial)[0]-target
            row["tries"].append(dict(degrees=np.degrees(trial).tolist(), loss=r@r/2))
            if r@r/2 < cost:
                x = trial
                break
        else:
            break
    return x, trace


def checks(start, evaluate=native):
    x = np.radians(start)
    value, j, h, n = evaluate(x)
    rows = []
    for direction in np.array([[1., 0.], [0., 1.], [1., 1.]]):
        for step in [.001, .0005]:
            pair = [x+sgn*direction*step for sgn in [-1, 1]]
            mesh = [evaluate(p) for p in pair]
            for mode, (a, b, c) in [
                    ("fresh", (mesh[0][0], value, mesh[1][0])),
                    ("occt", tuple(center(occt(t)) for t in [pair[0], x, pair[1]]))]:
                first = (c-a)/(2*step)
                second = ((c-b)+(a-b))/step**2
                err = [np.linalg.norm(first-j@direction),
                       np.linalg.norm(second-direction@h@direction)]
                rows.append(dict(start=start, n=[mesh[0][3], n, mesh[1][3]], mode=mode,
                                 step=step, direction=direction.tolist(), error=err,
                                 values=np.stack([a, b, c]).tolist(), fd=[first.tolist(), second.tolist()],
                                 native=[(j@direction).tolist(), (direction@h@direction).tolist()]))
    return rows


def main():
    probes = [q for start in STARTS for q in checks(start)]
    runs = []
    for hidden in [(131.4, -22.5), (204.2, 8.8)]:
        reference = occt(np.radians(hidden))
        target = center(reference)
        for start in STARTS:
            x, trace = fit(start, target)
            control, occt_trace = fit(start, target, numerical)
            control_error = abs(np.degrees(control)-hidden)
            path = ROOT/"spin126"/f"prediction{N}_{len(runs)}.step"
            native(x, path)
            s = cq.importers.importStep(str(path)).val()
            err = abs(np.degrees(x)-hidden)
            delta = np.linalg.norm(center(s)-target)
            ok = (s.isValid() and len(s.Solids()) == len(s.Shells()) == 1
                  and max(control_error) < 1e-6 and occt_trace[-1]["loss"] < 1e-16
                  and max(err) < .005 and delta < .0003 and trace[-1]["loss"] < 1e-16)
            print(start, hidden, len(trace), err, delta, ok)
            runs.append(dict(held_out=hidden, start=start, observations=target.tolist(),
                             predicted=np.degrees(x).tolist(), trace=trace, error=err.tolist(),
                             occt_only=dict(predicted=np.degrees(control).tolist(),
                                            error=control_error.tolist(), trace=occt_trace),
                             center_gap=delta, valid=s.isValid(), solids=len(s.Solids()),
                             shells=len(s.Shells()), volume=s.Volume(), ok=bool(ok)))
    data = dict(executable=hashlib.sha256(EXE.read_bytes()).hexdigest(), n=N,
                limits_deg=np.degrees(LIMITS).tolist(), probes=probes, runs=runs)
    OUT.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
    for mode, tol in [("fresh", 1.e-5), ("occt", .001)]:
        peak = np.max([r["error"] for r in probes if r["mode"] == mode], axis=0)
        print(mode, peak)
        assert max(peak) < tol
    assert all(r["ok"] for r in runs)


if __name__ == "__main__":
    main()
