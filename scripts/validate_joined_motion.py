"""Independent checks for the low-level moving wall stations, with fixed caps."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np

from probe_joined_arcs import PARAMS
from validate_bore_web import reference, steps
from validate_joined_bores import programs

N = 48
K = 2*N+1


def sample(x):
    """Cosine law and explicit cumulative angle increments, including both endpoints."""
    pi = np.arccos(x.dtype.type(-1.))
    m = pi/N
    penalty = x.dtype.type(1.03)*(m-np.sin(m))
    values = []
    for i, j in ((4, 9), (9, 4)):
        a, b = x[i], x[j]
        delta = x[j+1:j+3]-x[i+1:i+3]
        d = np.sqrt(delta @ delta)
        axis = delta/d
        alpha = np.arccos((a*a+d*d-b*b)/(2*a*d))
        h = (pi-alpha)/N
        diff = np.arccos((h-penalty)/np.sin(h))
        increments = np.repeat([h-diff, h+diff, h+diff, h-diff], N//2)
        angle = alpha+np.concatenate((np.zeros(1, dtype=x.dtype), np.cumsum(increments)))
        normal = -np.outer(np.cos(angle), axis)-np.outer(np.sin(angle), [-axis[1], axis[0]])
        xy = x[i+1:i+3]-a*normal
        values.append(np.column_stack((xy, np.zeros(K), normal, np.zeros(K))))
    return np.vstack(values)


def extrapolate(x, delta, h):
    base = x.astype(np.longdouble)
    estimates = []
    for k in range(4):
        inc = np.longdouble(h)/2**k
        d = inc*delta.astype(np.longdouble)
        estimates.append((sample(base+d)-sample(base-d))/(2*inc))
    for k in (4, 16, 64):
        estimates = [(k*b-a)/(k-1) for a, b in zip(estimates, estimates[1:])]
    return estimates[0]


def maximum(delta):
    return float(np.max(abs(delta)))


def errors(v, ref):
    return [maximum(v[:, :3]-ref[:, :3]), maximum(v[:, 3:]-ref[:, 3:])]


def slope(x, fields, rates):
    # One copy of each junction in the directed polygon.
    xy, dv = [np.delete(q[:, :2], (K-1, 2*K-1), axis=0) for q in (fields, rates)]
    tangent = np.roll(xy, -1, axis=0)-np.roll(xy, 1, axis=0)
    return -.5*x[2]*(dv[:, 0] @ tangent[:, 1]-dv[:, 1] @ tangent[:, 0])


def probe(row, worker):
    print(json.dumps(dict(**row, path="")), file=worker.stdin, flush=True)
    records = json.loads(worker.stdout.readline())
    if len(records) != 2*K:
        raise ValueError("expected two open rails")
    x = np.array(row["x"])
    fields = np.array([r["point"]+r["normal"] for r in records])
    rates = np.array([r["rates"] for r in records]).reshape(2*K, 6, 6)
    pull = np.array([r["pull"] for r in records])
    weights = ((np.arange(2*K)[:, None]*17+np.arange(6)*31)%103-51.)/512.
    ref = reference("plain", row["x"], row["shift"])
    exact = np.insert(ref["gradient"], 3, 0.)
    row["base"] = errors(fields, sample(x.astype(np.longdouble)))
    row["junction"] = maximum(rates[[0, K-1], :, :3]-rates[[-1, K], :, :3])
    probes = row["probes"] = []
    for col, i in enumerate(PARAMS):
        e = np.eye(12)[i]
        v = rates[:, col, :]
        cs = sample(x.astype(np.clongdouble)+1e-20j*e).imag/1e-20
        cs_err = errors(v, cs)
        scales = [maximum(cs[:, :3]), maximum(cs[:, 3:])]
        q = dict(parameter=i, complex_step=cs_err, scales=scales,
                 relative=[a/b if b > 0 else None for a, b in zip(cs_err, scales)],
                 adjoint=maximum(pull[:, col]-(v*weights).sum(1)),
                 reverse=maximum(pull[:, col]-(cs*weights).sum(1)),
                 gradient=float(slope(x, fields, v)), exact=float(exact[i]), steps=[])
        for h in steps(abs(row["gap"])):
            fd = (sample(x+h*e)-sample(x-h*e))/(2*h)
            q["steps"].append(dict(h=h, ordinary=errors(v, fd), extended=errors(v, extrapolate(x, e, h))))
        probes.append(q)
    return (max(row["base"]) < 1e-7 and row["junction"] < 1e-6 and
            all(max(*q["complex_step"], q["reverse"], q["adjoint"],
                    *(max(s["extended"]) for s in q["steps"])) < 1e-6 and
                abs(q["gradient"]-q["exact"]) < .01*max(1., abs(q["exact"])) for q in probes))


def run(binary, output, evaluate=probe, generate=programs):
    meta = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                sha256=hashlib.sha256(binary.read_bytes()).hexdigest(), mantissa=np.finfo(np.longdouble).nmant)
    rows = []
    if output.exists():
        saved = json.loads(output.read_bytes())
        rows = saved.pop("rows")
        if saved != meta:
            raise ValueError("changed build")
    with subprocess.Popen([binary.resolve()], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as proc:
        for i, r in enumerate(q for q in generate() if q["gap"] < 0):
            if i < len(rows):
                if any(rows[i][k] != v for k, v in r.items()):
                    raise ValueError("changed input")
                continue
            r["ok"] = evaluate(r, proc)
            rows.append(r)
            tmp = output.with_suffix(".tmp")
            tmp.write_text(json.dumps(dict(**meta, rows=rows), allow_nan=False, separators=(",", ":"))+"\n")
            tmp.replace(output)
            print(i, r["ok"], flush=True)
        proc.stdin.close()
        if proc.wait():
            raise RuntimeError("worker failed")
    return all(q["ok"] for q in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    raise SystemExit(0 if run(args.binary, args.output) else 1)
