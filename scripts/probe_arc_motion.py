"""Isolated planar velocities on a two-arc opening, including the two junctions."""

import argparse
import json
from pathlib import Path

import numpy as np

from probe_joined_arcs import PARAMS, values
from validate_bore_web import steps

N = 48


def fields(x, dx=None):
    """Compute station positions, or their directional rates for a motion dx."""
    pi = np.arccos(x.dtype.type(-1.))
    t = np.arange(N+1, dtype=x.dtype)/N
    t = np.concatenate((t, t[-2:0:-1]))
    sign = np.ones_like(t)
    sign[N+1:] = -1.
    f = np.minimum(t, 1-t)
    m = pi/N
    deficit = 1.03*(m-np.sin(m))
    out = []
    for i, j in ((4, 9), (9, 4)):
        a, b = x[i], x[j]
        arm = x[j+1:j+3]-x[i+1:i+3]
        d = np.sqrt(arm @ arm)
        e = arm/d
        normal = np.array([-e[1], e[0]])
        # Half angle form avoids subtracting nearly equal squared lengths.
        alpha = 2*np.arctan(np.sqrt((a+b-d)*(d+b-a)/((a+b+d)*(d+a-b))))
        h = (pi-alpha)/N
        q = (h-deficit)/np.sin(h)
        delta = np.arccos(q)
        phi = sign*(alpha+N*(h*t-delta*f))
        radius = np.outer(np.cos(phi), e)+np.outer(np.sin(phi), normal)
        if dx is None:
            out.append(x[i+1:i+3]+a*radius)
            continue
        # d alpha from the cosine law. Rotation of the center line
        # contributes the same spin to both walls, including the junctions.
        v = dx[j+1:j+3]-dx[i+1:i+3]
        da = ((d*np.cos(alpha)-a)*dx[i]+b*dx[j]+(a*np.cos(alpha)-d)*(e @ v))/(a*d*np.sin(alpha))
        dd = (1-q*np.cos(h))/(N*np.sin(h)*np.sin(delta))
        rate = (normal @ v)/d + sign*(1-t-N*dd*f)*da
        tangent = np.column_stack((-radius[:, 1], radius[:, 0]))
        out.append(dx[i+1:i+3]+dx[i]*radius+(a*rate[:, None])*tangent)
    return np.vstack(out)


def probe(row):
    x = np.array(row["x"])
    result = []
    for i in PARAMS:
        dx = np.eye(len(x))[i]
        v = fields(x, dx)
        cs = fields(x+1e-20j*dx).imag/1e-20
        def error(a):
            return float(np.max(abs(v-a)))

        for h in steps(abs(row["gap"])):
            diff = (fields(x+h*dx)-fields(x-h*dx))/(2*h)
            # A separate conditioning check in extended precision. Retain
            # the nominal f64 two-sided errors even when this converges.
            base = x.astype(np.longdouble)
            estimates = []
            for k in range(4):
                inc = np.longdouble(h)/(2**k)
                estimates.append((fields(base+inc*dx.astype(np.longdouble))-
                                  fields(base-inc*dx.astype(np.longdouble)))/(2*inc))
            for k in (4, 16, 64):
                estimates = [(k*b-a)/(k-1) for a, b in zip(estimates, estimates[1:])]
            result.append(dict(parameter=i, h=h, max_speed=float(np.max(abs(v))),
                               complex_step=error(cs), central=error(diff), extended=error(estimates[0])))
    return dict(id=row["id"], gap=row["gap"], probes=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(n=N, mantissa=np.finfo(np.longdouble).nmant, rows=[probe(r) for r in values()])
    args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
    for k in ("max_speed", "complex_step", "central", "extended"):
        vals = [q[k] for r in data["rows"] for q in r["probes"]]
        print(k, len(vals), sum(v >= 1e-6 for v in vals), max(vals))
