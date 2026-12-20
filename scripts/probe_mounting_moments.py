"""Check every first-moment partial using independent section quadrature."""
import argparse
import json
from pathlib import Path

import numpy as np
import torch

from check_bore_study import require
from check_separated_motion import read
from validate_mounting_rims import CENTERS, header, plan, sequence, specs


def integral(s, q, order):
    """Complex-safe signed section integral in the world frame, lengths in mm."""
    stock = 3000.-10.*(4.-np.pi)*1.5**2*s["rounded"]
    result = np.array([1., 10., 7.5, 5.], dtype=q.dtype)*stock
    nodes, weights = np.polynomial.legendre.leggauss(order)
    for j, cap, style in sequence(s):
        x, y = CENTERS[j]
        r, c = q[j], q[j+3]
        result -= 10.*np.pi*r*r*np.array([1., x, y, 5.])
        if style == "fillet":
            # Measure angle from the lip. The axial arc height has
            # derivative c sin(a) and the local radius is r+c-c sin(a).
            a = (nodes+1.)*(np.pi/4.)
            depth = c*(1.-np.cos(a))
            radius = r+c*(1.-np.sin(a))
            dz = weights*(np.pi/4.)*c*np.sin(a)
        else:
            depth = c*(nodes+1.)/2.
            radius = r+c-depth
            dz = weights*c/2.
        slices = np.pi*(radius**2-r**2)*dz
        z = cap-depth if cap else depth
        result -= np.array([slices.sum(), x*slices.sum(), y*slices.sum(), z@slices])
    v, x, y, z = result
    a = q[6]*(np.pi/180.)
    return np.array([v, x*np.cos(a)-y*np.sin(a)+q[7]*v, x*np.sin(a)+y*np.cos(a), z])


def reference(s, order):
    q = np.asarray(s["q"], dtype=np.float64)
    step = 1e-20
    jac = [integral(s, q+1j*step*d, order).imag/step for d in np.eye(len(q))]
    return np.column_stack((integral(s, q, order), np.asarray(jac).T))


def run(s):
    p = plan(s)
    q = p.initial_theta(dtype=torch.float64)
    mass = p.plate_moments(q, circle_segments=48)
    jac = torch.stack([torch.autograd.grad(component, q, retain_graph=True)[0] for component in mass])
    return dict(spec=s, native=torch.column_stack((mass, jac)).tolist())


def check(folder):
    differences = []
    for s, r in zip((*specs(), *specs(True)), read(folder, "moments")["rows"], strict=True):
        require(s == r["spec"], s)
        ref = reference(s, 32)
        scale = np.maximum(1., abs(ref))
        require(np.max(abs(ref-reference(s, 16))/scale) < 1e-10, s)
        native = np.asarray(r["native"])
        require(native.shape == ref.shape == (4, 9), s)
        diff = abs(native-ref)/scale
        require(diff.max() < 1e-7, s)
        differences.append(diff)
    print("full moment matrices", len(differences), "max scaled error", np.max(differences))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    data = dict(**header(), rows=[])
    for s in (*specs(), *specs(True)):
        data["rows"].append(run(s))
        (args.folder/"moments.json").write_text(json.dumps(data, allow_nan=False)+"\n")
    check(args.folder)
