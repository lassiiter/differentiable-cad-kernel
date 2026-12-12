"""Compare full-torus discretization to the exact polygon sum and to OCCT."""
from math import isqrt, pi, sin
from pathlib import Path
import json
import sys

import numpy as np
import torch

from models import environment, exact, moments, serialize
from offset_shells import native, ref


def measure(x, request, model, occt):
    v, f, _ = model(torch.tensor(x, dtype=torch.float64), circle_segments=request,
                    mesh_dtype=torch.float64)
    y = moments(v, f).numpy()
    n = isqrt(len(f)//4)
    assert len(f) == 4*n*n and request <= n <= 512
    a = 2*pi/n
    volume = 30*pi*pi*(x[0]**2-(x[0]-x[2])**2)
    polygon = volume*(sin(a)/a)**2
    assert abs(volume/occt[0]-1) < 1e-11 and abs(y[0]/polygon-1) < 1e-10
    row = dict(request=request, actual=n, triangles=len(f), moments=y, continuous=volume,
               polygon=polygon, polygon_relative=abs(y[0]/polygon-1),
               volume_relative=abs(y[0]/occt[0]-1), covariance_mm2=max(abs(y[4:]-occt[4:])))
    print(request, n, row["volume_relative"], row["covariance_mm2"], flush=True)
    return row


if __name__ == "__main__":
    x = np.array([8., 14., 1.25])
    model = native("torus", x)
    occt = exact(ref("torus", x))
    rows = [measure(x, n, model, occt) for n in (64, 96, 128, 192, 256)]
    out = dict(environment=environment(), x=x, occt=occt, cases=rows)
    Path(sys.argv[1]).write_text(json.dumps(out, indent=2, allow_nan=False, default=serialize)+"\n")
