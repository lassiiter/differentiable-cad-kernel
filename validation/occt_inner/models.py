"""Independent construction paths and common measurement convention (mm, degrees)."""

import hashlib
import platform
from pathlib import Path

import cadquery as cq
import solidgrad
import numpy as np
import OCP
import scipy
import torch
from OCP.BRepGProp import BRepGProp
from OCP.GProp import GProp_GProps

torch.set_num_threads(1)
SCRATCH = Path("target/occt_inner")
OUT = Path("docs/results/occt_inner")
LABELS = ["volume", "cx", "cy", "cz", "xx", "xy", "xz", "yy", "yz", "zz"]
# Residual units chosen once for this size class, across all families and targets.
UNITS = np.array([10000., 10., 10., 10., 100., 100., 100., 100., 100., 100.])
BOUNDS = {
    "elbow": dict(width=(25, 65), height=(20, 50), depth=(3, 20), shear=(-12, 12)),
    "window": dict(width=(32, 70), slot=(4, 21), depth=(3, 20), pitch_deg=(-40, 40), tx=(-15, 15)),
    "triangle": dict(height=(25, 55), base=(5, 26), depth=(3, 20), offset=(-15, 15)),
    "round": dict(width=(32, 70), height=(26, 50), depth=(3, 20), bore_r=(1, 8)),
}
# Used only to generate reference shapes and score recovered parameters.
TARGETS = {
    "elbow": [[47, 32, 11, 6], [36, 41, 8, -5]],
    "window": [[51, 15, 9, 24, -6], [43, 9, 14, -17, 8]],
    "triangle": [[39, 18, 12, -7], [32, 11, 7, 6]],
    "round": [[53, 33, 8, 5.5], [41, 42, 13, 3.25]],
}


def native(case):
    m = solidgrad.Model()
    p = [m.param(k, (lo + hi) / 2, (lo, hi)) for k, (lo, hi) in BOUNDS[case].items()]
    if case == "elbow":
        w, h, d, s = p
        part = m.extrude([(0, 0), (w, 0), (w, 9), (12, 9), (12, h), (0, h)], (s, -2, d))
    elif case == "window":
        w, a, d, pitch, tx = p
        part = (m.sketch().rect(0, 0, w, 30).rect_hole(6, 8, a, 12)
                .extrude(d).rotate(0, pitch, 0).translate(tx, -4, 7))
    elif case == "triangle":
        h, a, d, x = p
        part = (m.yz(x).sketch().rect(0, 0, 40, h)
                .polygon_hole([(5, 5), (8, 19), (5 + a, 5)]).extrude(d))
    elif case == "round":
        w, h, d, r = p
        part = (m.sketch().rounded_rect(0, 0, w, h, 6)
                .circle_hole(12, 13, r).extrude(d))
    return m.compile(part)


def reference(case, values):
    """OCCT uses separate wires, cut tools and vertical edge fillets."""
    if case == "elbow":
        w, h, d, s = values
        wire = (cq.Workplane("XY").moveTo(0, 0).hLine(w).vLine(9).hLineTo(12)
                .vLineTo(h).hLineTo(0).close().val())
        shape = cq.Solid.extrudeLinear(wire, [], (s, -2, d))
    elif case == "window":
        w, a, d, angle, x = values
        plate = cq.Solid.makeBox(w, 30, d)
        tool = cq.Solid.makeBox(a, 12, d + 2, (6, 8, -1))
        shape = plate.cut(tool).rotate((0, 0, 0), (0, 1, 0), angle).translate((x, -4, 7))
    elif case == "triangle":
        h, a, d, x = values
        plate = cq.Solid.makeBox(d, 40, h, (x, 0, 0))
        tool = (cq.Workplane("YZ", origin=(x - 1, 0, 0))
                .polyline([(5, 5), (5 + a, 5), (8, 19)]).close().extrude(d + 2))
        shape = plate.cut(tool.val())
    elif case == "round":
        w, h, d, r = values
        plate = cq.Workplane("XY").box(w, h, d, centered=False).edges("|Z").fillet(6)
        shape = plate.val().cut(cq.Solid.makeCylinder(r, d + 2, (12, 13, -1)))
    bodies = shape.Solids()
    if not shape.isValid() or len(bodies) != 1 or len(bodies[0].Shells()) != 1:
        raise ValueError(f"Invalid reference {case} {values}")
    return bodies[0]


def exact(shape):
    props = GProp_GProps()
    BRepGProp.VolumeProperties_s(shape.wrapped, props)
    vol = props.Mass()
    inertia = props.MatrixOfInertia()
    mat = np.array([[inertia.Value(i, j) for j in range(1, 4)] for i in range(1, 4)])
    cov = (np.eye(3) * np.trace(mat) / 2 - mat) / vol
    return np.r_[vol, props.CentreOfMass().Coord(), cov[np.triu_indices(3)]]


def moments(vertices, faces):
    """Integrate 1, x and xx^T over signed tetrahedra with apex at the origin."""
    t = vertices[faces.long()]
    a, b, c = t.unbind(1)
    weights = (a * torch.linalg.cross(b, c)).sum(1) / 6
    vol = weights.sum()
    s = t.sum(1)
    center = weights @ s / (4 * vol)
    raw = t.transpose(1, 2) @ t + s[:, :, None] * s[:, None, :]
    cov = (weights[:, None, None] * raw).sum(0) / (20 * vol) - torch.outer(center, center)
    return torch.cat([vol[None], center, cov[tuple(torch.triu_indices(3, 3))]])


def measure(program, x, segments, grad=False):
    theta = torch.tensor(x, dtype=torch.float64, requires_grad=grad)
    v, f, _ = program(theta, circle_segments=segments)
    y = moments(v, f)
    if not grad:
        return y.numpy()
    jac = torch.stack([torch.autograd.grad(z, theta, retain_graph=True)[0] for z in y])
    return y.detach().numpy(), jac.numpy()


def environment():
    root = Path(solidgrad.__file__).parent
    return dict(python=platform.python_version(), cadquery=cq.__version__, OCP=OCP.__version__,
                numpy=np.__version__, torch=torch.__version__, scipy=scipy.__version__,
                sha256={p.name: hashlib.sha256(p.read_bytes()).hexdigest()
                        for p in sorted(root.iterdir()) if p.suffix in (".py", ".pyd", ".so")})


def serialize(value):
    if isinstance(value, (np.generic, np.ndarray)):
        return value.tolist()
    raise TypeError(type(value))
