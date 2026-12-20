"""Check the separation boundary against intersecting perpendicular holes."""

import argparse
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
from scipy.integrate import quad
import torch

from probe_cross_drill import dc, exact, header, measure
from probe_separated_drills import analytical, quality, valid
from validate_cross_drill import topology


def fixtures():
    # Z intervals are the same in both orders. At 0.25 one end is
    # internally tangent. At 2.25 the cylinders touch externally.
    for distance in (0., .24, .25, .26, 1., 2.24, 2.25, 2.26, 4.):
        for order in ([0, 1], [1, 0]):
            yield distance, order


def reference(d):
    # In each horizontal section the overlap is a rectangle, fully
    # inside R=5 since the half diagonal is <= hypot(1.25, 1).
    lo, hi = max(-1.25, d-1.), min(1.25, d+1.)
    def section(z):
        return 4*math.sqrt(max(0., 1.25**2-z*z)*max(0., 1.-(z-d)**2))
    common, error = quad(section, lo, hi, epsabs=1e-11, epsrel=1e-12) if lo < hi else (0., 0.)
    a, ea = exact(0., 1.25)
    b, eb = exact(0., 1.)
    return dict(volume=a+b-400*math.pi+common, overlap=common, error=ea+eb+error)


def run(row, path):
    m = dc.Model()
    stock = m.cylinder(5., 16., segments=48)
    other = cq.Solid.makeCylinder(5., 16.)
    goal = row["target"] = reference(row["distance"])
    for i in row["order"]:
        r = (1.25, 1.)[i]
        z = 8.+(i-.5)*row["distance"]
        radius = m.param("radius"+str(i), r)
        tool = m.cylinder(radius, 14., segments=48).translate(0., 0., -7.).rotate(0., 90., 19.)
        stock = stock-tool.translate(0., 0., z).rotate(0., 0., 90.*i)
        other = other.cut(cq.Solid.makeCylinder(r, 14., (0., -7., z) if i else (-7., 0., z),
                                                (0., 1., 0.) if i else (1., 0., 0.)))
    row["occt"] = measure(other, goal["volume"])
    p = m.compile(stock)
    t = p.initial_theta(dtype=torch.float64)
    for key in ("direct", "24", "48"):
        out = row[key] = {}
        try:
            if key == "direct":
                p.export_step(t, path)
            else:
                v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=int(key),
                                                            height_segments=1, mesh_dtype=t.dtype,
                                                            retain_handle=True)
                mesh = out["mesh"] = quality(v.detach(), f, n.detach(), a)
                out["valid_mesh"] = valid(mesh)
                out["mesh_error"] = abs(mesh["signed_mm3"]/goal["volume"]-1.)
                out["seeding"] = meta.handle.analytical_seeding_stats()
                out["native"] = analytical(out["seeding"])
                path.write_bytes(meta.handle.export_step_bytes())
            # The number of seams can change at an intersection.
            if row["distance"] > 2.25:
                out["shared"] = topology(path.read_bytes(), 2)
            shape, = cq.importers.importStep(str(path)).vals()
            out["step"] = measure(shape, goal["volume"])
        except dc.DcadError as exc:
            out["refusal"] = str(exc)[:400]
        except Exception as exc:
            out["error"] = repr(exc)[:400]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as folder:
        for d, order in fixtures():
            row = dict(distance=d, order=order)
            try:
                run(row, Path(folder)/"part.step")
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            data["rows"].append(row)
            print(d, order, row.get("occt", {}).get("ok"), row.get("48", {}).get("step", {}).get("ok"),
                  row.get("error", ""), flush=True)
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
