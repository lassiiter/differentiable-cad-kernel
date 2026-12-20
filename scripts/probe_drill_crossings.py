"""Check the separation boundary against intersecting perpendicular holes."""

import argparse
import json
import math
from pathlib import Path
import random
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


def cases(sample=False):
    if not sample:
        for d, order in fixtures():
            yield dict(distance=d, order=order, radii=[1.25, 1.], spins=[19., 19.])
        return
    draw = random.Random(762164).uniform
    for two in (True, False):
        for _ in range(6):
            a, b = draw(1.15, 1.45), draw(.8, 1.1)
            d = draw(.01, a-b-.01) if two else draw(a-b+.01, a+b-.01)
            spins = [draw(5., 85.), draw(5., 85.)]
            for order in ([0, 1], [1, 0]):
                yield dict(distance=d, order=order, radii=[a, b], spins=spins)


def seams(row):
    a, b = row["radii"]
    return 0 if a-b < row["distance"] < a+b else 2


def angled_cases(*, limit=False):
    angles = (27., 30., 45., 135., 150., 153.) if limit else (60., 89.999, 90.001, 120.)
    for angle in angles:
        for spec in cases():
            if spec["distance"] in (.24, 1., 2.26):
                yield dict(**spec, angle=angle)


def angle_study(sample=False, seed=772091):
    if not sample:
        yield from angled_cases()
        for spec in cases():
            if spec["distance"] in (.24, 1., 2.26):
                yield dict(**spec, angle=90.)
        return
    draw = random.Random(seed).uniform
    for two in (True, False):
        for _ in range(4):
            a, b = draw(1.16, 1.4), draw(.85, 1.07)
            d = draw(.02, a-b-.02) if two else draw(a-b+.02, a+b-.02)
            spins = [draw(5., 85.), draw(5., 85.)]
            angle = draw(60., 120.)
            for order in ([0, 1], [1, 0]):
                yield dict(distance=d, order=order, radii=[a, b], spins=spins, angle=angle)


def reference(d, r0=1.25, r1=1., angle=90.):
    # Map a horizontal section to the two signed axis distances.
    # Its overlap rectangle has Jacobian 1/|sin(angle)|. Bound the
    # farthest corner in the physical section before using this formula.
    c, s = math.cos(math.radians(angle)), abs(math.sin(math.radians(angle)))
    if math.hypot(r0, (r1+abs(c)*r0)/s) >= 5.:
        raise ValueError("overlap may reach the stock wall")
    lo, hi = max(-r0, d-r1), min(r0, d+r1)
    def section(z):
        return 4*math.sqrt(max(0., r0**2-z*z)*max(0., r1**2-(z-d)**2))
    common, error = quad(section, lo, hi, epsabs=1e-11, epsrel=1e-12) if lo < hi else (0., 0.)
    common, error = common/s, error/s
    a, ea = exact(0., r0)
    b, eb = exact(0., r1)
    return dict(volume=a+b-400*math.pi+common, overlap=common, error=ea+eb+error)


def run(row, path):
    m = dc.Model()
    stock = m.cylinder(5., 16., segments=48)
    other = cq.Solid.makeCylinder(5., 16.)
    angle = row.get("angle", 90.)
    goal = row["target"] = reference(row["distance"], *row["radii"], angle)
    for i in row["order"]:
        r = row["radii"][i]
        z = 8.+(i-.5)*row["distance"]
        radius = m.param("radius"+str(i), r)
        tool = m.cylinder(radius, 14., segments=48).translate(0., 0., -7.).rotate(0., 90., row["spins"][i])
        stock = stock-tool.translate(0., 0., z).rotate(0., 0., angle*i)
        u, v = math.cos(math.radians(angle*i)), math.sin(math.radians(angle*i))
        if i and angle == 90.:
            u, v = 0., 1.
        other = other.cut(cq.Solid.makeCylinder(r, 14., (-7.*u, -7.*v, z), (u, v, 0.)))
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
                                                            height_segments=row.get("height_rows", 1), mesh_dtype=t.dtype,
                                                            retain_handle=True)
                mesh = out["mesh"] = quality(v.detach(), f, n.detach(), a)
                out["valid_mesh"] = valid(mesh)
                out["mesh_error"] = abs(mesh["signed_mm3"]/goal["volume"]-1.)
                out["seeding"] = meta.handle.analytical_seeding_stats()
                out["native"] = analytical(out["seeding"])
                path.write_bytes(meta.handle.export_step_bytes())
            # The number of seams can change at an intersection.
            out["shared"] = topology(path.read_bytes(), seams(row))
            shape, = cq.importers.importStep(str(path)).vals()
            out["step"] = measure(shape, goal["volume"])
        except dc.SolidGradError as exc:
            out["refusal"] = str(exc)[:400]
        except Exception as exc:
            out["error"] = repr(exc)[:400]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--sample", action="store_true")
    group.add_argument("--angles", action="store_true")
    group.add_argument("--limit", action="store_true")
    group.add_argument("--study", choices=("angles", "sample"))
    parser.add_argument("--angle-seed", type=int, default=772091)
    parser.add_argument("--height-rows", type=int, default=1)
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as folder:
        specs = angled_cases() if args.angles else cases(args.sample)
        if args.limit:
            specs = angled_cases(limit=True)
        if args.study:
            specs = angle_study(args.study == "sample", args.angle_seed)
        for row in specs:
            if args.height_rows != 1:
                row["height_rows"] = args.height_rows
            try:
                run(row, Path(folder)/"part.step")
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            data["rows"].append(row)
            print(row["distance"], row["order"], row.get("occt", {}).get("ok"), row.get("48", {}).get("step", {}).get("ok"),
                  row.get("error", ""), flush=True)
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
