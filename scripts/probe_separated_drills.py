"""Independent one- and two-feature histories on a single cylindrical bar."""

import argparse
from itertools import permutations, product
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
import torch

import solidgrad as dc
from probe_blind_drill import analytical, header, measure, quality, valid, volume
from probe_cross_drill import exact
from probe_cross_drill_motion import slope


def cases():
    for i, angle, blind in product((0, 1), (0., 37., 90.), (False, True)):
        if i == 0 and angle:
            continue
        yield dict(angle=angle, order=[i], blind=[blind if j == i else False for j in range(2)])
    for angle, lower, upper, first in product((0., 37., 90.), (False, True), (False, True), (0, 1)):
        yield dict(angle=angle, order=[first, 1-first], blind=[lower, upper])


def histories():
    # First two levels occupy the same half of the bar. Then vary
    # how many operations precede the first cut on the upper half.
    for length, angle, mixed in product((2, 3, 4), (0., 37.), (False, True)):
        for order in permutations(range(length)):
            yield dict(angle=angle, order=list(order), levels=length,
                       blind=[mixed and i % 2 == 1 for i in range(length)])


def features(spec):
    if "tools" in spec:
        for i in spec["order"]:
            yield i, *spec["tools"][i]
        return
    if "levels" in spec:
        for i in spec["order"]:
            r, y, end = ((1.25, .25, .5), (1., -.3, -.7), (.875, 0., .4), (1.125, .15, .8))[i]
            yield i, r, y, 2.+4*i, end if spec["blind"][i] else 7., i*spec["angle"]
        return
    # Disjoint axial slabs, [2.75, 5.25] and [11, 13].
    for i in spec["order"]:
        r, y, z, end, azimuth = ((1.25, .25, 4., .5, 0.), (1., -.3, 12., -.7, spec["angle"]))[i]
        yield i, r, y, z, end if spec["blind"][i] else 7., azimuth


def reference(spec):
    bar = 400*math.pi
    result, rates = bar, {}
    for i, r, y, _, end, _ in features(spec):
        full, _ = exact(y, r)
        removed = bar-full
        rate = slope(y, r)
        if spec["blind"][i]:
            removed = .5*removed+math.pi*r*r*end
            rate = .5*rate-2*math.pi*r*end
        result -= removed
        rates[str(i)] = rate
    return dict(volume=result, rates=rates)


def compare(row, path, *, inspect_trims=False):
    ref = row["target"] = reference(row)
    model = dc.Model()
    stock = model.cylinder(5., 16., segments=48)
    external = cq.Solid.makeCylinder(5., 16.)
    for i, r, y, z, end, azimuth in features(row):
        radius = model.param("radius"+str(i), r)
        tool = model.cylinder(radius, 7.+end, segments=48).translate(0., 0., -7.)
        spin = row["spins"][i] if "spins" in row else 19.
        tool = tool.rotate(0., 90., spin).translate(0., y, z)
        stock = stock-tool.rotate(0., 0., azimuth)
        cutter = cq.Solid.makeCylinder(r, 7.+end, (-7., y, z), (1., 0., 0.))
        external = external.cut(cutter.rotate((0., 0., 0.), (0., 0., 1.), azimuth))
    row["occt"] = measure(external, ref["volume"])
    p = model.compile(stock)
    t = p.initial_theta(dtype=torch.float64)
    for key in ("direct", "capture"):
        result = row[key] = {}
        try:
            if key == "direct":
                p.export_step(t, path)
            else:
                v, f, m, a, _, meta = p.forward_with_normals(
                    t, circle_segments=row.get("segments", 48), height_segments=row.get("height_rows", 1),
                    mesh_dtype=t.dtype, retain_handle=True)
                mesh = result["mesh"] = quality(v.detach(), f, m.detach(), a)
                result["closed_oriented"] = valid(mesh)
                stats = result["seeding"] = meta.handle.analytical_seeding_stats()
                result["analytic"] = analytical(stats)
                rate, = torch.autograd.grad(volume(v, f), t)
                result["rates"] = {str(i): x for i, x in zip(row["order"], rate.tolist(), strict=True)}
                path.write_bytes(meta.handle.export_step_bytes())
            if inspect_trims:
                from validate_cross_drill import topology
                result["shared"] = topology(path.read_bytes(), len(row["order"]))
            shape, = cq.importers.importStep(str(path)).vals()
            result["step"] = measure(shape, ref["volume"])
        except dc.SolidGradError as exc:
            result["refusal"] = str(exc)[:400]
        except Exception as exc:
            result["error"] = repr(exc)[:400]


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--long", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, row in enumerate(histories() if args.long else cases()):
            compare(row, Path(tmp)/"stock.step")
            data["rows"].append(row)
            print(i, row["occt"]["ok"], row["direct"].get("step", {}).get("ok"),
                  row["capture"].get("closed_oriented"), row["capture"].get("step", {}).get("ok"),
                  row["capture"].get("refusal", "")[:160], flush=True)
            args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
