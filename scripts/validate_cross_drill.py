"""Check cross-drills through exact STEP, both handle exports and independent OCCT."""

import argparse
from collections import Counter, defaultdict
import hashlib
import json
import math
from pathlib import Path
import re
import tempfile
from time import perf_counter

import cadquery as cq
import numpy as np

import solidgrad as dc
from probe_cross_drill import exact, header, measure, model


def cases():
    for direction in (1, -1):
        for y in (0., .35, -.35, 1.5, -1.5, 3.4, -3.4, 3.49, -3.49, 3.4999, -3.4999, 7., -7.):
            yield y, direction, 0., 1.5
        for y in (.35, -3.4):
            yield y, direction, 19., 1.5
            yield y, direction, 19., 1.38


def topology(data, expected_seams=1):
    # Check emitted IDs before the importer can heal any disconnected use.
    edges, oriented, loops = {}, {}, []
    for line in data.decode().splitlines():
        if not line.startswith("#"):
            continue
        i, *refs = map(int, re.findall(r"#(\d+)", line))
        if " = EDGE_CURVE(" in line:
            edges[i] = refs[:2]
        elif " = ORIENTED_EDGE(" in line:
            oriented[i] = refs[0], line.endswith(".T.);")
        elif " = EDGE_LOOP(" in line:
            loops.append(refs)
    uses = defaultdict(list)
    seams = 0
    for loop in loops:
        ends = []
        for ref in loop:
            edge, sense = oriented[ref]
            uses[edge].append(sense)
            ends.append(edges[edge] if sense else edges[edge][::-1])
        if any(a[1] != b[0] for a, b in zip(ends, ends[1:]+ends[:1])):
            return False
        seams += len(loop)-len({oriented[ref][0] for ref in loop})
    return bool(seams == expected_seams and edges.keys() == uses.keys() and
                all(sorted(v) == [False, True] for v in uses.values()))


def branches(shape, y, r, azimuth=0., *, tilt=0., stock=5., center=8., entrance=None, select_radius=False):
    walls = [(f._geomAdaptor().Cylinder().Radius(), f.Edges())
             for f in shape.Faces() if f.geomType() == "CYLINDER"]
    winding = Counter()
    errs = []
    for edge in shape.Edges():
        radii = [radius for radius, edges in walls if any(e.isSame(edge) for e in edges)]
        if len(radii) != 2 or abs(radii[0]-radii[1]) < 1e-8:
            continue
        if select_radius and min(abs(value-r) for value in radii) > 1e-8:
            continue
        if edge.geomType() != "BSPLINE":
            return dict(ok=False)
        x, lateral, z = np.array([p.toTuple() for p in edge.positions(np.linspace(0, 1, 65))]).T
        c, s = math.cos(math.radians(azimuth)), math.sin(math.radians(azimuth))
        x, lateral = c*x+s*lateral, c*lateral-s*x
        sign = int(np.sign(x[0]))
        if sign == 0 or not np.all(x*sign > 0):
            return dict(ok=False)
        beta = math.radians(tilt)
        height = (z-center)*math.cos(beta)-x*math.sin(beta)
        angles = np.unwrap(np.arctan2(lateral-y, height))
        winding[sign] += float(abs(np.diff(angles)).sum()/math.tau)
        errs.extend([float(abs(np.hypot(x, lateral)-stock).max()),
                     float(abs(np.hypot(lateral-y, height)-r).max())])
    expected = {entrance} if entrance is not None else set() if abs(y) > stock+r else {-1, 1}
    worst = max(errs, default=0.)
    return dict(turns=dict(winding), max_mm=worst,
                ok=set(winding) == expected and all(abs(w-1) < 1e-8 for w in winding.values())
                and worst < 1e-6)


def imported(data, path, volume, y, r, azimuth=0., *, tilt=0.):
    path.write_bytes(data)
    items = cq.importers.importStep(str(path)).vals()
    if len(items) != 1:
        return dict(ok=False, items=len(items))
    shape = items[0]
    record = measure(shape, volume)
    record.update(shared=topology(data), rings=branches(shape, y, r, azimuth, tilt=tilt),
                  size=len(data), sha256=hashlib.sha256(data).hexdigest())
    record["ok"] &= record["shared"] and record["rings"]["ok"]
    return record


def run(path, y, direction, spin, r, azimuth=0.):
    volume, err = exact(y, r)
    p = model(y, direction, spin, azimuth)
    row = dict(offset=y, direction=direction, spin=spin, radius=r, volume=volume, quad_error=err)
    try:
        tool = cq.Solid.makeCylinder(r, 14., (-7.*direction, y, 8.), (direction, 0., 0.))
        if azimuth:
            tool = tool.rotate((0, 0, 0), (0, 0, 1), azimuth)
        row["occt"] = measure(cq.Solid.makeCylinder(5., 16.).cut(tool), volume)
    except Exception as exc:
        row["occt"] = dict(error=repr(exc))
    for name in ("direct", "24", "48"):
        rec = row[name] = {}
        try:
            start = perf_counter()
            if name == "direct":
                p.export_step([r], path)
                data = path.read_bytes()
            else:
                cap = p.capture([r], circle_segments=int(name), height_segments=1)
                rec.update(mesh_rel=abs(cap.volume/volume-1), analytic=cap.all_analytic(),
                           vertices=cap.num_vertices, triangles=cap.num_triangles)
                data = cap.export_step_bytes()
            rec["ms"] = (perf_counter()-start)*1000
            rec.update(imported(data, path, volume, y, r, azimuth))
        except dc.SolidGradError as exc:
            rec.update(refusal=str(exc))
        except Exception as exc:
            rec.update(error=repr(exc))
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    result = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as folder:
        for config in cases():
            item = run(Path(folder)/"part.step", *config)
            result["rows"].append(item)
            print(config, *[item[k].get("ok") for k in ("occt", "direct", "24", "48")], flush=True)
            args.output.write_text(json.dumps(result, allow_nan=False, separators=(",", ":"))+"\n")
