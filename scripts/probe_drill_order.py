"""Which imported support owns each straight segment of a four-hole history?"""

import argparse
from collections import Counter
import json
from pathlib import Path
import tempfile

import cadquery as cq
import torch

from probe_separated_drills import dc, features, header, histories, measure, reference
from validate_cross_drill import topology


def inspect(spec, path):
    m = dc.Model()
    stock = m.cylinder(5., 16., segments=48)
    for i, r, y, z, end, angle in features(spec):
        radius = m.param("radius"+str(i), r)
        cylinder = m.cylinder(radius, 7.+end, segments=48).translate(0., 0., -7.)
        cutter = cylinder.rotate(0., 90., 19.).translate(0., y, z)
        stock = stock-cutter.rotate(0., 0., angle)
    p = m.compile(stock)
    p.export_step(p.initial_theta(dtype=torch.float64), path)
    shape, = cq.importers.importStep(str(path)).vals()
    target = reference(spec)
    result = measure(shape, target["volume"])
    result.update(shared=topology(path.read_bytes(), 4), target=target, **spec)
    cylinders = [(f._geomAdaptor().Cylinder().Radius(), f.Edges())
                 for f in shape.Faces() if f.geomType() == "CYLINDER"]
    lines = Counter()
    for edge in shape.Edges():
        if edge.geomType() != "LINE":
            continue
        supports = sorted(round(r, 6) for r, edges in cylinders if any(e.isSame(edge) for e in edges))
        lines[str(supports)] += 1
    result["line_supports"] = dict(lines)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    results = dict(**header(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for j, spec in enumerate(histories()):
            if j in (80, 81, 82, 83, 104, 105, 106, 107):
                row = inspect(spec, Path(tmp)/"stock.step")
                print(j, row["shared"], row["line_supports"], flush=True)
                results["rows"].append(dict(id=j, **row))
                args.output.write_text(json.dumps(results, allow_nan=False, separators=(",", ":"))+"\n")
