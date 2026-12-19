"""Cross-drill clearance sweep. Record acceptance, exact geometry and motion separately."""

import argparse
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
from OCP.IntCurvesFace import IntCurvesFace_ShapeIntersector
from OCP.gp import gp_Dir, gp_Lin, gp_Pnt

from probe_cross_drill_motion import probe
from probe_cross_wall import cases, header, hits
from validate_cross_drill import run


def section(path, side, angle):
    shape, = cq.importers.importStep(str(path)).vals()
    t = math.radians(angle)
    inter = IntCurvesFace_ShapeIntersector()
    inter.Load(shape.wrapped, 1e-9)
    inter.Perform(gp_Lin(gp_Pnt(0., 0., 8.), gp_Dir(-side*math.sin(t), side*math.cos(t), 0.)), -6., 6.)
    if not inter.IsDone():
        raise ValueError("incomplete centerline")
    ray = []
    for y in sorted(inter.WParameter(i+1) for i in range(inter.NbPnt())):
        if not ray or y-ray[-1] > 1e-9:
            ray.append(y)
    return ray


def trial(conf, path):
    y = conf["side"]*(3.5-conf["gap"])
    angle = conf["azimuth"]
    row = run(path, y, conf["direction"], 0., 1.5, angle)
    row.update(gap=conf["gap"], azimuth=angle, side=conf["side"], motions=[])
    if row["48"].get("ok"):
        row["section"] = section(path, conf["side"], angle)
    if conf["gap"] > 0.:
        for n in (24, 48):
            m = dict(offset=y, radius=1.5, direction=conf["direction"], azimuth=angle,
                     spin=0., segments=n, ok=False)
            try:
                probe(m, convergence=True, section=lambda v, f: hits(v, f, conf["side"], angle))
            except Exception as exc:
                m["error"] = repr(exc)[:300]
            row["motions"].append(m)
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    if args.output.exists():
        previous = json.loads(args.output.read_bytes())
        if any(previous[k] != data[k] for k in data if k != "rows"):
            raise ValueError("changed environment or revision")
        data = previous
    with tempfile.TemporaryDirectory() as tmp:
        for i, conf in enumerate(cases()):
            if i < len(data["rows"]):
                if not conf.items() <= data["rows"][i].items():
                    raise ValueError("changed case")
                continue
            row = trial(conf, Path(tmp)/"wall.step")
            data["rows"].append(row)
            print(i, *(row[k].get("ok") for k in ("occt", "direct", "24", "48")),
                  [m.get("slope_error") for m in row["motions"]], flush=True)
            temp = args.output.with_suffix(".tmp")
            temp.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
            temp.replace(args.output)
