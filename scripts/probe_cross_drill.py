"""Screen ordinary exact transverse drilling with independent solid references."""

import argparse
from collections import Counter
import json
import math
from pathlib import Path
import tempfile

import cadquery as cq
from scipy.integrate import quad

import solidgrad as dc
from probe_joined_solver import header
from validate_blend_contact import inspect

OFFSETS = (0., .35, 1.5, 3.4, 7.)


def exact(y, radius=1.5):
    # Slice in planes of constant Y. Both cylinder chords are complete
    # over the common span and their product is the removed section.
    def section(t):
        return 4*math.sqrt(max(0., 25-t*t)*max(0., radius*radius-(t-y)**2))
    lo, hi = max(-5., y-radius), min(5., y+radius)
    # Resolve the two square-root endpoints separately. Direct
    # quadrature in y loses the derivative when a stock endpoint
    # approaches the end of the drill interval.
    half = (hi-lo)/2.
    def paired(u):
        dy = half*u*u
        return 2*half*u*(section(lo+dy)+section(hi-dy))
    volume, err = quad(paired, 0., 1., epsabs=1e-12, epsrel=1e-13) if lo < hi else (0., 0.)
    return 400*math.pi-volume, err


def model(y, direction=1, spin=0., azimuth=0., *, scale=1.):
    m = dc.Model()
    radius = m.param("drill", 1.5*scale)
    bar = m.cylinder(5.*scale, 16.*scale, segments=48)
    drill = m.cylinder(radius, 14.*scale, segments=48).rotate(0., 90.*direction, spin)
    drill = drill.translate(-7.*direction*scale, y*scale, 8.*scale)
    if azimuth:
        drill = drill.rotate(0., 0., azimuth)
    return m.compile(bar.difference(drill))


def measure(shape, target):
    kinds = Counter(f.geomType() for f in shape.Faces())
    record = dict(kinds=dict(kinds), valid=shape.isValid() and len(shape.Solids()) == 1,
                  volume=shape.Volume(1e-10), ok=False)
    record["volume_rel"] = abs(record["volume"]/target-1)
    if set(kinds) == {"CYLINDER", "PLANE"}:
        record.update(inspect(shape, dict(x=[], gap=0., expected=target), single=False))
    return record


def run(y, path):
    expected, err = exact(y)
    p = model(y)
    t = p.initial_theta()
    row = dict(offset=y, expected=expected, quad_error=err)
    try:
        bar = cq.Solid.makeCylinder(5., 16.)
        tool = cq.Solid.makeCylinder(1.5, 14., (-7., y, 8.), (1., 0., 0.))
        row["occt"] = measure(bar.cut(tool), expected)
    except Exception as exc:
        row["occt"] = dict(error=repr(exc))
    for n in (24, 48):
        try:
            cap = p.capture(t, circle_segments=n, height_segments=1)
            row[str(n)] = dict(volume=cap.volume, rel=abs(cap.volume/expected-1),
                               vertices=cap.num_vertices, triangles=cap.num_triangles,
                               analytic=cap.all_analytic())
        except dc.SolidGradError as exc:
            row[str(n)] = dict(refusal=repr(exc))
    try:
        p.export_step(t, path)
    except dc.SolidGradError as exc:
        row["step"] = dict(refusal=repr(exc))
    else:
        try:
            row["step"] = measure(cq.importers.importStep(str(path)).val(), expected)
        except Exception as exc:
            row["step"] = dict(error=repr(exc))
    return row


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("output", type=Path)
    args = ap.parse_args()
    with tempfile.TemporaryDirectory() as tmp:
        data = dict(**header(), cadquery=cq.__version__, rows=[])
        for y in OFFSETS:
            item = run(y, Path(tmp)/"cross.step")
            data["rows"].append(item)
            print(y, item["occt"].get("volume_rel"), item["24"].get("rel"),
                  item["48"].get("rel"), item["step"].get("ok"), flush=True)
    args.output.write_text(json.dumps(data, allow_nan=False, separators=(",", ":"))+"\n")
