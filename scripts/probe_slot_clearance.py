"""Probe a positive lateral slot clearance, contact and shallow wall crossings."""
import argparse
from itertools import product
import json
import math
from pathlib import Path
import tempfile

from probe_slot_pose import MIX, NAMES, junctions, slots, torch, vectors
from validate_arc_seeding import inspect

GAPS = (5e-7, 8e-7, 1.2e-6, 1.5e-6)


def cases():
    for gap, split, r in product(GAPS, (False, True), (1., 2.)):
        yield dict(cut=True, split=split, angle=0., q=[r, 6.], shift=7.-r-gap), gap


def run(row, path):
    spec, gap = row["spec"], row["gap"]
    p = slots.plan(spec, pose=True)
    t = p.initial_theta(dtype=torch.float64)
    v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)
    h = meta.handle
    volume, rates = slots.target(spec, spec["q"])
    x = v.detach()[:, 0]
    row.update(mesh=slots.measure(v.detach(), f, n.detach(), a), measured_gap=20.-float(x[x < 20.].max()),
               reference=slots.describe(slots.reference(spec, spec["q"]), volume),
               seeds=h.analytical_seeding_stats())
    p.export_step(t, path)
    row["direct"] = inspect(path, volume)
    path.write_bytes(h.export_step_bytes())
    row["retained"] = inspect(path, volume)
    for key, call in (("display", h.vertices_f32_bytes),
                      ("replay32", lambda: h.evaluate_frozen_f32_bytes(t.tolist()))):
        try:
            call()
            row[key] = "ok"
        except Exception as exc:
            row[key] = repr(exc)[:300]
    row["stale"] = []
    for new_gap in (1.01e-8, 9.9e-9, 0., -1e-8, -5e-7, -.01):
        edit = dict(gap=new_gap)
        row["stale"].append(edit)
        q = t.detach().clone()
        q[3] += gap-new_gap
        for key, fn in (("fresh", lambda: p.capture(q, circle_segments=48)),
                        ("replay", lambda: h.evaluate_frozen_f64_bytes(q.tolist())),
                        ("normals", lambda: h.evaluate_frozen_normals_f64_bytes(q.tolist()))):
            try:
                fn()
                edit[key] = "ok"
            except Exception as exc:
                edit[key] = repr(exc)[:240]
    row["corners"] = list(junctions(p, spec, t))
    # Compare all samples, including the closest generator and the
    # stationary stock. The two loops have distinct vertex IDs.
    r, span = spec["q"]
    local = v.detach()-v.new_tensor([10.+spec["shift"], 7.5, 0.])
    radial = local.clone()
    radial[:, 0] -= local[:, 0].clamp(-span/2, span/2)
    radial[:, 2] = 0.
    on_rim = (radial.norm(dim=1)-r).abs() < 1e-10
    expected = torch.zeros((4, len(v), 3), dtype=t.dtype)
    expected[0, on_rim] = radial[on_rim]/r
    expected[1, on_rim, 0] = .5*local[on_rim, 0].sign()
    expected[2, on_rim, 0] = -math.pi/180*local[on_rim, 1]
    expected[2, on_rim, 1] = math.pi/180*local[on_rim, 0]
    expected[3, on_rim, 0] = 1.
    row["stock_nodes"] = int((~on_rim).sum())
    row["velocity"] = [float((vectors(h.forward_velocities_bytes(i))-e).norm(dim=1).max())
                       for i, e in enumerate(expected)]
    slots.probe(row, p, t, volume, rates+[0., 0.], NAMES, MIX, steps=(gap*.05, gap*.025))


def collect(output):
    data = dict(**slots.header(), rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for spec, gap in cases():
            row = dict(spec=spec, gap=gap, ok=False)
            data["rows"].append(row)
            try:
                run(row, Path(tmp)/"narrow.step")
            except Exception as exc:
                row.update(error=repr(exc)[:400], ok=False)
            print(gap, spec["split"], spec["q"][0], row["ok"], row.get("error", ""), flush=True)
            output.write_text(json.dumps(data, allow_nan=False)+"\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    collect(parser.parse_args().output)
