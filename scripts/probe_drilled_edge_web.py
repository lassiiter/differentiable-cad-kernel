"""Check perpendicular bore clearance to a shrinking cap after an exterior blend."""
import argparse
import json
from pathlib import Path
import tempfile

import solidgrad as dc
from probe_drilled_edges import cases, chain_cases, closed, cq, header, measure, model, profile, valid

GAPS = (-.1, -1e-6, 0., 5e-9, 1e-7, 1e-5, .001)


RADII = (.1, .01, .001, 1e-5, 1e-7, 0., -.01)


def limits():
    for s in chain_cases():
        if s["side"] != 0 or s["values"][2] != 1.:
            continue
        for gap in RADII:
            q = s["values"].copy()
            q[2] = q[1]-gap
            yield dict(spec=dict(s, values=q), gap=gap, corner=True)


def inputs(chain=False):
    for s in (chain_cases() if chain else cases()):
        if s["values"][-3] != 1.:
            continue
        for gap in GAPS:
            j = 1-s["side"] % 2
            xy = s["near"][:2]
            xy[j] += (1. if xy[j] == 0. else -1.)*(3.+gap)
            yield dict(spec=dict(s, xy=xy), gap=gap)


def run(row, path):
    s = row["spec"]
    p = model(s)
    t = p.initial_theta()
    q = t.tolist()
    target, _ = closed(s, q)
    try:
        p.export_step(t, path)
        row["step"] = profile(cq.importers.importStep(str(path)).val(), s, q, target)
    except dc.CadBuildError as exc:
        row["export_refusal"] = str(exc)
    try:
        v, f, n, a, _, meta = p.forward_with_normals(t, circle_segments=48, mesh_dtype=t.dtype,
                                                    retain_handle=True)
        row["mesh"] = measure(v.detach(), f, n.detach(), a)
        row["mass"] = meta.handle.plate_moments()
    except dc.CadBuildError as exc:
        row["capture_refusal"] = str(exc)


def passed(row):
    if "error" in row:
        return False
    if row["gap"] <= 1e-8:
        message = "collapses a corner" if row.get("corner") else "drilled opening"
        return all(message in row.get(k+"_refusal", "") for k in ("export", "capture"))
    step = row.get("step", {})
    return (step.get("valid", False) and step["solids"] == 1 and step["profile"] < 1e-7
            and step["error"] < 1e-6 and "mesh" in row and valid(row["mesh"])
            and abs(row["mass"][0]/step["volume"]-1.) < 1e-8)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    parser.add_argument("--chain", action="store_true")
    parser.add_argument("--corner", action="store_true")
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, row in enumerate(limits() if args.corner else inputs(args.chain)):
            data["rows"].append(row)
            try:
                run(row, Path(tmp)/f"{i}.step")
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            print(i, passed(row), row.get("error", ""), flush=True)
            args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
