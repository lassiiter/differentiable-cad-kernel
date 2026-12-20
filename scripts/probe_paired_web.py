"""Check contact of two expanded rims, including opposite-end controls."""
import argparse
import json
from pathlib import Path
import tempfile

import solidgrad as dc
from probe_paired_finishes import cases, cq, header, model, profile, reference, describe
from validate_bore_arrays import measure, valid

GAPS = (-.1, -1e-6, 0., 5e-9, 1e-7, 1e-5)


def attempt(row, path):
    s = row["spec"]
    p = model(s)
    t = p.initial_theta()
    q = t.tolist()
    if row["clear"]:
        ref = reference(s, q)
        row["reference"] = profile(ref, s, q, describe(ref, 1.)["volume"])
    try:
        p.export_step(t, path)
        shape = cq.importers.importStep(str(path)).val()
        row["step"] = profile(shape, s, q, row.get("reference", {}).get("volume", 1.))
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
    if not row["clear"]:
        return all(k+"_refusal" in row for k in ("export", "capture"))
    return ("step" in row and "mass" in row and valid(row["mesh"])
            and all(row[k]["valid"] and row[k]["solids"] == 1 and max(row[k]["profiles"]) < 1e-7
                    for k in ("step", "reference"))
            and row["step"]["kinds"] == row["reference"]["kinds"] and row["step"]["error"] < 1e-6
            and abs(row["mass"][0]/row["reference"]["volume"]-1.) < 1e-8)


def inputs():
    for s in cases():
        for gap in GAPS if s["caps"][1] else (-.1,):
            yield dict(spec=dict(s, centers=[[8., 7.], [12.35+gap, 7.]]), gap=gap,
                       clear=not s["caps"][1] or gap > 1e-8)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    data = dict(**header(), cadquery=cq.__version__, rows=[])
    with tempfile.TemporaryDirectory() as tmp:
        for i, row in enumerate(inputs()):
            data["rows"].append(row)
            try:
                attempt(row, Path(tmp)/f"{i}.step")
            except Exception as exc:
                row["error"] = repr(exc)[:400]
            print(i, passed(row), row.get("error", ""), flush=True)
            args.output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")
