"""Exercise both orders on the three existing parallel bore cohorts."""

import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import tempfile

import cadquery as cq
import numpy as np

from probe_bore_junctions import junctions, measure
from validate_blend_contact import inspect
from validate_bore_web import inputs, reference, SEED, CONFIRM
from validate_drilled_rounds import matrix, occt


def programs():
    for seed in (None, SEED, CONFIRM):
        for row in inputs(seed is not None, seed):
            for reverse in (False, True):
                x = row["x"].copy()
                if reverse:
                    x[4:7], x[9:12] = x[9:12], x[4:7]
                yield {**row, "x": x, "seed": seed, "reverse": reverse}


def walls(solid, args):
    scope, x, shift = args
    centers = np.array([x[5:7], x[10:12]])
    radii = np.array([x[4], x[9]])
    rotation = matrix([*x[:4], *x[7:9]])
    _, lengths, _ = junctions(*args)
    angles = np.zeros((2, 2))
    errors = []
    for e in solid.Edges():
        if e.geomType() != "CIRCLE":
            continue
        point = (np.array(e.arcCenter().toTuple())-shift) @ rotation
        distances = np.linalg.norm(centers-point[:2], axis=1)
        j = distances.argmin()
        if distances[j] > 1e-6:
            continue
        cap = int(point[2] > x[2]/2)
        errors.extend((abs(point[2]-cap*x[2]), distances[j], abs(e.radius()-radii[j])))
        angles[cap, j] += e.Length()/e.radius()
    return dict(support_mm=float(max(errors)), angle_rad=float(np.max(abs(angles-lengths/radii))))



def geometry(s, row):
    q = inspect(s, row, single=False)
    q.update(measure(s, row["scope"], row["x"], row["shift"]))
    q.update(walls(s, (row["scope"], row["x"], row["shift"])))
    q["ok"] = (q["ok"] and q["matches"] == [1, 1] and
               all(0 <= q[k] < 1e-6 for k in ("arc_mm", "center_mm", "endpoint_mm", "support_mm", "angle_rad")))
    return q


def assess(row, p, path, study):
    print(json.dumps(dict(**row, path=str(path))), file=p.stdin, flush=True)
    q = row["native"] = json.loads(p.stdout.readline())
    g = row["gap"]
    refusal = q["refusal"]
    if g > 0:
        return not refusal and not q["built"]
    if not refusal or "uncertified" not in refusal:
        return False
    if g == 0 or not study:
        return not q["built"]
    args = row["scope"], row["x"], row["shift"]
    row["expected"] = reference(*args)["mm3"]
    row["occt"] = geometry(occt(*args), row)
    if not q["built"] or q["step_error"]:
        return False
    row["step"] = geometry(cq.importers.importStep(str(path)).val(), row)
    t = q["shell"]
    row["boundary"] = (t["paired"] and t["shells"] == 1 and t["inner"] == [1, 1]
                       and t["reversed"] == 2 and not t["independent"]
                       and t["half_edges"] == 2*t["edges"]
                       and t["vertices"]-t["edges"]+t["faces"] == 2)
    for n in ("24", "48"):
        m = q[n]
        m["ok"] = (m["open"] == m["overused"] == m["unmatched"] == 0
                   and m["triangles"] == 2*m["unique"] and m["by_face_cos"] > 0
                   and abs(m["volume"]/row["expected"]-1) < .01)
    return (row["boundary"] and row["occt"]["ok"] and row["step"]["ok"]
            and q["24"]["ok"] and q["48"]["ok"])


def run(binary, output, study, generate=programs):
    header = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  cadquery=cq.__version__, study=study, sha256=hashlib.sha256(binary.read_bytes()).hexdigest())
    rows = []
    if output.exists():
        prev = json.loads(output.read_bytes())
        rows = prev.pop("rows")
        if prev != header:
            raise ValueError("changed build")
    with tempfile.TemporaryDirectory() as tmp, subprocess.Popen(
            [binary.resolve()], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True) as p:
        for i, row in enumerate(generate()):
            if i < len(rows):
                if any(rows[i][k] != v for k, v in row.items()):
                    raise ValueError("changed input")
                continue
            try:
                row["ok"] = assess(row, p, Path(tmp)/f"{i}.step", study)
            except Exception as exc:
                row.update(ok=False, error=repr(exc)[:280])
                if p.poll() is not None:
                    raise
            rows.append(row)
            f = output.with_suffix(".tmp")
            f.write_text(json.dumps(dict(**header, rows=rows), separators=(",", ":"), allow_nan=False)+"\n")
            f.replace(output)
            print(i, row["ok"], row.get("error", ""), flush=True)
        p.stdin.close()
        if p.wait() != 0:
            raise RuntimeError("native worker failed")
    return all(r["ok"] for r in rows)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("binary", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--study", action="store_true")
    args = parser.parse_args()
    raise SystemExit(0 if run(args.binary, args.output, args.study) else 1)
