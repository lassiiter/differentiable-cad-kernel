"""Retain the predicted coarse-mesh misses as well as the passing grid."""
import hashlib
import json
from math import radians, sin
from pathlib import Path
import sys

from fixture_summary import ROOT, collect, text
from sector_mesh_summary import check


def heights(folder):
    output = {}
    for k in (63,64):
        digest = hashlib.sha256((ROOT/f"pkg{k}/dcad/_dcad.pyd").read_bytes()).hexdigest()
        by_count = output[k] = dict(sha256=digest)
        for name,n in [("sector_height",79),("sector_tall",83)]:
            data = json.loads((folder/f"{name}{k}.json").read_text())
            assert data["environment"]["sha256"]["_dcad.pyd"]==digest
            cases = data["cases"]
            assert data["segments"]==n and len(cases)==len({(r["kind"],r["x"][3]) for r in cases})==25
            assert all(r["step"]["ok"] and [q["height"] for q in r["rows"]]==[1,2,5] for r in cases)
            samples = [q for r in cases for q in r["rows"]]
            polygon = []
            for case in cases:
                u = radians(case["x"][3])/n
                loss = 1-sin(u)/u
                for q in case["rows"]:
                    polygon.append(abs(q["volume_rel"]-loss))
                    assert q["closed"] and q["min_area"]>1e-12
                    assert q["absolute"]<1e-8 and q["gradient"]<1e-6
                    assert q["triangles"]==2*q["vertices"]-4
                    has_height = k==64 or q["height"]==1
                    assert (q["vertices"]==q["expected"])==has_height
                    assert q["ok"]==(has_height and loss<.001)
            assert max(polygon)<1e-8
            by_count[n] = dict(passed=sum(q["ok"] for q in samples),
                counts=sum(q["vertices"]==q["expected"] for q in samples),
                step_passed=sum(r["step"]["ok"] for r in cases),
                worst_volume=max(q["volume_rel"] for q in samples),
                predicted_error=max(polygon), min_area=min(q["min_area"] for q in samples),
                property_delta=max(q["absolute"] for q in samples),
                gradient_delta=max(q["gradient"] for q in samples))
    return output


def poses(folder,digest):
    out = {}
    for label in ("sector_pose","sector_pose_fine"):
        raw = json.loads((folder/f"{label}64.json").read_text())
        assert raw["environment"]["sha256"]["_dcad.pyd"]==digest
        rows = raw["cases"]
        assert len({(q["kind"],q["x"][0]) for q in rows})==len(rows)==15
        assert all(q[k]["ok"] for q in rows for k in ("step","mesh","boundary"))
        out[label] = dict(steps=raw["steps"],passed=sum(q["ok"] for q in rows),
            step_volume=max(q["step"]["error"]["volume_rel"] for q in rows),
            boundary=max(q["boundary"][k]["max_mm"] for q in rows for k in ("forward","reverse")))
        if label=="sector_pose":
            assert all("matching tolerance" in q["gradient"]["exception"] for q in rows)
            continue
        probes = [p for q in rows for p in q["gradient"]["probes"]]
        assert len(probes)==150 and all(p["ok"] for p in probes)
        out[label]["gradient"] = {k:max(max(p["relative"][k]) for p in probes)
                                  for k in ("fresh","frozen","formula","occt","occt_fd")}
    return out


if __name__=="__main__":
    out = Path(sys.argv[1])
    data = check(out.parent,64)
    data["height"] = heights(out.parent)
    data["pose"] = poses(out.parent,data["packages"][64])
    data.update(collect(64))
    data["pytest_first_run"] = text("pytest64first.log")
    data["motion"] = text("transport64.log")
    assert len(data["survey"]["operations"])==27
    for log in [data["motion"],text("rust64.log")]:
        assert "partial_turn_transports_material_angles_and_their_pullbacks ... ok" in log
    out.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf8")
    print(data["cargo"],data["pytest"])
