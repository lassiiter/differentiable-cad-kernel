"""Require pocket coverage, gradients, controls and explicit discrepancy cases."""
import json
from pathlib import Path
import sys

from fixture_summary import collect, text


def summary(folder, n):
    data = collect(n)
    data["focused"] = text(f"round{n}.log")
    assert "pocket_roundovers_preserve_floors_and_shoulders ... ok" in text(f"rust{n}.log")
    assert len(data["survey"]["operations"]) == 27
    digest = data["survey"]["environment"]["sha256"]["_dcad.pyd"]

    def cases(label, count, exceptions=0):
        obj = json.loads((folder/f"{label}{n}.json").read_text(encoding="utf8"))
        assert obj["environment"]["sha256"]["_dcad.pyd"] == digest, label
        rows = obj.get("cases", obj.get("results"))
        assert len(rows) == count and sum(not r["ok"] for r in rows) == exceptions, label
        return rows

    scope = cases("bore_scope", 20, 3)
    assert {r["kind"] for r in scope if not r["ok"]} == {"rectangle"}
    assert {r["route"] for r in scope if not r["ok"]} == {"fillet", "edge_blend", "fillet_edges"}
    limits = cases("pocket_limits", 15, 1)
    failed = next(r for r in limits if not r["ok"])
    assert failed["name"]=="floor" and failed["gap"]==0. and failed["occt"]["ok"]
    assert all("at the pocket floor" in failed[k]["exception"] for k in ["step","mesh"])
    data["floor_collapse"] = failed
    grids = cases("pocket_fields", 3)
    assert [r["samples"] for r in grids]==[7294, 7294, 14588]
    assert all(len(r["probes"]) == 2*len(r["x"]) for r in grids)
    data["field_errors"] = {k: [max(p["absolute"][k][i] for r in grids for p in r["probes"])
                                 for i in range(2)] for k in ("fresh","frozen","analytic")}
    data["field_samples"] = sum(r["samples"] for r in grids)
    data["field_corners"] = sum(r["corners"] for r in grids)
    data["field_nominal"] = {k: max(r[k] for r in grids) for k in ["max_mm","max_normal"]}
    if n >= 50:
        rotated = cases("pocket_pose", 3)
        assert [r["x"][-2] for r in rotated] == [1.9, 2., 2.1]
        assert all(r["samples"]==7294 and len(r["probes"])==14 for r in rotated)
        assert all(abs(r["jac"][1][-1]) > 1e-8 for r in rotated)
        data["pose_errors"] = {k: [max(p["absolute"][k][i] for r in rotated for p in r["probes"])
                                   for i in range(2)] for k in ("fresh","frozen","analytic")}
    cases("bore_boolean_before", 1)
    cases("bore_grad", 3)
    fits = cases("pocket_fit", 4)
    assert len({(r["method"],tuple(r["start"])) for r in fits})==4
    data["fit_mm"] = {k: max(max(r["error_mm"]) for r in fits if r["method"]==k)
                      for k in ["dcad", "occt"]}
    geometry = [r for r in scope if r["ok"]]+[r for r in limits if r["gap"]>0]
    geometry.extend(r["geometry"] for r in fits if r["method"]=="dcad")
    data["gradients"] = {}
    for label in ["pocket_sharp","pocket_grad","pocket_floor"]:
        rows = cases(label, 3, int(n==49 and label=="pocket_floor"))
        geometry.extend(r for r in rows if r["ok"])
        if label=="pocket_floor":
            assert [r["x"][-1] for r in rows]==[1.9,2.,2.1]
            if n==49:
                data["lost_frame"] = rows[1]["grad"]["exception"]
                assert "TopologyChangedError" in data["lost_frame"]
                rows = [rows[0], rows[2]]
        else:
            assert [r["kind"] for r in rows]==["top","bottom","counter"]
        probes = [q for r in rows for q in r["grad"]["probes"]]
        assert len(probes)==2*sum(len(r["x"]) for r in rows)
        data["gradients"][label] = dict(probes=len(probes), scaled_max={
            k: max(max(q["relative"][k]) for q in probes)
            for k in ["fresh","frozen","occt","formula","occt_fd"]})
    assert all(r["ok"] for r in geometry)
    data["geometry"] = dict(count=len(geometry),
        max_distance_mm=max(r["boundary"][k]["max_mm"] for r in geometry for k in ("to_ref","from_ref")),
        max_imported_tol_mm=max(r["boundary"]["imported"]["max_mm"] for r in geometry),
        max_error={k: {metric: max(r[k]["error"][metric] for r in geometry)
                       for metric in ["volume_rel","area_rel","center_mm","covariance_mm2"]}
                   for k in ["step","mesh"]})
    return data


if __name__ == "__main__":
    out = Path(sys.argv[1])
    result = summary(out.parent, int(sys.argv[2]))
    print({k:v for k,v in result.items() if k not in ["survey","restored","focused","floor_collapse"]})
    out.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf8")
