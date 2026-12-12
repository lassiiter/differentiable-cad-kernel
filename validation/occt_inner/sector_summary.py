"""Verify the partial-turn trials, cross-checking binary identity and completeness."""
import hashlib
import json
from pathlib import Path
import sys

from fixture_summary import ROOT, collect, text


def results(folder):
    versions = [58,60,61,62]
    sha = {n:hashlib.sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()
           for n in versions}

    def read(label,n):
        file = folder/f"{label}{n}.json"
        raw = json.loads(file.read_text(encoding="utf8"))
        assert raw["environment"]["sha256"]["_dcad.pyd"] == sha[n], file
        return raw

    def cases(label,n,count,misses=0):
        r = read(label,n)["cases"]
        assert len(r)==count and sum(not x["ok"] for x in r)==misses, (label,n)
        return r

    def errors(rows):
        probes = [q for r in rows for q in r["probes"]]
        assert len(probes)==10*len(rows) and all(q["ok"] for q in probes)
        return {k:max(max(p["relative"][k]) for p in probes)
                for k in ["fresh","frozen","formula","occt","occt_fd"]}

    output = dict(packages=sha,profiles={},sweeps={},limits={},fields={},fits={})
    for n in versions:
        r = read("step_profiles",n)["cases"]
        assert len({(q["name"],q["angle"]) for q in r})==len(r)==12
        assert all(len(q["exports"])==8 and q["step"]["valid"] for q in r)
        assert all(q["step"]["ok"]==(n!=58 or q["angle"]==360.) for q in r)
        changed = sum(len(set(q["exports"]))>1 for q in r)
        assert (changed > 0) == (n==60)
        output["profiles"][n] = dict(repeated_hash_failures=changed,
            passing_properties=sum(q["step"]["ok"] for q in r),
            volume_rel=max(q["step"]["error"]["volume_rel"] for q in r))
        baseline = n in (58,60)
        rows = cases("sectors",n,10 if baseline else 25,10 if baseline else 0)
        assert len({(q["kind"],tuple(q["x"]),q["reverse"]) for q in rows})==len(rows)
        checks = {k:sum(q[k]["ok"] for q in rows) for k in ["mesh","step","boundary","gradient"]}
        output["sweeps"][n] = checks
        if baseline:
            assert checks["step"]==(0 if n==58 else 10) and checks["gradient"]==0
            continue
        assert all(q["step"]["valid"] and q["step"]["solids"]==q["step"]["shells"]==1
                   and q["mesh"]["min_area"]>1e-12 and not q["mesh"]["bad_directed_edges"]
                   for q in rows)
        checks.update(max_mm=max(q["boundary"][k]["max_mm"] for q in rows for k in ("from_ref","to_ref")),
            tolerance_mm=max(q["boundary"]["tolerance"]["max_mm"] for q in rows),
            gradients=errors([q["gradient"] for q in rows]),
            properties={k:{m:max(q[k]["error"][m] for q in rows)
                           for m in ("volume_rel","area_rel","center_mm","covariance_mm2")}
                        for k in ["mesh","step"]})
        fields = cases("sector_fields",n,10)
        assert all(q["expected"]==q["positions"] and q["expected_normals"]==q["normal_count"]==q["unique"]
                   and len(q["probes"])==10 for q in fields)
        output["fields"][n] = dict(points=sum(q["positions"] for q in fields),
            corners=sum(q["normal_count"] for q in fields),
            pos_mm=max(q["pos_mm"] for q in fields), combined=max(q["corner_error"] for q in fields),
            absolute={k:[max(p["absolute"][k][i] for q in fields for p in q["probes"]) for i in (0,1)]
                      for k in ("fresh","frozen","analytic")})
        fit = cases("sector_fit",n,4)
        assert len({(r["method"],tuple(r["start"])) for r in fit})==4
        assert all(r[k]["ok"] for r in fit if r["method"]=="dcad" for k in ("fit","edit"))
        output["fits"][n] = {m:[max(r["error"][i] for r in fit if r["method"]==m) for i in range(5)]
                              for m in ("dcad","occt")}
        limits = cases("sector_limits",n,12,5 if n==61 else 0)
        assert all(r["step"]["ok"] and r["mesh"]["ok"] for r in limits)
        failed = [r["x"][3] for r in limits if not r["ok"]]
        if n==61:
            assert failed==[.01,.1,1.,359.999,359.9999]
        output["limits"][n] = dict(failed=failed,
            volume_rel=max(r["step"]["error"]["volume_rel"] for r in limits),
            angle_fd=max(abs(d-r["gradient"]["native"][3]) for r in limits if r["ok"]
                         for p in r["gradient"]["probes"] for d in p["fd"]))
    repeat = read("step_repeat",62)
    assert repeat["shape_ok"] and repeat["bytes_ok"] and len(repeat["exports"])==32
    assert repeat["exports"]==read("step_repeat",58)["exports"]
    output["full_turn"] = dict(digest=repeat["exports"][0],
        rulings=len(cases("rulings",62,12)), revolved=len(cases("revolved",62,9)),
        taper=errors(cases("taper_motion",62,3)))
    dense = [q for rows in read("dense_fd",62)["cases"].values() for q in rows]
    assert len(dense)==9 and all(r["ok"] for r in dense)
    return output


if __name__=="__main__":
    out = Path(sys.argv[1])
    data = results(out.parent)
    data.update(collect(62))
    assert len(data["survey"]["operations"])==27
    data.update(first_test=text("revolve60.log"), updated_test=text("revolve61.log"),
                forward_reverse=text("transport62.log"))
    assert "test_revolve_rectangle_90_degrees ... FAILED" in data["first_test"]
    assert "15 passed; 0 failed" in data["updated_test"]
    for case in ["partial_turn_transports_material_angles_and_their_pullbacks","test_revolve_rectangle_90_degrees"]:
        assert case+" ... ok" in text("rust62.log")
    out.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf8")
    print(data["cargo"],data["pytest"])
