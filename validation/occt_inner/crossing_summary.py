"""Cross-check native hashes, analytic controls, trial failures and final regressions."""
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

from fixture_summary import ROOT, collect, text


def read(label,n):
    data = json.loads((out.parent/f"{label}{n}.json").read_text())
    assert data["environment"]["sha256"]["_dcad.pyd"] == hashes[n]
    return data


def stats(rows):
    passed = {k:sum(q[k]["ok"] for q in rows) for k in ["step","mesh","boundary","gradient"]}
    probes = [p for q in rows for p in q["gradient"].get("probes",[])]
    return dict(checks=passed, passed=sum(q["ok"] for q in rows),
                step=max(r["step"]["error"]["volume_rel"] for r in rows),
                area=max(r["step"]["error"]["area_rel"] for r in rows),
                mesh=max(r["mesh"]["error"]["volume_rel"] for r in rows),
                tolerance=max(r["boundary"]["tolerances"]["max_mm"] for r in rows),
                distance=max(r["boundary"][k]["max_mm"] for r in rows for k in ("forward","reverse")),
                bad_edges=max(r["mesh"]["bad_directed_edges"] for r in rows),
                min_area=min(r["mesh"]["min_area"] for r in rows),
                probe_count=len(probes), failed_probes=sum(not p["ok"] for p in probes),
                scaled={k:max(max(p["relative"][k]) for p in probes)
                        for k in ("fresh","frozen","occt","formula","occt_fd")})


def report():
    data = dict(hashes=hashes, stages={}, topology={}, motion={}, projection={}, controls={})
    keys = {("tube","outer"),("tube","inner"),("tube","start"),("disk","outer"),
            ("blind","outer"),("blind","inner"),("blind","start")}
    for n,count in enumerate([0,0,0,4,5,7],70):
        rows = read("sector_crossing",n)["cases"]
        assert len(rows)==7 and {(q["kind"],q["rim"]) for q in rows} == keys
        assert all(q["step"]["valid"] and q["step"]["solids"]==1 and q["x"][3]==90 for q in rows)
        summary = stats(rows)
        data["stages"][n] = summary
        assert summary["passed"]==count
        if n >= 71:
            assert summary["checks"]["step"]==summary["checks"]["boundary"]==7
        if n == 75:
            assert summary["probe_count"]==98 and not summary["failed_probes"]
            assert all(len({(p["i"],p["h"]) for p in r["gradient"]["probes"]})==14 for r in rows)
    for n in (70,71,72,75,76):
        log = text(f"crossdiag{n}.log")
        open_edges = list(map(int,re.findall(r"^rim=.* open=(\d+)",log,re.M)))
        assert len(open_edges)==6
        if n>=72:
            assert not any(open_edges)
        data["topology"][n] = dict(open=open_edges,log=log)
    shifted = text("shift73.log")
    assert "rim=0 z=5 faces=12 vertices=904" in shifted
    data["perturbation"] = shifted
    for n in (72,73,74):
        r = read("crossing_motion",n)
        assert r["ok"]==(n>72)
        assert sum(s["changed"] for s in r["rows"])==(365 if n==72 else 0)
        data["motion"][n] = dict(worst=max(s["error"] for s in r["rows"]),
            projected=max(abs(q["fresh"]-q["autograd"]) for q in r["projections"]))
    for n in (74,75):
        rows = read("crossing_projection",n)["cases"]
        assert len(rows)==2 and all(r["ok"]==(n==75) for r in rows)
        points = [p for r in rows for p in r["points"]]
        assert len(points)==12
        data["projection"][n] = {k:max(p[k] for p in points) for k in ("max_abs","fd_error")}
    wide = read("crossing_wide",75)["cases"]
    assert len(wide)==14
    data["wide"]={}
    for angle,count in [(180,3),(227.5,4)]:
        rows = [q for q in wide if q["x"][3]==angle]
        assert {(q["kind"],q["rim"]) for q in rows}==keys
        summary = stats(rows)
        assert summary["passed"]==count
        data["wide"][angle]=summary
    return data


if __name__ == "__main__":
    out = Path(sys.argv[1])
    hashes = {n:sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()
              for n in range(70,77)}
    data = report()
    for label, count in [("stepped_bore",4), ("jar",8), ("sector_bores",12)]:
        for n in (75,76):
            rows = read(label,n)["cases"]
            assert len(rows)==count and all(q["ok"] for q in rows)
            data["controls"][f"{label}{n}"]=count
    for n in (75,76):
        rows = read("crossing_flips",n)["cases"]
        data[f"flips{n}"] = [[r["flat"],r["inverted"]] for r in rows]
    assert data["flips75"] == [[1,0],[0,1],[0,1],[0,1]]
    data["trial_rust"] = text("rust75.log").split("---- merge::tests::merged_solid_survives_another_boolean stdout ----")[1].split("Running tests")[0][:950]
    data["merge"] = text("merge_test76.log")
    assert "1 passed; 0 failed" in data["merge"]
    data["survey75"] = json.loads(text("matrix75.json"))
    assert len(data["survey75"]["operations"]) == 27
    assert data["survey75"]["environment"]["sha256"]["_dcad.pyd"] == hashes[75]
    assert all(r["ok"] for r in data["survey75"]["operations"].values())
    data["current"] = {}
    for n in (76,):
        rows = read("sector_crossing",n)["cases"] + read("crossing_wide",n)["cases"]
        assert len(rows)==len({(q["kind"],q["rim"],q["x"][3]) for q in rows})==21
        data["current"][n] = stats(rows)
        assert all(q["step"]["solids"]==q["step"]["shells"]==1 for q in rows)
    assert data["flips76"]==[[0,0]]*4
    assert data["current"][76]["passed"]==21
    assert data["current"][76]["probe_count"]==294
    assert not data["current"][76]["failed_probes"]
    assert all(len({(p["i"],p["h"]) for p in q["gradient"]["probes"]})==14 for q in rows)
    fits = read("crossing_fit",76)["cases"]
    assert len({(r["method"],tuple(r["start"])) for r in fits})==len(fits)==4
    assert all(r["ok"] for r in fits)
    assert all(r["edit"]["ok"] and r["fit"]["ok"] for r in fits if r["method"]=="dcad")
    data["recovery"] = {m:[max(q["error"][i] for q in fits if q["method"]==m)
                           for i in range(7)] for m in ("dcad","occt")}
    data.update(collect(76))
    assert "interrupted_sector_rails_do_not_keep_the_original_chart ... ok" in text("rust76.log")
    assert "merged_solid_survives_another_boolean ... ok" in text("rust76.log")
    assert len(data["survey"]["operations"])==27
    out.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf8")
    print(data["cargo"],data["pytest"],data["current"])
