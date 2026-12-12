"""Confirm the renderer regression, exact independent solids and new controls."""
import json
from hashlib import sha256
from pathlib import Path
import sys

from fixture_summary import ROOT, collect, text


def results(folder,current):
    packages = {n:sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()
                for n in (5,64,66,current)}

    def read(label,n=current):
        data = json.loads((folder/f"{label}{n}.json").read_text())
        assert data["environment"]["sha256"]["_dcad.pyd"]==packages[n]
        return data

    def cases(label,count):
        rows = read(label)["cases"]
        assert len(rows)==count and all(q["ok"] for q in rows)
        return rows

    out = dict(packages=packages,trials={})
    for n in packages:
        rows = read("jar",n)["cases"]
        assert len({(q["rounded"],q["cut"],q["height"]) for q in rows})==len(rows)==8
        for q in rows:
            s = q["inspection"]
            assert abs(q["analytic"][0]-q["occt_volume"])<1e-6
            assert q["ok"]==(n==current or not q["cut"])
            if q["ok"]:
                assert s["solids"]==s["shells"]==s["bottom_faces"]==1 and s["valid"]
                assert not s["bottom_at_bore_radius"] and set(s["edge_uses"])=={"2"}
            else:
                assert s["bottom_faces"]==2 and s["bottom_at_bore_radius"]>0
                assert s["solids"]==0 and s["shells"]==1 and not s["valid"]
        out["trials"][n]=dict(passed=sum(q["ok"] for q in rows),
            bottom_faces=[q["inspection"]["bottom_faces"] for q in rows],
            solids=[q["inspection"]["solids"] for q in rows])
    rows = cases("jar",8)
    probes = [p for q in rows for p in q["gradient"]["probes"]]
    assert len(probes)==16 and all(p["ok"] for p in probes)
    out["geometry"] = dict(
        step_volume=max(q["step"]["error"]["volume_rel"] for q in rows),
        mesh_volume=max(q["mesh"]["error"]["volume_rel"] for q in rows),
        boundary_mm=max(q["boundary"][k]["max_mm"] for q in rows for k in ("to_native","to_ref")),
        gradients={k:max(max(p["relative"][k]) for p in probes)
                   for k in ("fresh","frozen","occt","formula","occt_fd")})
    fit = cases("jar_fit",4)
    assert len({(q["method"],tuple(q["start"])) for q in fit})==4
    assert all(q[k]["ok"] for q in fit if q["method"]=="dcad" for k in ("fit","edit"))
    out["recovery"] = {m:[max(q["error"][i] for q in fit if q["method"]==m)
                          for i in range(4)] for m in ("dcad","occt")}
    controls = {"sector_bores":12,"sector_limits":12,"bore_scope":20,"taper_motion":3}
    out["controls"] = {label:len(cases(label,c)) for label,c in controls.items()}
    repeat = read("step_repeat")
    assert repeat["shape_ok"] and repeat["bytes_ok"] and len(repeat["exports"])==32
    out["digest"] = repeat["exports"][0]
    return out


def chain(folder):
    summary = {}
    for n in (64,66,67,68):
        raw = json.loads((folder/f"chained_floor{n}.json").read_text())
        extension = ROOT/f"pkg{n}/dcad/_dcad.pyd"
        assert sha256(extension.read_bytes()).hexdigest()==raw["environment"]["sha256"]["_dcad.pyd"]
        rows = raw["cases"]
        assert [r["stage"] for r in rows]==[1,2,3]
        assert all(r["step"]["ok"] and r["boundary"]["ok"] for r in rows)
        for q in rows:
            assert q["ok"]==(n in [64,68] or q["stage"]==1)
        summary[n] = dict(passed=sum(q["ok"] for q in rows),
                          volumes=[q["mesh"]["moments"][0] for q in rows],
                          reference=[q["occt"] for q in rows],
                          errors=[q["mesh"]["error"]["volume_rel"] for q in rows],
                          bad_edges=[q["mesh"]["bad_directed_edges"] for q in rows])
        if n==68:
            probes = [p for q in rows for p in q["gradient"]["probes"]]
            assert len(probes)==24 and all(p["ok"] for p in probes)
            summary[n]["gradient"] = {k:max(max(p["relative"][k]) for p in probes)
                                      for k in ("fresh","frozen","occt","formula","occt_fd")}
    return summary


def axial(folder):
    out = {}
    for n in (66,68):
        raw = json.loads((folder/f"axial_floor{n}.json").read_text())
        extension = ROOT/f"pkg{n}/dcad/_dcad.pyd"
        assert sha256(extension.read_bytes()).hexdigest()==raw["environment"]["sha256"]["_dcad.pyd"]
        rows = raw["cases"]
        assert len({(q["upper"],q["angle"],q["floor"]) for q in rows})==len(rows)==18
        out[n] = {k:sum(q[k]["ok"] for q in rows) for k in ("step","mesh","boundary","gradient")}
        out[n]["passed"] = sum(q["ok"] for q in rows)
        if n==68:
            assert all(q["ok"] for q in rows)
            probes = [p for q in rows for p in q["gradient"]["probes"]]
            assert len(probes)==36 and all(p["ok"] for p in probes)
            out[n]["scaled"] = {k:max(max(p["relative"][k]) for p in probes)
                                for k in ("fresh","frozen","occt","formula","occt_fd")}
            out[n]["step_volume"] = max(q["step"]["error"]["volume_rel"] for q in rows)
    return out


if __name__=="__main__":
    out = Path(sys.argv[1])
    data = results(out.parent,68)
    data["trial"] = results(out.parent,67)
    data["chain"] = chain(out.parent)
    data["axial"] = axial(out.parent)
    data.update(collect(68))
    data["axial_test"] = text("jar_rust68.log")
    data["trial_axial_test"] = text("jar_rust67.log")
    data["chained_test"] = text("chain68.log")
    assert "4 passed; 0 failed" in data["chained_test"]
    trial = text("rust67.log")
    start = trial.index("---- d4_chained_counterbore stdout ----")
    data["trial_failure"] = trial[start:trial.index("failures:",start)]
    data["trial_errors"] = [line for line in trial.splitlines() if line.startswith("error")]
    for log in (data["axial_test"],text("rust68.log")):
        assert "hollow_neck_leaves_one_bottom_face_and_keeps_a_real_through_cut ... ok" in log
    assert "d4_chained_counterbore ... ok" in text("rust68.log")
    assert len(data["survey"]["operations"])==27
    out.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf8")
    print(data["cargo"],data["pytest"])
