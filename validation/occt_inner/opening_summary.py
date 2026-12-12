"""Verify the complete planar-opening experiment against the actual release binaries."""
from pathlib import Path
import hashlib
import json
import sys

from fixture_summary import collect, ROOT, text


def results(folder):
    data = collect(52)
    data["focused"] = text("window52.log")
    data["old_assertion"] = text("window51.log")
    data["topology"] = []
    for line in text("opening52.log").strip().splitlines():
        kind, *values, vol = line.split()
        count, edges, opened, requested, applied, faces, unmatched, euler = map(int,values)
        assert unmatched==0 and euler==2-2*count and faces==26+24*count
        assert requested==applied==edges and 2*edges+opened==2*(12+12*count)
        data["topology"].append(dict(kind=kind, holes=count, raw_edges=edges, open_half_edges=opened,
                                     requested=requested, applied=applied, rounded_faces=faces,
                                     rounded_unmatched=unmatched, rounded_euler=euler,
                                     signed_mesh_volume=float(vol)))
    assert len(data["topology"])==4
    assert len(data["survey"]["operations"])==27
    for name in ["polygonal_openings_keep_cap_topology_and_volume",
                 "polygonal_openings_measure_rounded_diagonal_clearance",
                 "each_decline_names_its_own_cause"]:
        assert name+" ... ok" in text("rust52.log")
    digest = {n: hashlib.sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()
              for n in [50,51,52]}
    data["packages"] = digest

    def read(label, count, n=52, failures=0):
        file = folder/f"{label}{n}.json"
        raw = json.loads(file.read_text(encoding="utf8"))
        assert raw["environment"]["sha256"]["_dcad.pyd"]==digest[n],file
        rows = raw.get("cases",raw.get("results"))
        assert len(rows)==count and sum(not r["ok"] for r in rows)==failures,file
        return rows

    baseline = read("openings",12,50,6)
    assert all(r["ok"]==(r["route"] is None) for r in baseline)
    read("openings",12,51)
    grad51 = read("opening_grad",6,51,1)
    assert next(r for r in grad51 if not r["ok"])["kind"]=="triangle"
    old_fields = read("opening_fields",6,51,6)
    data["controls"] = {name:len(read(name,count)) for name,count in [
        ("mixed_fields",3),("chord_fields",6),("pocket_fields",3),("bore_fields",5)]}
    geo = read("openings",24)
    expected = {(k,a) for k in ("rectangle","boolean","pair","triangle","pentagon","skew")
                for a in (None,"fillet","fillet_edges","edge_blend")}
    assert {(r["kind"],r["route"]) for r in geo}==expected
    raw = read("opening_clearance",12,52,2)
    assert all(r["name"]=="height" for r in raw if not r["ok"])
    clearance = read("opening_limits",12)
    for r in clearance:
        if r["margin"]>0:
            geo.append(r)
        else:
            assert not r["occt"]["ok"] and all(not r[k]["ok"] for k in ["step","mesh"])
    fits = read("opening_fit",6)
    assert len({(r["method"],tuple(r["start"])) for r in fits})==6
    for r in fits:
        if r["method"]!="occt":
            for k in ("fit","edit"):
                assert r[k]["ok"]
                geo.append(r[k])
    data["fit_max_mm"] = {k:max(max(r["error_mm"]) for r in fits if r["method"]==k)
                          for k in ["rectangle","boolean","occt"]}
    data["shape"] = dict(count=len(geo),
        max_step_mm=max(r["boundary"][k]["max_mm"] for r in geo for k in ("to_ref","from_ref")),
        max_tolerance_mm=max(r["boundary"]["imported"]["max_mm"] for r in geo),
        errors={stage:{m:max(r[stage]["error"][m] for r in geo)
                       for m in ["volume_rel","area_rel","center_mm","covariance_mm2"]}
                for stage in ["step","mesh"]})
    for n in (51,52):
        resolution = read("opening_resolution",7,n,5)
        assert [r["segments"] for r in resolution if r["ok"]]==[160,192]
        assert [r["segments"] for r in resolution if r["scaled"]["fresh"]>=1e-6]==[256]
    grad = read("opening_grad",6)
    assert all(len(r["probes"])==12 for r in grad)
    data["gradient_max"] = {k:max(max(p["relative"][k]) for r in grad for p in r["probes"])
                            for k in ["formula","occt","occt_fd","fresh","frozen"]}
    def fields(rows):
        assert all(len(r["probes"])==14 for r in rows)
        return dict(samples=sum(r["samples"] for r in rows), corners=sum(r["corners"] for r in rows),
                    max_mm=max(r["max_mm"] for r in rows), max_normal=max(r["max_normal"] for r in rows),
                    errors={k:[max(p["absolute"][k][i] for r in rows for p in r["probes"])
                               for i in (0,1)] for k in ["fresh","analytic","frozen"]})
    updated = read("opening_fields",6)
    angled = read("polygon_fields",6)
    assert len({(r["kind"],r["rotate_first"]) for r in updated+angled})==12
    data["initial_fields"] = fields(old_fields)
    data["fixed_fields"] = fields(updated)
    data["all_fields"] = fields(updated+angled)
    return data


if __name__=="__main__":
    out = Path(sys.argv[1])
    summary = results(out.parent)
    out.write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n",encoding="utf8")
    print({k:v for k,v in summary.items() if k not in ["restored","survey","focused","old_assertion"]})
