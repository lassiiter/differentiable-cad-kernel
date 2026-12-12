"""Reconcile raw CAD, material, topology and stencil results with each tested binary."""
import hashlib
import json
from pathlib import Path
import sys

from fixture_summary import collect, ROOT, text


def results(folder, n):
    data = collect(n)
    assert len(data["survey"]["operations"]) == 27
    data["focused"] = text(f"window{n}.log")
    assert f"{3 if n == 54 else 4} passed; 0 failed" in data["focused"]
    if n == 57:
        assert "rotated_cut_keeps_split_cap_edges_without_slivers ... ok" in text(f"rust{n}.log")
    assert "polygonal_openings_retain_dense_corner_samples ... ok" in text(f"rust{n}.log")
    data["topology"] = []
    for line in text(f"opening{n}.log").strip().splitlines():
        kind, *values, vol = line.split()
        count, edges, opened, requested, applied, faces, unmatched, euler = map(int, values)
        assert unmatched == opened == 0 and euler == 2-2*count and faces == 26+24*count
        assert requested == applied == edges == 12+12*count
        data["topology"].append(dict(kind=kind, holes=count, raw_edges=edges, open_half_edges=opened,
                                     requested=requested, applied=applied, rounded_faces=faces,
                                     rounded_unmatched=unmatched, rounded_euler=euler,
                                     signed_mesh_volume=float(vol)))
    assert {(r["kind"],r["holes"]) for r in data["topology"]} == {
        (k,i) for k in ("sketch","boolean") for i in (1,2)}
    digest = {i: hashlib.sha256((ROOT/f"pkg{i}/dcad/_dcad.pyd").read_bytes()).hexdigest()
              for i in [52,53,n]}
    data["packages"] = digest

    def read(label, count, version=n, failures=0):
        file = folder/f"{label}{version}.json"
        raw = json.loads(file.read_text(encoding="utf8"))
        assert raw["environment"]["sha256"]["_dcad.pyd"] == digest[version], file
        rows = raw.get("cases", raw.get("results"))
        assert len(rows) == count and sum(not r["ok"] for r in rows) == failures, file
        return rows

    data["convergence"] = {}
    for version in [52,53,n]:
        rows = read("opening_resolution",7,version,5 if version == 52 else 4)
        assert [r["segments"] for r in rows if r["ok"]] == ([160,192] if version == 52 else [160,192,256])
        assert [r["segments"] for r in rows if r["scaled"]["fresh"] >= 1e-6] == (
            [256] if version == 52 else [])
        data["convergence"][version] = rows[-1]
    data["replay"] = {}
    for version in [53,n]:
        rows = read("opening_stencil",2,version,2)
        assert [r["n"] for r in rows] == [192,256]
        for r in rows:
            assert [p["h"] for p in r["probes"]] == [1e-3,1e-4,5e-5,1e-5]
            for p in r["probes"]:
                assert p["scaled"]["fresh"] < 1e-6
                for side in [p["lo"],p["hi"]]:
                    if p["h"] == 1e-3:
                        assert not p["ok"] and "matching tolerance" in side["exception"]
                    else:
                        assert p["ok"] and not side["changed"]
                        assert side["unique"] == side["vertices"] == r["vertices"]
        small = [p for r in rows for p in r["probes"] if p["h"] <= 1e-4]
        sides = [p[k] for p in small for k in ("lo","hi")]
        data["replay"][version] = dict(max_mm=max(s["max_mm"] for s in sides),
            changed_triangles=[min(s["changed_triangles"] for s in sides),
                               max(s["changed_triangles"] for s in sides)],
            scaled={k:max(p["scaled"][k] for p in small) for k in ("fresh","frozen")})

    def gradients(rows):
        probes = [q for r in rows for q in r["probes"]]
        assert len(probes) == len(rows)*12 and all(q["ok"] for q in probes)
        return {k:max(max(p["relative"][k]) for p in probes)
                for k in ["formula","occt","occt_fd","fresh","frozen"]}

    data["sharp"] = {}
    for version in [52,n]:
        slivers = int(version in (52,54))
        sharp = read("opening_sharp",4,version,slivers)
        assert {(r["pair"],r["rotate_first"]) for r in sharp} == {
            (p,b) for p in (False,True) for b in (False,True)}
        for r in sharp:
            shape = r["shape"]
            assert shape["step"]["ok"] and shape["boundary"]["ok"] and r["gradient"]["ok"]
            assert not shape["mesh"]["bad_directed_edges"]
            if not r["ok"]:
                assert r["rotate_first"] and not r["pair"] and shape["mesh"]["min_area"] < 1e-12
        data["sharp"][version] = dict(min_area=min(r["shape"]["mesh"]["min_area"] for r in sharp),
            errors=gradients([r["gradient"] for r in sharp]))
    turns = read("opening_turn",44,failures=8 if n == 54 else 0)
    assert len({(r["pair"],r["rotate_first"],r["angle"]) for r in turns}) == 44
    assert all(r["step"]["ok"] and r["boundary"]["ok"] for r in turns)
    failed = [r for r in turns if not r["ok"]]
    assert all(r["min_area64"] < 1e-12 and r["rotate_first"] and not r["pair"] for r in failed)
    data["rotation_sweep"] = dict(failed_angles=[r["angle"] for r in failed],
        bad_edges=sum(r["mesh"]["bad_directed_edges"] for r in turns),
        min_area=min(r["min_area64"] for r in turns),
        max_boundary_mm=max(r["boundary"][k]["max_mm"] for r in turns for k in ("to_ref","from_ref")),
        volume_rel=max(r["mesh"]["error"]["volume_rel"] for r in turns))
    data["controls"] = {name:len(read(name,count)) for name,count in [
        ("mixed_fields",3),("chord_fields",6),("pocket_fields",3),("bore_fields",5)]}
    geo = read("openings",24)
    expected = {(k,a) for k in ("rectangle","boolean","pair","triangle","pentagon","skew")
                for a in (None,"fillet","fillet_edges","edge_blend")}
    assert {(r["kind"],r["route"]) for r in geo} == expected
    for r in read("opening_limits",12):
        if r["margin"] > 0:
            geo.append(r)
        else:
            assert not r["occt"]["ok"] and all(not r[k]["ok"] for k in ["step","mesh"])
    fits = read("opening_fit",6)
    assert len({(r["method"],tuple(r["start"])) for r in fits}) == 6
    for r in fits:
        if r["method"] != "occt":
            for k in ("fit","edit"):
                assert r[k]["ok"]
                geo.append(r[k])
    data["fit_max_mm"] = {k:max(max(r["error_mm"]) for r in fits if r["method"] == k)
                          for k in ["rectangle","boolean","occt"]}
    assert len(geo) == 36
    data["shape"] = dict(count=len(geo),
        max_step_mm=max(r["boundary"][k]["max_mm"] for r in geo for k in ("to_ref","from_ref")),
        max_tolerance_mm=max(r["boundary"]["imported"]["max_mm"] for r in geo),
        errors={stage:{m:max(r[stage]["error"][m] for r in geo)
                       for m in ["volume_rel","area_rel","center_mm","covariance_mm2"]}
                for stage in ["step","mesh"]})
    data["gradient_max"] = gradients(read("opening_grad",6))
    rows = read("opening_fields",6) + read("polygon_fields",6)
    assert len({(r["kind"],r["rotate_first"]) for r in rows}) == 12
    assert all(len(r["probes"]) == 14 for r in rows)
    data["fields"] = dict(samples=sum(r["samples"] for r in rows), corners=sum(r["corners"] for r in rows),
        max_mm=max(r["max_mm"] for r in rows), max_normal=max(r["max_normal"] for r in rows),
        errors={k:[max(p["absolute"][k][i] for r in rows for p in r["probes"])
                   for i in (0,1)] for k in ["fresh","analytic","frozen"]})
    return data


if __name__ == "__main__":
    out = Path(sys.argv[1])
    summary = results(out.parent, int(sys.argv[2]))
    out.write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n", encoding="utf8")
    print({k:v for k,v in summary.items() if k not in [
        "restored","survey","focused","convergence","packages","topology"]})
