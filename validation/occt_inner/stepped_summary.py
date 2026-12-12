"""Verify the intermediate failure and current evidence at each layer."""
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

from fixture_summary import ROOT, collect, text


def read(label, n):
    raw = json.loads((out.parent/f"{label}{n}.json").read_text())
    assert raw["environment"]["sha256"]["_dcad.pyd"] == hashes[n]
    return raw["cases"]


def trial(n):
    rows = read("stepped_bore", n)
    assert len(set((q["bottom"], q["wide_first"]) for q in rows)) == len(rows) == 4
    for q in rows:
        assert q["sharp"]["ok"]
        assert q["fillet"]["ok"] == (n == 70 or not q["wide_first"])
        assert q["gradient"]["ok"] == (n != 68 or q["wide_first"])
        assert q["ok"] == (q["fillet"]["ok"] and q["gradient"]["ok"])
    probes = [p for q in rows for p in q["gradient"]["probes"]]
    assert len(probes) == 48
    changed = sum(not p[side]["same_faces"] for p in probes for side in ("minus","plus"))
    assert changed == (18 if n == 68 else 0)
    assert {p["i"] for p in probes if not p["ok"]} == ({1,5} if n == 68 else set())
    if n == 70:
        assert all(q["gradient"]["vertices"] == 1451 for q in rows)
        volumes = [q["gradient"]["mesh"][0] for q in rows]
        assert max(volumes)-min(volumes) < 1e-10
    valid = [q[k] for q in rows for k in ("sharp","fillet") if q[k]["ok"]]
    assert all(g["step"]["solids"] == g["step"]["shells"] == 1 and
               g["mesh"]["bad_directed_edges"] == 0 for g in valid)
    return dict(passed=sum(q["ok"] for q in rows),
                fillets=sum(q["fillet"]["ok"] for q in rows),
                gradients=sum(q["gradient"]["ok"] for q in rows),
                probes=len(probes), failed_probes=sum(not p["ok"] for p in probes),
                geometry_passes=len(valid), changed_face_arrays=changed,
                max_step_relative=max(g["step"]["error"]["volume_rel"] for g in valid),
                max_mesh_relative=max(g["mesh"]["error"]["volume_rel"] for g in valid),
                max_boundary_mm=max(g["boundary"][k]["max_mm"] for g in valid
                                    for k in ("to_ref","to_native")),
                scaled={k:max(max(p["relative"][k]) for p in probes)
                        for k in ("frozen","fresh","occt","formula","occt_fd")})


def topology(name, count, result):
    log = text(name+".log")
    section = log[log.index("counterbore:"):].split("\nbottom:")[0]
    assert sum(map(int,re.findall(r"open=(\d+)",section))) == count
    assert result in section
    return dict(open=count, log=log)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    hashes = {n:sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()
              for n in (68,69,70)}
    data = dict(hashes=hashes, builds={n:trial(n) for n in hashes},
                topology={k:topology(k,n,f) for k,n,f in [
                    ("topo68",680,"352/352"), ("topo69",0,"692/692"),
                    ("order69",564,"InnerLoops"), ("topo70",0,"692/692"),
                    ("order70",0,"692/692")]},
                rust_trial=text("step_test69.log"), rust_final=text("step_test70.log"),
                controls={})
    assert data["rust_trial"].count("bad=564/1388") == 2
    assert data["rust_final"].count("bad=0/1388") == 4
    for label, total in [("chained_floor",3), ("sector_bores",12), ("bore_scope",20), ("jar",8)]:
        rows = read(label,70)
        assert len(rows) == total and all(r["ok"] for r in rows)
        data["controls"][label] = total
    data.update(collect(70))
    assert "annular_floors_keep_reciprocal_twins ... ok" in text("rust70.log")
    assert len(data["survey"]["operations"]) == 27
    out.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
    print(data["hashes"][70], data["builds"], data["cargo"], data["pytest"])
