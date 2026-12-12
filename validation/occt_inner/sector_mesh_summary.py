"""Check every trial, version and case before reporting sector mesh convergence."""
import hashlib
import json
from pathlib import Path
import sys

from fixture_summary import ROOT, collect, text


def check(folder,n):
    versions = (62,n)
    packages = {k:hashlib.sha256((ROOT/f"pkg{k}/dcad/_dcad.pyd").read_bytes()).hexdigest()
                for k in versions}
    def read(label,count,k=n):
        data = json.loads((folder/f"{label}{k}.json").read_text(encoding="utf8"))
        assert data["environment"]["sha256"]["_dcad.pyd"] == packages[k]
        rows = data["cases"]
        assert len(rows)==count
        assert k==62 or all(q["ok"] for q in rows)
        return rows

    summary = dict(packages=packages,resolution={},fields={})
    for k in versions:
        rows = read("sector_resolution",8,k)
        assert [q["request"] for q in rows]==[32,79,128,192,256,384,512,768]
        assert all(q["step"]["ok"] and q["closed"] and len(q["probes"])==10 for q in rows)
        assert len({r["digest"] for r in rows})==1
        assert all(q["ok"]==(k!=62 or q["request"]==192) for q in rows)
        if k==62:
            assert all(q["vertices"]==772 for q in rows)
        else:
            assert all(a["relative"]>b["relative"] for a,b in zip(rows,rows[1:-1]))
            assert rows[-1]["relative"]==rows[-2]["relative"]
        summary["resolution"][k]=dict(vertices=[q["vertices"] for q in rows],
            volume_error=[q["relative"] for q in rows],digest=rows[0]["digest"],
            polygon=max(abs(q["volume"]-q["exact_polygon"]) for q in rows),
            derivative=max(abs(u-v) for q in rows for u,v in zip(q["native"],q["gradient"])),
            fd=max(p["error"] for q in rows for p in q["probes"]))
    assert len({r["digest"] for r in summary["resolution"].values()})==1

    for label in ["sector_sparse","sector_fields"]:
        rows = read(label,10)
        assert len({(q["kind"],q["x"][3]) for q in rows})==10
        assert all(q["unique"]==q["normal_count"]==q["expected_normals"]
                   and q["expected"]==q["positions"] and len(q["probes"])==10 for q in rows)
        summary["fields"][label] = dict(positions=sum(q["positions"] for q in rows),
            normals=sum(q["normal_count"] for q in rows),
            corner=max(q["corner_error"] for q in rows),
            gradients={k:[max(p["absolute"][k][i] for q in rows for p in q["probes"])
                          for i in (0,1)] for k in ("fresh","frozen","analytic")})
    sectors = read("sectors",25)
    assert all(len(q["gradient"]["probes"])==10 for q in sectors)
    summary["regular"] = {k:max(q[k]["error"]["volume_rel"] for q in sectors)
                          for k in ("mesh","step")}
    summary["limits"] = [q["x"][3] for q in read("sector_limits",12)]
    fits = read("sector_fit",4)
    assert len({(r["method"],tuple(r["start"])) for r in fits})==4
    summary["fits"] = [max(q["error"][i] for q in fits if q["method"]=="dcad") for i in range(5)]
    return summary


if __name__=="__main__":
    out = Path(sys.argv[1])
    n = 63
    data = check(out.parent,n)
    data.update(collect(n))
    data["motion"] = text(f"transport{n}.log")
    assert len(data["survey"]["operations"])==27
    for log in [data["motion"],text(f"rust{n}.log")]:
        assert "partial_turn_transports_material_angles_and_their_pullbacks ... ok" in log
    out.write_text(json.dumps(data,indent=2,allow_nan=False)+"\n",encoding="utf8")
    print(data["cargo"],data["pytest"])
