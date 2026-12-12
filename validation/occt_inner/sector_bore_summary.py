"""Verify and summarize raw drilling comparisons including failed trials."""
import hashlib
import json
from pathlib import Path
import re
import sys

from fixture_summary import ROOT, text


def summarize(folder):
    result = {}
    for n in (64,65,66):
        sha = hashlib.sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()
        raw = json.loads((folder/f"sector_bores{n}.json").read_text())
        assert raw["environment"]["sha256"]["_dcad.pyd"]==sha
        rows = raw["cases"]
        assert len({(r["kind"],r["x"][3]) for r in rows})==len(rows)==12
        assert all(q["boundary"]["ok"] and q["step"]["ok"] for q in rows)
        assert all(q["ok"]==(n==66 or (n==65 and q["kind"]!="blind")) for q in rows)
        if n==64:
            assert all("inconsistent" in q["gradient"]["exception"] for q in rows if q["x"][3]==180)
        probes = [p for r in rows for p in r["gradient"].get("probes",[])]
        assert len(probes)==(112 if n==64 else 168)
        if n==66:
            assert all(p["ok"] for p in probes)
        result[n] = dict(sha256=sha,passes=sum(q["ok"] for q in rows),
            step_volume=max(q["step"]["error"]["volume_rel"] for q in rows),
            mesh_volume=max(q["mesh"]["error"]["volume_rel"] for q in rows),
            distance=max(q["boundary"][k]["max_mm"] for q in rows for k in ("forward","reverse")),
            max_scaled={k:max(max(p["relative"][k]) for p in probes)
                        for k in ("fresh","frozen","occt","formula","occt_fd")},
            floor=text(f"floor{n}.log"),rust=text(f"sector_rust{n}.log"))
    scope = json.loads((folder/"bore_scope66.json").read_text())
    assert scope["environment"]["sha256"]["_dcad.pyd"]==result[66]["sha256"]
    assert len(scope["cases"])==20 and all(q["ok"] for q in scope["cases"])
    topology = text("topo66.log")
    sections = re.split(r"^(\w+): \d+ faces",topology,flags=re.M)
    counts = {name:sum(map(int,re.findall(r"open=(\d+)",body)))
              for name,body in zip(sections[1::2],sections[2::2])}
    assert counts==dict(through=0,blind=0,bottom=0,counterbore=680,pair=0)
    assert "3 passed; 0 failed" in result[66]["rust"]
    assert "11 passed; 0 failed" in text("sector_arc66.log")
    result.update(raw=topology,unpaired=counts,arc=text("sector_arc66.log"),
                  control=text("sector_control65.log"))
    return result


if __name__=="__main__":
    out = Path(sys.argv[1])
    results = summarize(out.parent)
    out.write_text(json.dumps(results,indent=2,allow_nan=False)+"\n",encoding="utf8")
    for n in (64,65,66):
        print({k:v for k,v in results[n].items() if k not in ("floor","rust")})
