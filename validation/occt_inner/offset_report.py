"""Validate shell offset failures, perforated recovery and regression evidence."""
from hashlib import sha256
import json
from pathlib import Path
import sys

from fixture_summary import ROOT, text
from offset_shells import CASES


def read(tag, n):
    data = json.loads((out.parent/f"{tag}{n}.json").read_text())
    digest = sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()
    assert data["environment"]["sha256"]["_dcad.pyd"] == digest
    return data


def summarize(data):
    rows = data["cases"]
    assert [r["kind"] for r in rows] == CASES
    return {r["kind"]: dict(step=r["step"]["ok"], valid=r["step"]["valid"],
                            shells=r["step"]["shells"], solids=r["step"]["solids"],
                            vectors=r["step"]["zero_vectors"], mesh=r["mesh"]["ok"],
                            bad=r["mesh"]["bad_directed_edges"],
                            volume=r["mesh"]["error"]["volume_rel"],
                            gradient=r["gradient"]["ok"], passed=r["ok"]) for r in rows}


def verified(rows):
    assert all(r["ok"] and r["step"]["solids"] == 1 and r["step"]["shells"] == 2 for r in rows)
    assert all(len({(p["i"], p["h"]) for p in r["gradient"]["probes"]}) == 6 for r in rows)
    probes = [q for r in rows for q in r["gradient"]["probes"]]
    assert all(p["ok"] for p in probes)
    return dict(stencils=len(probes),
                step=max(r["step"]["error"]["volume_rel"] for r in rows),
                mesh=max(r["mesh"]["error"]["volume_rel"] for r in rows),
                boundary=max(r["boundary"][k]["max_mm"] for r in rows for k in ("forward", "reverse")),
                gradient={k:max(max(p["relative"][k]) for p in probes) for k in probes[0]["relative"]})


if __name__ == "__main__":
    out = Path(sys.argv[1])
    before, after = [read("offset_shells", n) for n in (81, 82)]
    a, b = map(summarize, (before, after))
    holes = ["bore", "cut", "pair", "tube"]
    assert [a[k]["bad"] for k in holes] == [128, 796, 256, 796]
    assert all(not a[k]["valid"] and not a[k]["gradient"] for k in holes)
    assert all(b[k]["passed"] and b[k]["bad"] == 0 for k in holes)
    assert [r["x"] for r in before["cases"]] == [r["x"] for r in after["cases"]]
    assert {k for k in b if not b[k]["passed"]} == {"sphere", "torus"}
    assert b["sphere"]["solids"] == 2 and b["sphere"]["vectors"] == 2 and b["torus"]["vectors"] == 4
    stats = verified([r for r in after["cases"] if r["kind"] in holes])
    fit = read("offset_fit", 82)
    rows = fit["cases"]
    assert len({(q["method"], tuple(q["start"])) for q in rows}) == len(rows) == 4
    assert all(q["ok"] and q["spectrum"][-1] > 0 for q in rows)
    assert all(q["fit"]["ok"] and q["edit"]["ok"] for q in rows if q["method"] == "dcad")
    errors = {m: max(max(q["error"]) for q in rows if q["method"] == m) for m in ("dcad", "occt")}
    survey = json.loads(text("matrix82.json"))
    assert len(survey["operations"]) == 27 and all(r["ok"] for r in survey["operations"].values())
    assert survey["environment"]["sha256"]["_dcad.pyd"] == after["environment"]["sha256"]["_dcad.pyd"]
    test, unit = text("shelltest82.log"), text("shellunit82.log")
    assert "1 passed; 0 failed" in test and "10 passed; 0 failed" in unit
    result = dict(before=a, after=b, holes=stats, fit=errors, test=test, unit=unit, survey=survey)
    out.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf8")
    print(stats, errors)
