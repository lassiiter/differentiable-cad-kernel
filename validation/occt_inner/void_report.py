"""Verify the bidirectional void checks and retain failed intermediate trials."""
from hashlib import sha256
from pathlib import Path
import json
import re
import sys

from fixture_summary import ROOT, collect, text
from offset_report import summarize, verified


def read(tag, n):
    data = json.loads((out.parent/f"{tag}{n}.json").read_text())
    digest = data["environment"]["sha256"]["_dcad.pyd"]
    if n == 86:
        assert sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest() == digest
    else:
        assert digest == "6ded4a7a88a3f27ea2dbbf972b3d0dd1df42d997b8fd35afe43c8872599f3514"
    return data


def imports(log, refs):
    pattern = r"occt (\w+) cavities=(\d+) exact=(\S+) mesh=(\S+) frozen=(\S+)"
    rows = {}
    for name, cavities, volume, mesh, frozen in re.findall(pattern, log):
        ref = refs[name]
        assert int(cavities) == ref["oriented_shells"] == ref["shells"]-1
        assert ref["voids"] == 1 and abs(float(volume)/ref["volume"]-1) < 1e-10
        rows[name] = dict(mesh_rel=abs(float(mesh)/ref["volume"]-1),
                          frozen_rel=abs(float(frozen)/ref["volume"]-1))
    assert len(rows) == len(refs) == 6
    return rows


if __name__ == "__main__":
    out = Path(sys.argv[1])
    first, last = [read("offset_shells", n) for n in (83, 86)]
    a, b = map(summarize, (first, last))
    assert {k for k in a if not a[k]["passed"]} == {"torus"}
    assert all(r["step"] and r["vectors"] == 0 for r in a.values())
    assert [r["x"] for r in first["cases"]] == [r["x"] for r in last["cases"]]
    stats = verified(last["cases"])
    assert stats["stencils"] == 54
    assert all(r["valid"] and r["bad"] == r["vectors"] == 0 for r in b.values())
    fits = read("offset_fit", 86)["cases"]
    assert len({(q["method"], tuple(q["start"])) for q in fits}) == len(fits) == 4
    assert all(q["ok"] and q["spectrum"][-1] > 0 for q in fits)
    assert all(q["fit"]["ok"] and q["edit"]["ok"] for q in fits if q["method"] == "dcad")
    errors = {m:max(max(q["error"]) for q in fits if q["method"] == m) for m in ("dcad", "occt")}
    resolutions = [read("torus_resolution", n)["cases"] for n in (83, 86)]
    for rows in resolutions:
        assert [r["request"] for r in rows] == [64, 96, 128, 192, 256]
        assert all(r["polygon_relative"] < 1e-10 for r in rows)
    assert resolutions[0][2]["covariance_mm2"] > .05 > resolutions[1][2]["covariance_mm2"]
    for old, new in zip(*resolutions):
        assert new["volume_relative"] <= old["volume_relative"]
        assert new["covariance_mm2"] <= old["covariance_mm2"]
    ref_cases = read("void_reference", 86)["cases"]
    assert ref_cases == read("void_reference", 83)["cases"]
    refs = {q["kind"]:q for q in ref_cases}
    logs = {key:text(key+".log") for key in ("voidtest83", "voidtest84", "voidref84", "voidref86")}
    assert "torus got 1.664" in logs["voidtest83"] and "1 passed; 0 failed" in logs["voidtest84"]
    assert "1 failed" in logs["voidref84"] and "2 passed; 0 failed" in logs["voidref86"]
    old, new = [imports(logs["voidref"+str(n)], refs) for n in (84, 86)]
    assert {k for k in old if max(old[k].values()) >= .001} == {"bore"}
    assert all(max(row.values()) < .001 for row in new.values())
    result = dict(before=a, after=b, maxima=stats, recovery=errors, logs=logs,
                  before_import=old, after_import=new)
    print(stats, errors, max(max(r.values()) for r in new.values()), flush=True)
    regression = collect(86)
    assert len(regression["survey"]["operations"]) == 27
    print(regression["cargo"], regression["pytest"])
    result["regression"] = regression
    out.write_text(json.dumps(result, allow_nan=False, indent=2)+"\n", encoding="utf8")
