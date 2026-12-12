"""Recheck archived OCCT round trips and native regressions."""
import json
from hashlib import sha256
from pathlib import Path
import re
import sys

from fixture_summary import ROOT, text
from offset_report import verified

if __name__ == "__main__":
    out = Path(sys.argv[1])
    def read(key):
        return json.loads((out.parent/(key+".json")).read_text())

    old = read("void_exchange87")["cases"]
    cur = read("void_exchange88")
    rows = cur["cases"]
    assert set(old) == set(rows) == {"block", "sphere", "cylinder", "torus", "bore", "multiple", "mixed"}
    assert {k for k in old if not old[k]["ok"]} == {"multiple", "mixed"}
    assert [old[k]["zero_vectors"] for k in ("multiple", "mixed")] == [2, 4]
    assert all(not old[k]["valid"] for k in ("multiple", "mixed"))
    for k, r in rows.items():
        assert old[k]["expected"] == r["expected"]
        assert r["shells"] == r["expected_shells"] and r["ok"] and r["valid"]
        assert r["solids"] == 1 and r["zero_vectors"] == 0
        actual = (ROOT/"void_exchange88"/(k+".step")).read_bytes()
        assert sha256(actual).hexdigest() == r["digest"]
    assert rows["multiple"]["shells"] == 3 and rows["mixed"]["shells"] == 4
    assert abs(rows["mixed"]["moments"][0]/read("mixed_void87")["expected"]-1) < 1e-10
    maxima = {field:max(row["error"][field] for row in rows.values()) for field in rows["block"]["error"]}
    maxima["boundary_mm"] = max(row[d]["max_mm"] for row in rows.values() for d in ("forward", "reverse"))
    survey = json.loads(text("matrix88.json"))
    assert len(survey["operations"]) == 27 and all(r["ok"] for r in survey["operations"].values())
    offsets = read("offset_shells88")
    digest = sha256((ROOT/"pkg88/dcad/_dcad.pyd").read_bytes()).hexdigest()
    assert all(d["environment"]["sha256"]["_dcad.pyd"] == digest for d in (cur, offsets, survey))
    logs = {name:text(name+".log") for name in ("exchange87", "exchange88", "step88", "voidref88")}
    for name, log in logs.items():
        assert "test result: ok." in log and "FAILED" not in log and not re.search(r"^error:", log, re.M), name
    units = sum(map(int, re.findall(r"test result: ok\. (\d+) passed", logs["step88"])))
    assert "box_with_spherical_void_preserves_periodic_boundary ... ok" in logs["step88"]
    assert "2 passed; 0 failed" in logs["voidref88"]
    stats = verified(offsets["cases"])
    assert stats["stencils"] == 54
    print(maxima, units, stats, flush=True)
    result = dict(maxima=maxima, logs=logs, step_tests=units, offsets=stats, survey=survey)
    out.write_text(json.dumps(result, allow_nan=False, indent=2)+"\n", encoding="utf8")
