"""Require unchanged geometry and stencils, then summarize the pointwise fix."""
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

from fixture_summary import ROOT, text
from crossing_summary import stats


def report(out):
    digest = sha256((ROOT/"pkg77/dcad/_dcad.pyd").read_bytes()).hexdigest()

    def read(label, n=77):
        data = json.loads((out.parent/f"{label}{n}.json").read_text())
        if n == 77:
            assert data["environment"]["sha256"]["_dcad.pyd"] == digest
        return data["cases"]

    def key(row):
        return row["kind"], row["rim"], row["reverse"], tuple(row["x"])

    data = dict(sha256=digest)
    old, new = [read("crossing_field", n) for n in [76, 77]]
    assert len(old) == len(new) == len({key(r) for r in new}) == 21
    assert [(key(r), r["nodes"]) for r in old] == [(key(r), r["nodes"]) for r in new]
    for label, rows in [("before", old), ("after", new)]:
        assert all([q["h"] for q in r["stencils"]] == [1e-4, 5e-5] for r in rows)
        probes = [q for r in rows for q in r["stencils"]]
        data[label] = dict(nodes=sum(r["nodes"] for r in rows),
                           passed=sum(q["ok"] for q in probes),
                           failures=[sum(r["stencils"][i]["mismatch_count"] for r in rows)
                                     for i in range(2)],
                           mismatch=max(q["max_norm"] for q in probes),
                           drift=max(q["point_drift"] for q in probes),
                           vjp=max(q["worst"]["native_to_fresh"] for q in probes))
    assert data["before"]["failures"] == [108, 108] and not data["before"]["passed"]
    assert data["after"]["failures"] == [0, 0] and data["after"]["passed"] == 42
    rows = read("sector_crossing") + read("crossing_wide")
    assert sorted(map(key, rows)) == sorted(map(key, new))
    assert all(r["step"]["solids"] == r["step"]["shells"] == 1 for r in rows)
    assert all(len({(p["i"], p["h"]) for p in r["gradient"]["probes"]}) == 14 for r in rows)
    data["integrated"] = stats(rows)
    assert data["integrated"]["passed"] == 21 and not data["integrated"]["failed_probes"]
    fits = read("crossing_fit")
    assert len({(r["method"], tuple(r["start"])) for r in fits}) == len(fits) == 4
    assert all(r["ok"] for r in fits)
    assert all(r["edit"]["ok"] and r["fit"]["ok"] for r in fits if r["method"] == "dcad")
    data["recovery"] = {m: [max(q["error"][i] for q in fits if q["method"] == m)
                             for i in range(7)] for m in ("dcad", "occt")}
    data["focused_test"] = text("trimfinal77.log")
    assert "1 passed; 0 failed" in data["focused_test"]
    data["sweep"] = text("trimsweep77.log")
    rows = re.findall(r"h=([\d.]+) node=\d+ fresh=([\d.]+) replay=([\d.]+)", data["sweep"])
    assert len(rows) == 20
    data["acceleration"] = {h: [max(float(q[i]) for q in rows if q[0] == h) for i in (1, 2)]
                            for h in sorted(set(q[0] for q in rows))}
    return data


if __name__ == "__main__":
    result = Path(sys.argv[1])
    summary = report(result)
    result.write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n", encoding="utf8")
    print({k: v for k, v in summary.items() if k not in ("sweep", "focused_test")})
