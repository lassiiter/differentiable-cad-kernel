"""Require the complete slot regression series including rejected trials."""
import json
from hashlib import sha256
from pathlib import Path
import sys

from fixture_summary import ROOT, collect, text
from offset_report import verified
from port_report import stats


def archive(stem):
    return json.loads((out.parent/(stem+".json")).read_text(encoding="utf8"))


def read(label, n):
    row = archive(label+str(n))
    key = row["environment"]["sha256"]["_dcad.pyd"]
    assert key == (digest if n == 94 else history["packages"][str(n)])
    return row["cases"]


def fields(cases):
    assert len(cases) == 6
    p = [q for r in cases.values() for q in r["probes"]]
    assert len(p) == 48 and not any("exception" in q for q in p)
    return dict(nodes=sum(r["counts"][0] for r in cases.values()),
                normals=sum(r["counts"][1] for r in cases.values()),
                failures=sum(not q["ok"] for q in p),
                max_velocity=[max(q["maxima"][i] for q in p) for i in (0, 1)],
                max_projection=[max(q["projection_error"][i] for q in p) for i in (0, 1)])


if __name__ == "__main__":
    out = Path(sys.argv[1])
    history = archive("notch_history93")
    digest = sha256((ROOT/"pkg94/dcad/_dcad.pyd").read_bytes()).hexdigest()
    assert "generator beyond the tool" in history["logs"]["91"]
    assert "degenerate triangle" in history["logs"]["92"]
    assert "2 passed; 0 failed" in history["logs"]["93"]
    assert history["rust"]["failed_tests"] == ["merge::tests::merged_solid_survives_another_boolean"]
    trials = {}
    for n in (91, 92, 93, 94):
        r = read("port_notch", n)
        trials[n] = stats(r)
        assert trials[n]["ok"] == {91:0, 92:1, 93:2, 94:2}[n]
        assert all(v["gradient"]["ok"] == (n >= 92) for v in r.values())
    cases = read("port_notch", 94)
    extra = read("notch_sweep", 94)
    for row in extra.values():
        assert [c["n"] for c in row["counts"]] == [128, 192]
        assert all(c["flat"] == c["remote"] == 0 and c["min_area"] > 1e-12 for c in row["counts"])
    results = stats({**cases, **extra})
    assert results["ok"] == 6 and results["probes"] == 48 and results["failed_probes"] == 0
    old, new = [read("notch_fields", n) for n in (93, 94)]
    for k in new:
        assert new[k]["x"] == old[k]["x"] and new[k]["counts"] == old[k]["counts"]
        assert not old[k]["ok"] and new[k]["ok"]
    before, after = map(fields, (old, new))
    assert before["max_velocity"][0] > .49 and not after["failures"]
    assert max(after["max_velocity"]+after["max_projection"]) < 1e-6
    control = read("notch_tangent", 94)
    assert [len(v["folded"]) for v in control] == [0, 1]
    assert control[1]["folded"][0]["endpoints"] == [[12.,20.,3.], [12.,20.,7.]]
    assert all(r["valid"] and abs(r["volume"]-r["exact"]) < 1e-8 for r in control)
    print(results, before, after, flush=True)
    ports = stats(read("ports", 94))
    assert ports["ok"] == 20 and ports["failed_probes"] == 0
    shells = verified(read("offset_shells", 94))
    assert shells["stencils"] == 54
    fit = read("port_fit", 94)
    assert len({(q["method"], tuple(q["start"])) for q in fit}) == len(fit) == 4
    assert all(q["ok"] and q["spectrum"][-1] > 0 for q in fit)
    logs = [text(f"{k}94.log") for k in ("merget", "port_test")]
    assert "1 passed; 0 failed" in logs[0] and "2 passed; 0 failed" in logs[1]
    incidence = text("incidence94.log")
    for i in range(3):
        for label, free in (("solid", 16), ("hollow", 32)):
            line, = [s for s in incidence.splitlines() if s.startswith(f"{label}{i} ")]
            assert line.endswith(f"free={free} groups={free//2} same={free//2}")
    regression = collect(94)
    assert len(regression["survey"]["operations"]) == 27
    print(regression["cargo"], regression["pytest"])
    report = dict(trials=trials, results=results, fields_before=before, fields_after=after,
                  ports=ports, offsets=shells, logs=logs, incidence=incidence, regression=regression)
    out.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf8")
