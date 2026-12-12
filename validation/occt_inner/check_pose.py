"""Verify the composed-pose reports together, preserving timing failures."""

import json
import re

from summarize import ROOT, rust


def load(key):
    return json.loads((ROOT/f"{key}.json").read_text(encoding="utf8"))


def pytest(name):
    text = (ROOT/name).read_text(encoding="utf8")
    lines = text.strip().splitlines()
    return dict(result=lines[-1], assertions=[
        line for line in lines if re.match(r"^(?:> +assert|E +assert|FAILED |tests/.*AssertionError)", line)])


def main():
    data = load("pose18")
    report = dict(environment=data["environment"], cargo=rust("rust18.log"),
                  pytest=pytest("pytest18solo.log"))
    concurrent = ROOT/"pytest18.log"
    if concurrent.exists():
        report["concurrent"] = pytest(concurrent.name)
    required = {"pose18": 8, "pose_normals18": 2, "pose_occt18": 8, "matrix18": 27,
                "disk18": 4, "ruling18": 12, "revolve18": 9}
    counts = {}
    for key, n in required.items():
        run = load(key)
        assert run["environment"] == data["environment"]
        rows = run.get("cases", run.get("operations"))
        if isinstance(rows, dict):
            rows = list(rows.values())
        counts[key] = sum(r["ok"] for r in rows)
        assert len(rows) == counts[key] == n
    report["passed_cases"] = counts
    checks = load("pose_occt18")["cases"]
    assert set(checks) == set(data["cases"])
    for key, v in checks.items():
        assert v["x"] == data["cases"][key]["x"]
        assert len(v["checks"]) == 2 and len(data["cases"][key]["grad"]["checks"]) == 4
        for c in v["checks"]:
            assert len(c["fd"]) == 10 and all(len(row) == 5 for row in c["fd"])
    report["occt"] = {k: dict(
        failures_per_step=[sum(len(v["checks"][i][k]["failures"]) for v in checks.values())
                           for i in range(2)],
        worst=max(c[k]["worst"] for v in checks.values() for c in v["checks"]))
        for k in ("48", "96", "256", "combined")}
    report["max_ratio"] = {mode: max(c["max_ratio"] for r in data["cases"].values()
                                      for c in r["grad"]["checks"] if c["mode"] == mode)
                           for mode in ("fresh", "frozen")}
    print(report["occt"], report["max_ratio"])
    print(report["cargo"]["passed"], report["cargo"]["failed"], report["pytest"])
    (ROOT/"tests18.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf8")
    assert not report["cargo"]["errors"] and not report["cargo"]["failed"]
    assert report["cargo"]["passed"] >= 981 and report["pytest"]["result"].startswith("28 passed")


if __name__ == "__main__":
    main()
