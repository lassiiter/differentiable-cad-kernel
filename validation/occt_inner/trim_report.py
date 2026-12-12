"""Gate short-arc, cap projection and material field regressions."""
from hashlib import sha256
import json
from pathlib import Path
import sys

from crossing_summary import stats
from fixture_summary import ROOT, rust, text

FOLDER = Path(__file__).resolve().parents[2]/"docs/results/occt_inner/fixtures"


def read(label, n):
    data = json.loads((FOLDER/f"{label}{n}.json").read_text())
    assert data["environment"]["sha256"]["_dcad.pyd"] == hashes[n]
    return data["cases"]


def key(r):
    return r["kind"], r["rim"], tuple(r["x"]), r["reverse"]


def summarize(rows):
    checks = [p for row in rows for p in row["probes"]]
    assert all(len({(p["parameter"], p["h"]) for p in r["probes"]}) == 14 for r in rows)
    missing = [p for p in checks if "exception" in p]
    assert all("non-bijective" in p["exception"] for p in missing)
    complete = [p for p in checks if "exception" not in p]
    for q in complete:
        assert q["ok"] == (max(q["projection_error"] + q["maxima"]) < 1e-6)
    return dict(cases=len(rows), passed=sum(p["ok"] for p in checks),
                ambiguous=len(missing), failed=sum(not p["ok"] for p in complete),
                samples=[sum(r["counts"][i] for r in rows) for i in (0, 1)],
                pointwise=[max(q["maxima"][i] for q in complete) for i in (0, 1)],
                projected=[max(q["projection_error"][i] for q in complete) for i in (0, 1)])


def report():
    data = dict(hashes=hashes, controls={}, builds={})
    inputs = read("sector_crossing", 77) + read("crossing_wide", 77)
    assert len(set(map(key, inputs))) == 21
    expected = {(key(r), n) for r in inputs for n in (96, 192, 256)}
    for label, build, counts in [("trim_fields", 77, (240, 642, 0)),
                                 ("trim_corners", 77, (816, 12, 54)),
                                 ("trim_incident", 78, (882, 0, 0))]:
        rows = read(label, build)
        assert len(rows) == 63 and {(key(r), r["segments"]) for r in rows} == expected
        result = summarize(rows)
        assert tuple(result[k] for k in ("passed", "ambiguous", "failed")) == counts
        data[label] = result
        if label == "trim_corners":
            for r in rows:
                for p in r["probes"]:
                    if "exception" in p:
                        assert r["kind"] == "disk" and r["x"][3] == 180
                    elif not p["ok"]:
                        assert (r["kind"], r["rim"]) == ("blind", "start")
                        assert p["parameter"] in ("bore", "x", "y")
                        assert max(p["maxima"]) < 1e-6 and p["projection_error"][0] >= 1e-6
    local = read("trim_local", 77)
    blind = [r for r in local if r["kind"] == "blind"]
    assert len(blind) == 2 and len(local) == 14
    for row in blind:
        x, y, z = row["xyz"]
        assert max(abs(y), abs(z)) < 1e-9
        assert all(g == [0., 0., 0.] for g in row["native"])
        d = x-9.5
        assert abs(d*d-.72) < 1e-9
        for v, dx in zip(row["fd"], [.9/d, 1., -.3/d]):
            assert abs(v[0]-dx) < 1e-7
    data["base_nodes"] = blind
    for n in (77, 78):
        controls = {}
        for label, count in [("sector_bores", 12), ("jar", 8), ("stepped_bore", 4)]:
            rows = read(label, n)
            assert len(rows) == count and all(r["ok"] for r in rows)
            controls[label] = count
        flips = read("crossing_flips", n)
        assert [(r["flat"], r["inverted"]) for r in flips] == [(0, 0)]*4
        data["controls"][n] = controls
        data["builds"][n] = text(f"projected{n}.log")
    assert "native=0 expected=-1.06066" in data["builds"][77]
    assert "1 passed; 0 failed" in data["builds"][78]
    checks = read("crossing_field", 78)
    assert set(map(key, checks)) == set(map(key, inputs)) and len(checks) == 21
    assert all(q["ok"] and len(q["stencils"]) == 2 for q in checks)
    data["radius_reverse"] = max(p["worst"]["native_to_fresh"] for r in checks for p in r["stencils"])
    rows = read("sector_crossing", 78) + read("crossing_wide", 78)
    assert sorted(map(key, rows)) == sorted(map(key, inputs))
    assert all(r["ok"] and r["step"]["solids"] == r["step"]["shells"] == 1 for r in rows)
    data["integrated"] = stats(rows)
    assert data["integrated"]["probe_count"] == 294 and not data["integrated"]["failed_probes"]
    fits = read("crossing_fit", 78)
    assert len({(r["method"], tuple(r["start"])) for r in fits}) == len(fits) == 4
    assert all(r["ok"] for r in fits)
    assert all(r["edit"]["ok"] and r["fit"]["ok"] for r in fits if r["method"] == "dcad")
    data["recovery"] = {m: [max(q["error"][i] for q in fits if q["method"] == m)
                             for i in range(7)] for m in ("dcad", "occt")}
    data["survey77"] = json.loads(text("matrix77.json"))
    assert data["survey77"]["environment"]["sha256"]["_dcad.pyd"] == hashes[77]
    assert len(data["survey77"]["operations"]) == 27
    assert all(r["ok"] for r in data["survey77"]["operations"].values())
    data["cargo77"] = rust("rust77.log")
    assert data["cargo77"]["groups"] and not data["cargo77"]["failed"] and not data["cargo77"]["errors"]
    data["survey"] = json.loads(text("matrix78.json"))
    assert len(data["survey"]["operations"]) == 27
    assert data["survey"]["environment"]["sha256"]["_dcad.pyd"] == hashes[78]
    assert all(r["ok"] for r in data["survey"]["operations"].values())
    data["cargo"] = rust("rust78.log")
    assert data["cargo"]["groups"] and not data["cargo"]["failed"] and not data["cargo"]["errors"]
    last = read("last_meridian", 78)
    assert len(last) == 6 and all(r["step"]["ok"] and r["mesh"]["ok"] and r["boundary"]["ok"] for r in last)
    assert [r["ok"] for r in last] == [False, True, True, True, True, True]
    failure = last[0]["gradient"]["exception"]
    assert "correspondence" in failure
    data["last_meridian"] = dict(passed=5, first_failure=failure)
    assert "blind_cut_projects_both_intersections_to_the_opposite_cap ... ok" in text("rust78.log")
    return data


if __name__ == "__main__":
    hashes = {n: sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()
              for n in (77, 78)}
    summary = report()
    Path(sys.argv[1]).write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n", encoding="utf8")
    for name, item in summary.items():
        if len(str(item)) < 800:
            print(name, item)
