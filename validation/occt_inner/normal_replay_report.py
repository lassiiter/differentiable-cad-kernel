"""Check the last-meridian repro, geometric replay and complete field matrix."""
from hashlib import sha256
import json
from pathlib import Path
import sys

from crossing_summary import stats
from fixture_summary import ROOT, collect, text
from trim_report import key, summarize


def verify(out):
    def digest(n):
        return sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()

    def read(label, n):
        data = json.loads((out.parent/f"{label}{n}.json").read_text())
        assert data["environment"]["sha256"]["_dcad.pyd"] == digest(n)
        return data["cases"]

    before, after = [read("last_meridian", n) for n in (79, 81)]
    assert len(before) == len(after) == len(set(map(key, before))) == 6
    assert list(map(key, before)) == list(map(key, after))
    assert [r["ok"] for r in before] == [False, True, True, True, True, True]
    assert all(r["ok"] and r["step"]["solids"] == r["step"]["shells"] == 1 for r in after)
    assert all(len({(q["i"], q["h"]) for q in r["gradient"]["probes"]}) == 14 for r in after)
    fields = summarize([r["fields"] for r in after])
    integrated = stats(after)
    assert fields["passed"] == integrated["probe_count"] == 84
    assert not integrated["failed_probes"]
    evidence = text("replay_normals81.log")
    assert "2 passed; 0 failed" in evidence
    failures = [p for p in before[0]["fields"]["probes"] if not p["ok"]]
    assert len(failures) == 2 and all(p["mismatches"] == [0, 585] for p in failures)
    assert all(q["ok"] for r in after for q in r["fields"]["probes"])

    old, current = [read("trim_incident", n) for n in (79, 81)]
    assert len(current) == len(old) == 63
    assert [(key(r), r["segments"], r["counts"]) for r in old] == [
        (key(r), r["segments"], r["counts"]) for r in current]
    summary = summarize(current)
    assert summary["passed"] == 882
    assert all(r["ok"] for r in current)
    result = collect(81)
    assert len(result["survey"]["operations"]) == 27
    for name in ("clipped_normals_use_rebuilt_faces_in_capture_order",
                 "last_meridian_replays_after_station_permutation",
                 "blind_cut_projects_both_intersections_to_the_opposite_cap",
                 "clipped_rim_follows_endpoint_through_second_order"):
        assert f"{name} ... ok" in text("rust81.log")
    trial = read("last_meridian", 80)
    assert list(map(key, trial)) == list(map(key, after))
    assert [r["ok"] for r in trial] == [True, True, True, True, True, False]
    assert all("unique vertex correspondence" in q["exception"] for q in trial[-1]["fields"]["probes"])
    trial_log = text("rev80.log")
    assert "FaceId(11v1), FaceId(12v1)" in trial_log and "1 failed" in trial_log
    assert max(p["projection_error"][0] for p in failures) < 1e-6
    result["trial"] = dict(digest=digest(80), log=trial_log,
                           wrong_normals=[p["mismatches"][1] for p in failures])
    oracle_cases = read("sector_crossing", 78) + read("crossing_wide", 78) + after
    oracle = {}
    for label, passed in [("occt_trim_normals", 18), ("occt_connected", 21), ("occt_interior", 27)]:
        rows = read(label, 81)
        assert len(rows) == 27 and list(map(key, rows)) == list(map(key, oracle_cases))
        assert sum(r["ok"] for r in rows) == passed
        assert all(r["ok"] == (max(f["worst_norm"] for f in r["faces"]) < 1e-8) for r in rows)
        oracle[label] = dict(passed=passed, corners=sum(r["corners"] for r in rows),
                             ties=sum(r["ties"] for r in rows),
                             comparisons=sum(f["comparisons"] for r in rows for f in r["faces"]),
                             error=max(r["worst"] for r in rows))
    assert oracle["occt_interior"]["corners"] == fields["samples"][1] + sum(
        r["counts"][1] for r in current if r["segments"] == 192)
    result["occt_normals"] = oracle
    result.update(digest=digest(81), replay=evidence, integrated=integrated,
                  last_fields=fields, earlier_fields=summary)
    return result


if __name__ == "__main__":
    path = Path(sys.argv[1])
    report = verify(path)
    path.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf8")
    for label in ("integrated", "last_fields", "earlier_fields", "cargo", "pytest", "digest"):
        print(label, report[label])
