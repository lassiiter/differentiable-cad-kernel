"""Check the last-meridian repro, geometric replay and complete field matrix."""
from hashlib import sha256
import json
from pathlib import Path
import sys

from crossing_summary import stats
from fixture_summary import ROOT, rust, text
from trim_report import key, summarize


def verify(out):
    def digest(n):
        return sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()

    def read(label, n):
        data = json.loads((out.parent/f"{label}{n}.json").read_text())
        assert data["environment"]["sha256"]["_dcad.pyd"] == digest(n)
        return data["cases"]

    before, after = [read("last_meridian", n) for n in (78, 79)]
    assert len(before) == len(after) == len(set(map(key, before))) == 6
    assert list(map(key, before)) == list(map(key, after))
    assert [r["ok"] for r in before] == [False, True, True, True, True, True]
    assert all(r["step"]["solids"] == r["step"]["shells"] == 1 for r in after)
    assert [r["ok"] for r in after] == [False, True, True, True, True, True]
    assert all(len({(q["i"], q["h"]) for q in r["gradient"]["probes"]}) == 14 for r in after)
    fields = summarize([r["fields"] for r in after])
    integrated = stats(after)
    assert integrated["passed"] == 5 and integrated["probe_count"] == 84
    assert fields["failed"] == 2 and fields["passed"] == 82
    failures = [q for q in after[0]["fields"]["probes"] if not q["ok"]]
    assert len(failures) == 2
    assert all(q["parameter"] == "sweep_deg" and q["mismatches"] == [0, 585] for q in failures)
    assert not integrated["failed_probes"]
    evidence = {n: text(f"clipped{n}.log") for n in (78, 79)}
    assert "CorrespondenceLost" in evidence[78] and "17.884" in evidence[78]
    assert "1 passed; 0 failed" in evidence[79] and evidence[79].count("slot_node=") == 4

    old, current = [read("trim_incident", n) for n in (78, 79)]
    assert len(current) == len(old) == 63
    assert [(key(r), r["segments"], r["counts"]) for r in old] == [
        (key(r), r["segments"], r["counts"]) for r in current]
    summary = summarize(current)
    assert summary["passed"] == 882
    assert all(r["ok"] for r in current)
    result = dict(cargo=rust("rust79.log"), survey=json.loads(text("matrix79.json")))
    assert result["cargo"]["groups"] and not result["cargo"]["failed"] and not result["cargo"]["errors"]
    assert result["survey"]["environment"]["sha256"]["_dcad.pyd"] == digest(79)
    assert all(r["ok"] for r in result["survey"]["operations"].values())
    assert len(result["survey"]["operations"]) == 27
    assert "last_meridian_replays_after_station_permutation ... ok" in text("rust79.log")
    result.update(digest=digest(79), replay=evidence, integrated=integrated,
                  last_fields=fields, earlier_fields=summary)
    return result


if __name__ == "__main__":
    path = Path(sys.argv[1])
    report = verify(path)
    path.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n", encoding="utf8")
    for label in ("integrated", "last_fields", "earlier_fields", "cargo", "digest"):
        print(label, report[label])
