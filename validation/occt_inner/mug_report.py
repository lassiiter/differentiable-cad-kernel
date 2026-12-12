"""Verify provenance, expected failures, probe coverage and solver controls."""
import json
from pathlib import Path
import sys

from fixture_summary import collect, text
from mug import PARAM, TRIALS
from mug_fit import STARTS
from port_report import stats


def check(path):
    def read(stem):
        return json.loads((path.parent/(stem+".json")).read_text())

    regressions = collect(101)
    assert len(regressions["survey"]["operations"]) == 27
    assert "trimmed_chord_skips_leftover_hit_from_collinear_cut ... ok" in text("rust101.log")
    digest = regressions["survey"]["environment"]["sha256"]["_dcad.pyd"]
    def cases(name):
        doc = read(name+"101")
        assert doc["environment"]["sha256"]["_dcad.pyd"] == digest
        return doc["cases"]

    trace = read("mug_trace101")
    assert digest == trace["101"]["sha256"]
    assert sum(line.startswith("ok ") for line in trace["101"]["log"]) == 15
    base = read("mug98")["cases"]
    rows, strict, motion = map(cases, ("mug", "mug_fields", "mug_motion"))
    assert base.keys() == rows.keys() == motion.keys() == strict.keys() == TRIALS.keys()
    for k, x in TRIALS.items():
        assert base[k]["x"] == rows[k]["x"] == motion[k]["x"] == strict[k]["x"] == x
        assert "WatertightnessSwap" in base[k]["gradient"]["exception"]
        assert rows[k]["gradient"]["ok"] and rows[k]["mesh"]["bad_directed_edges"] == 0
        assert motion[k]["ok"] and strict[k]["counts"] == motion[k]["counts"]
        for r in (strict[k], motion[k]):
            assert len(r["probes"]) == 14
            assert {(p["parameter"], p["h"]) for p in r["probes"]} == {
                (n, h) for n in PARAM for h in (1e-4, 5e-5)}
    fields = [p for r in motion.values() for p in r["probes"]]
    summary = stats(rows, 7)
    assert summary["failures"] == ["base", "wide"] and not summary["failed_probes"]
    summary["matching_failures"] = sum(not p["ok"] for r in strict.values() for p in r["probes"])
    for name in ("maxima", "projection_error"):
        summary["field_"+name] = [max(p[name][i] for p in fields) for i in range(2)]

    density = read("mug_resolution101")
    assert len(density) == 18
    for n in (20, 128, 192, 256, 384, 512):
        sample = [r for r in density if r["n"] == n]
        assert [r["kind"] for r in sample] == list(TRIALS)
        assert all(r["bad_directed_edges"] == 0 and r["min_area"] > 1e-12 for r in sample)
        if n >= 384:
            assert all(r["ok"] for r in sample)
        if n == 128:
            assert all(r["error"] == rows[r["kind"]]["mesh"]["error"] for r in sample)

    fits = cases("mug_fit")
    assert all(r["ok"] for r in fits)
    assert [(r["start"], r["method"]) for r in fits] == [
        (x, m) for x in STARTS for m in ("dcad", "occt")]
    summary["fit_mm"] = {m:max(max(r["error_mm"]) for r in fits if r["method"] == m)
                         for m in ("dcad", "occt")}
    controls = dict(jar=8, ports=20, window_pose=4, depth_fields=6, notch_fields=6)
    for name, total in controls.items():
        group = cases(name)
        assert len(group) == total
        assert all(r["ok"] for r in (group.values() if isinstance(group, dict) else group))
    print(summary, regressions["cargo"], regressions["pytest"])
    return dict(mug=summary, controls=controls, regressions=regressions)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.write_text(json.dumps(check(out), indent=2, allow_nan=False)+"\n")
