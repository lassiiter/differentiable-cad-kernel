"""Validate the component-local sampling experiment against its two predecessors."""
from hashlib import sha256
import json
from pathlib import Path
import sys

from fixture_summary import ROOT, collect, text
from port_report import stats
from mug import PARAM, TRIALS
from mug_fit import STARTS


def report(path, build):
    def read(stem):
        return json.loads((path.parent/(stem+".json")).read_text())

    digests = {n: sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()
               for n in (101, 102, build)}

    def cases(stem, n):
        doc = read(stem+str(n))
        assert doc["environment"]["sha256"]["_dcad.pyd"] == digests[n]
        return doc["cases"]

    profiles = [cases("handle_density", n) for n in digests]
    plates = [cases("rim_density", n) for n in digests]
    counts = []
    for trial in plates:
        assert len(trial) == 4 and all(row["ok"] for row in trial.values())
        counts.append({k:[p["corner_spans"] for p in r["counts"]] for k, r in trial.items()})
        for r in trial.values():
            assert len(r["field"]["probes"]) == 4 and r["field"]["ok"]
    assert counts[0]["plain"] == counts[0]["remote"] == counts[1]["plain"] == counts[2]["plain"]
    assert counts[1]["remote"] != counts[1]["plain"]
    assert counts[2]["remote"] == counts[2]["plain"]
    assert counts[2]["drilled"] == counts[2]["tilted"] != counts[2]["plain"]

    old, new = [cases("mug", n) for n in (101, build)]
    fields = cases("mug_motion", build)
    sweep = read(f"mug_resolution{build}")
    assert len(sweep) == 18 and all(r["ok"] for r in sweep)
    assert all(r["ok"] for r in new.values())
    assert fields.keys() == old.keys() == new.keys() == TRIALS.keys()
    delta = {}
    for k, x in TRIALS.items():
        assert all(profile[k]["x"] == x for profile in profiles)
        assert fields[k]["x"] == new[k]["x"] == x and fields[k]["ok"]
        assert len(fields[k]["probes"]) == 14
        assert {(p["parameter"], p["h"]) for p in fields[k]["probes"]} == {
            (name, h) for name in PARAM for h in (1e-4, 5e-5)}
        by_n = {r["n"]:r for r in sweep if r["kind"] == k}
        assert sorted(by_n) == [20, 128, 192, 256, 384, 512]
        assert by_n[128]["error"] == new[k]["mesh"]["error"]
        rows = [profile[k]["rows"] for profile in profiles]
        assert rows[1] == rows[2]
        assert [r["segments"] for r in rows[0]] == [20, 128, 192, 256, 384]
        assert [r["segments"] for r in rows[2]] == [20, 128, 192, 256, 384]
        assert all(by_n[r["segments"]]["vertices"] == r["vertices"] for r in rows[2])
        def peak(row, key):
            return max(map(abs, row[key][4:]))
        assert all(peak(r, "remaining_error") < .05 for r in rows[0])
        before, after = old[k]["mesh"], new[k]["mesh"]
        delta[k] = dict(vertices=[before["vertices"], after["vertices"]],
                        covariance_mm2=[r["error"]["covariance_mm2"] for r in (before, after)],
                        corrected_mm2=peak(rows[0][1], "remaining_error"),
                        spans=[r[1]["rails"][0]["spans"] for r in rows],
                        sag_mm=[r[1]["rails"][0]["sag_mm"] for r in rows])
    probes = [p for r in fields.values() for p in r["probes"]]
    velocity = {k:[max(p[k][i] for p in probes) for i in range(2)]
                for k in ("maxima", "projection_error")}
    trial = stats(new, 7)
    assert trial["ok"] == 3 and trial["failed_probes"] == 0

    fits = [cases("mug_fit_coarse", 101), cases("mug_fit", build)]
    for fit in fits:
        assert [r["start"] for r in fit] == STARTS
        assert all(r["method"] == "dcad" and len(r["prediction"]) == 7 for r in fit)
    assert all(r["ok"] for r in fits[1])
    assert all(r[k]["mesh"]["error"]["covariance_mm2"] > .05
               for r in fits[0] for k in ("fit", "edit"))
    assert all(r[k]["mesh"]["error"]["covariance_mm2"] < .05
               for r in fits[1] for k in ("fit", "edit"))
    for key in ("scale", "bounds", "target", "edit", "withheld", "segments", "limit_mm"):
        assert read("mug_fit_coarse101")[key] == read(f"mug_fit{build}")[key]
    fit_errors = [[max(r["error_mm"]) for r in fit] for fit in fits]
    annuli = {}
    for n in (101, build):
        group = cases("bore_density", n)
        assert len(group) == 6
        annuli[n] = stats(group, 3)
        annuli[n]["counts"] = {k:r["field"]["counts"] for k, r in group.items()}
        if n == build:
            assert all(r["field"]["ok"] and r["ok"] for r in group.values())
    controls = dict(jar=8, bores=5, mixed=4)
    for name, size in controls.items():
        control = cases(name, build)
        assert len(control) == size and all(r["ok"] for r in control)
    summary = dict(digests=digests, counts=counts, delta=delta, velocity=velocity,
                   trial=trial, fit_errors=fit_errors, controls=controls, annuli=annuli)
    if build == 104:
        stress = {}
        for n in (101, 103, 104):
            source = read(f"rim_threshold{n}")
            lib = ROOT/f"pkg{n}/dcad/_dcad.pyd"
            assert source["environment"]["sha256"]["_dcad.pyd"] == sha256(lib.read_bytes()).hexdigest()
            series = source["cases"]
            assert set(series) == {"150", "200", "240"}
            for key, trial in series.items():
                assert trial["topology"] and len(trial["rows"]) == 5
                assert len(trial["field"]["probes"]) == 6
                if n == 103:
                    assert not trial["stable"] and all(r["missing"] > 0 for r in trial["rows"])
                else:
                    assert trial["ok"] and all(r["vertices"]*2 == 15*int(key) for r in trial["rows"])
            group = [r for trial in series.values() for r in trial["rows"]]
            stress[n] = dict(failures=sum(not r["ok"] for r in group),
                             missing=max(r["missing"] for r in group))
        assert annuli[101]["counts"] == annuli[build]["counts"]
        summary["stress"] = stress
    print(summary)
    results = collect(build)
    assert len(results["survey"]["operations"]) == 27
    assert "sparse_rim_uses_existing_density_without_subdividing_dense_edges ... ok" in text(f"rust{build}.log")
    print(results["cargo"], results["pytest"])
    return dict(**summary, regressions=results)


if __name__ == "__main__":
    out = Path(sys.argv[1])
    out.write_text(json.dumps(report(out, int(sys.argv[2])), indent=2, allow_nan=False)+"\n")
