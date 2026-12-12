"""Cross-check the trial data from each CPU binary and the native logs."""
from hashlib import sha256
import json
from pathlib import Path
import re
import sys

from fixture_summary import ROOT, collect, text
from notch_report import fields
from port_report import stats


def archive(label):
    return json.loads((out.parent/(label+".json")).read_text(encoding="utf8"))


def read(label, n=98):
    raw = archive(label+str(n))
    assert raw["environment"]["sha256"]["_dcad.pyd"] == digests[n]
    return raw["cases"]


def incidences(log, missing):
    counts = {}
    for s in log.strip().splitlines():
        m = re.fullmatch(r"(\w+) Analytic faces=(\d+) halves=(\d+) unpaired=(\d+) .*", s)
        name, faces, halves, free = m.groups()
        assert int(free) == (missing if name.endswith("_window") else 0)
        counts[name] = [int(faces), int(halves)]
    assert len(counts) == 6
    return counts


def motion(cases):
    probes = [p for row in cases.values() for p in row["probes"]]
    assert len(probes) == 60 and all("mismatches" in p for p in probes)
    return dict(positions=sum(r["counts"][0] for r in cases.values()),
                normal_slots=sum(r["counts"][1] for r in cases.values()),
                failures=sum(not p["ok"] for p in probes),
                max_velocity=[max(p["maxima"][i] for p in probes) for i in (0, 1)],
                max_projection=[max(p["projection_error"][i] for p in probes) for i in (0, 1)])


def recovery(rows, rank):
    assert len(rows) == 4 and all(v["ok"] and len(v["spectrum"]) == rank
                                 and v["spectrum"][-1] > 0 for v in rows)
    results = {}
    for method in ("dcad", "occt"):
        fit = [r for r in rows if r["method"] == method]
        assert len({tuple(r["start"]) for r in fit}) == 2
        results[method] = [max(r["error"][i] for r in fit) for i in range(rank)]
    return results


if __name__ == "__main__":
    out = Path(sys.argv[1])
    old = archive("window_commands98")
    digests = {97: old["baseline_digest"],
               98: sha256((ROOT/"pkg98/dcad/_dcad.pyd").read_bytes()).hexdigest()}
    native = text("depth_incidence98.log")
    counts = incidences(native, 0)
    assert counts == incidences(old["baseline_log"], 68)
    previous, actual = [read("depth_fields", n) for n in (97, 98)]
    assert previous.keys() == actual.keys() == counts.keys()
    for key, row in previous.items():
        assert actual[key]["ok"] and actual[key]["counts"] == row["counts"]
        for p in row["probes"]:
            bad = key.endswith("_window") and p["parameter"] == "height"
            assert p["ok"] != bad and p["mismatches"] == ([266, 0] if bad else [0, 0])
    before, after = map(motion, [previous, actual])
    assert before["failures"] == 4 and not after["failures"]
    assert max(after["max_velocity"]+after["max_projection"]) < 1e-6
    base = read("notch_depth")
    poses = read("window_pose")
    results = dict(prior=stats(read("notch_depth", 97), 5), depth=stats(base, 5),
                   rotated=stats(poses, 7), ports=stats(read("ports")),
                   through=stats(read("notch_yaw"), 5))
    for (k, q), size in zip(results.items(), [6, 6, 4, 20, 6]):
        assert q["ok"] == q["cases"] == size and q["failed_probes"] == 0, k
    for q in (base["hollow_window"], poses["hollow0"], poses["hollow1"]):
        assert all(v[3] == 0 for v in q["gradient"]["jac"])
    assert not fields(read("notch_fields"))["failures"]
    recovery(read("notch_fit"), 5)
    fit = recovery(read("window_fit"), 6)
    hidden = archive("window_fit98")["hidden"]
    assert [q["x"][3] for q in hidden] == [6., 8., 11.] and all(q["ok"] for q in hidden)
    bias = read("window_bias")
    assert [b["segments"] for b in bias] == [192, 128, 256, 384]
    assert all(b["rank"] == 6 for b in bias)
    assert len({b["vertices"] for b in bias[:3]}) == 1
    print(before, after, results["depth"], results["rotated"], fit, flush=True)
    refine = read("window_refine")
    assert len(refine) == 6
    for i in (0, 1):
        sequence = [r for r in refine if r["index"] == i]
        assert [r["segments"] for r in sequence] == [384, 768, 1536]
        start = [r for r in read("window_fit") if r["method"] == "dcad"][i]["prediction"]
        for r in sequence:
            assert r["start"] == start and r["ok"] and r["spectrum"][-1] > 0
            assert all(r[k]["ok"] and r[k]["refined_mesh"]["ok"] for k in ("fit", "edit"))
            start = r["prediction"]
    refinements = {n: dict(max_depth_error=max(r["error"][3] for r in refine if r["segments"] == n),
                           vertices=[r["fit"]["refined_mesh"]["vertices"]
                                     for r in refine if r["segments"] == n])
                   for n in (384, 768, 1536)}
    print(refinements)
    focused = text("port_test98.log")
    assert "3 passed; 0 failed" in focused and "finite_slot_rims_form_closed_vertex_stars ... ok" in focused
    regression = collect(98)
    assert len(regression["survey"]["operations"]) == 27
    print(regression["cargo"], regression["pytest"])
    summary = dict(digests=digests, topology=native, focused=focused, before=before, after=after,
                   checks=results, fit=fit, refinements=refinements, regression=regression)
    out.write_text(json.dumps(summary, indent=2, allow_nan=False)+"\n", encoding="utf8")
