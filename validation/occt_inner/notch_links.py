"""Tie exact topology to the six notch tests and the OCCT regressions."""
from hashlib import sha256
import json
from pathlib import Path
import sys

from fixture_summary import ROOT, collect, text
from notch_report import fields
from offset_report import verified
from port_report import stats


def archive(label):
    return json.loads((out.parent / (label + ".json")).read_text(encoding="utf8"))


def read(label):
    row = archive(label + str(n))
    assert row["environment"]["sha256"]["_dcad.pyd"] == digest
    return row["cases"]


def incidence(lines):
    result = {}
    for line in lines.strip().splitlines():
        key, *pairs = line.split()
        result[key] = {k: int(v) for k, v in (p.split("=") for p in pairs)}
    assert len(result) == 6
    return result


if __name__ == "__main__":
    out = Path(sys.argv[1])
    n = {"notch_links96": 96, "notch_links97": 97}[out.stem]
    digest = sha256((ROOT / f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()
    rejected = archive("notch_link_commands96")["trial95"]
    trial = archive("notch_fields95")
    assert trial["environment"]["sha256"]["_dcad.pyd"] == rejected["digest"]
    assert "generator beyond the tool" in rejected["focused"]
    assert len(trial["cases"]) == 6
    assert [k for k, v in trial["cases"].items() if not v["ok"]] == [
        "hollow0", "hollow1", "hollow2"]
    assert json.dumps(trial["cases"]).count("WatertightnessSwap") >= 3
    before = incidence(archive("notch_report94")["incidence"])
    interim = incidence(rejected["incidence"])
    after = incidence(text(f"incidence{n}.log"))
    stars = incidence(text(f"stars{n}.log"))
    assert before.keys() == after.keys() == stars.keys() == interim.keys()
    assert all(r["free"] == 0 for r in interim.values())
    assert sum(interim[k]["total"] != before[k]["total"] for k in before) == 2
    for k, r in before.items():
        assert r["free"] == (16 if k.startswith("solid") else 32)
        assert r["total"] == after[k]["total"] == 2 * stars[k]["edges"]
        assert after[k]["free"] == 0
        v = stars[k]
        assert v["vertices"] - v["edges"] + v["faces"] - v["holes"] == 2
    totals = {k: sum(v[k] for v in stars.values()) for k in ("vertices", "edges", "faces")}
    totals["old_free"] = sum(v["free"] for v in before.values())
    totals["new_free"] = sum(v["free"] for v in after.values())
    probes = read("notch_fields")
    previous = archive("notch_fields94")["cases"]
    assert probes.keys() == stars.keys()
    for k, case in probes.items():
        assert case["ok"]
        delta = [a-b for a, b in zip(previous[k]["counts"], case["counts"])]
        if n == 96 and k.startswith("hollow"):
            # Rejected trial lost one cylinder row, with the same number
            # of missing positions and normal slots on each part.
            assert delta[0] == delta[1] > 0
        else:
            assert delta == [0, 0]
        assert case["x"] == previous[k]["x"]
    motion = fields(probes)
    motion["lost_nodes"] = fields(previous)["nodes"] - motion["nodes"]
    assert motion["lost_nodes"] == (734 if n == 96 else 0)
    if n == 97:
        assert archive("notch_links96")["motion"]["lost_nodes"] == 734
    assert not motion["failures"] and max(motion["max_velocity"] + motion["max_projection"]) < 1e-6
    cases = {**read("port_notch"), **read("notch_sweep")}
    result = stats(cases)
    assert result["ok"] == 6 and result["failed_probes"] == 0
    jars = read("jar")
    assert len(set((v["height"], v["cut"], v["rounded"]) for v in jars)) == len(jars) == 8
    assert all(v["ok"] and v["mesh"]["ok"] and v["gradient"]["ok"] for v in jars)
    jar_volumes = [v["step"]["moments"][0] for v in jars if v["cut"]]
    assert abs(jar_volumes[0] - 401383.654043722) < 1e-7
    print(totals, motion, result, jar_volumes, flush=True)
    ports = stats(read("ports"))
    assert ports["ok"] == 20 and ports["failed_probes"] == 0
    offsets = verified(read("offset_shells"))
    assert offsets["stencils"] == 54
    fit = read("port_fit")
    assert len({(q["method"], tuple(q["start"])) for q in fit}) == len(fit) == 4
    assert all(q["ok"] and q["spectrum"][-1] > 0 for q in fit)
    rotation = {}
    if n == 97:
        rotated = read("notch_yaw")
        assert sorted(r["x"][4] for r in rotated.values()) == [-74., -74., 29., 29., 150., 150.]
        rotation["cases"] = stats(rotated, parameters=5)
        assert rotation["cases"]["ok"] == 6 and rotation["cases"]["probes"] == 60
        assert rotation["cases"]["failed_probes"] == 0
        recovery = read("notch_fit")
        assert len(recovery) == 4 and len({tuple(r["start"]) for r in recovery}) == 2
        for method in ("dcad", "occt"):
            rows = [r for r in recovery if r["method"] == method]
            assert len({tuple(r["start"]) for r in rows}) == 2
            assert all(r["ok"] and len(r["spectrum"]) == 5 and r["spectrum"][-1] > 0
                       for r in rows)
            if method == "dcad":
                assert all(r["fit"]["ok"] and r["edited"]["ok"] for r in rows)
            rotation[method] = dict(max_length_mm=max(max(r["error"][:4]) for r in rows),
                                    max_deg=max(r["error"][4] for r in rows))
        print(rotation, flush=True)
    logs = [text(f"{k}{n}.log") for k in ("merget", "port_test")]
    assert "1 passed; 0 failed" in logs[0] and "2 passed; 0 failed" in logs[1]
    regression = collect(n)
    assert len(regression["survey"]["operations"]) == 27
    print(regression["cargo"], regression["pytest"])
    data = dict(before=before, interim=interim, after=after, stars=stars, totals=totals,
                motion=motion, results=result, hollow_jar_volumes=jar_volumes, ports=ports,
                offsets=offsets, logs=logs, regression=regression)
    if rotation:
        data["rotation"] = rotation
    out.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
