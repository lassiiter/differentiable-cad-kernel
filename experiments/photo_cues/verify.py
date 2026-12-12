"""Cross-check saved score tables, predeclared decision and floor diagnostic."""
import json
from pathlib import Path
from statistics import mean
from hashlib import sha256


def read(name):
    return json.loads(Path(name).read_text())


def digests(path):
    lf = Path(path).read_bytes().replace(b"\r\n", b"\n")
    return {sha256(data).hexdigest() for data in (lf, lf.removesuffix(b"\n")+b"\r\n", lf.replace(b"\n", b"\r\n"))}


frozen = read("frozen.json")
first = read("scores.json")
second = read("replay.json")
for run in (first, second):
    assert run["frozen_sha"] in digests("frozen.json")
    assert run["protocol_sha"] in digests("protocol.md")
    assert len(run["rows"]) == 9
    assert len(run["summary"]) == 8
    for name, row in run["rows"].items():
        data = frozen["rows"][name]
        assert set(row["scores"]) == {"seed", *data["fits"]}
        assert all(a["history"] and not a["failures"] for a in data["fits"].values())
        assert first["rows"][name]["sha"] == second["rows"][name]["sha"]
    for arm, summary in run["summary"].items():
        for key in ("centered", "absolute", "surface", "recess", "coverage"):
            scores = [r["scores"] for r in run["rows"].values() if key in r["scores"][arm]]
            assert len(scores) == (3 if key == "recess" else 9)
            assert abs(summary[key]-mean(s[arm][key] for s in scores)) < 1e-9
            if key+"_wins" in summary:
                assert summary[key+"_wins"] == sum(s[arm][key] < s["outline"][key] for s in scores)
        assert not summary["passes"]
        if arm != "seed":
            assert summary["centered_wins"] < 6

for metric in ("centered", "absolute", "surface", "recess"):
    changes = [abs(row["scores"][arm][metric]-second["rows"][name]["scores"][arm][metric])
               for name, row in first["rows"].items() for arm in first["summary"]
               if metric in row["scores"][arm]]
    print(metric, "maximum replay change (mm)", max(changes))
for arm in first["summary"]:
    vessels = [row for row in first["rows"].values() if "reference" in row]
    print(arm, "central floor and upper surface MAE (mm)", [
        mean(abs(r["reference"][key]-r["scores"][arm]["profile"][key]) for r in vessels)
        for key in ("center", "high")])
