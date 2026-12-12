"""Check the isolated CPU results together and report any coarse-grid failures."""

import json

import numpy as np

from geometry import compare
from models import serialize
from summarize import ROOT, rust


def load(name):
    return json.loads((ROOT/f"{name}.json").read_text(encoding="utf8"))


def main():
    matrix = load("matrix16")
    trials = load("helix")
    fit = load("helix_fit")
    samples = load("helix_samples")
    tubes = [load(key) for key in ("tube", "tube48", "tube96", "tube192")]
    for data in [trials, samples, fit, *tubes]:
        assert data["environment"] == matrix["environment"]
    ops = matrix["operations"]
    assert len(ops) == 27 and all(row["ok"] for row in ops.values())
    assert len(samples["cases"]) == 4 and all(row["ok"] for row in samples["cases"])
    assert len(trials["trials"]) == 4 and all(row["mesh"]["ok"] and row["derivative_ok"]
                                            for row in trials["trials"])
    assert len(fit["trials"]) == 9 and all(row["ok"] for row in fit["trials"])
    assert [data["circle_segments"] for data in tubes] == [32, 48, 96, 192]
    for data in tubes:
        assert all(row["rebuilt"]["ok"] for row in data["comparisons"])
        assert all(row["ok"] for row in data["frozen"])
    assert all(row["smooth"]["ok"] for row in tubes[-1]["comparisons"])
    # Independently check the same linear combination used for fitting
    # over all ten observables and five inputs, including redundant pitch.
    def extrapolate(low, high):
        return (4*np.array(high)-np.array(low))/3

    low, high = tubes[1:3]
    jac = extrapolate(low["jac"], high["jac"])
    checks = []
    for a, b, c, d in zip(low["comparisons"], high["comparisons"], low["frozen"], high["frozen"]):
        assert a["h"] == b["h"] == c["h"] == d["h"]
        checks.append(dict(h=a["h"],
            smooth=compare(jac, np.array(a["smooth"]["fd"]), "fd_occt"),
            rebuilt=compare(jac, extrapolate(a["rebuilt"]["fd"], b["rebuilt"]["fd"]), "fd_mesh"),
            frozen=compare(jac, extrapolate(c["fd"], d["fd"]), "fd_mesh")))
    extrapolated = dict(jac=jac, moments=extrapolate(low["mesh"], high["mesh"]), checks=checks)
    tests = dict(environment=matrix["environment"], cargo=rust("rust16.log"),
                 pytest=(ROOT/"pytest16.log").read_text(encoding="utf8").strip().splitlines()[-1],
                 operations=len(ops), extrapolated=extrapolated,
                 worst_ratios={key: max((r[key]["max_ratio"], name) for name, r in ops.items())
                               for key in ["occt", "rebuilt", "frozen"]},
                 smooth_derivative_failures={data["circle_segments"]: [
                     len(row["smooth"]["failures"]) for row in data["comparisons"]]
                     for data in tubes})
    assert not tests["cargo"]["errors"] and not tests["cargo"]["failed"]
    assert tests["cargo"]["passed"] >= 980 and tests["pytest"].startswith("28 passed")
    print(tests["cargo"]["passed"], tests["cargo"]["ignored"], tests["pytest"])
    print(tests["worst_ratios"], tests["smooth_derivative_failures"])
    print([[row[k]["max_ratio"] for k in ("smooth", "rebuilt", "frozen")] for row in checks])
    (ROOT/"tests16.json").write_text(json.dumps(tests, indent=2, default=serialize,
                                              allow_nan=False)+"\n", encoding="utf8")
    assert all(row[k]["ok"] for k in ("smooth", "rebuilt", "frozen") for row in checks)


if __name__ == "__main__":
    main()
