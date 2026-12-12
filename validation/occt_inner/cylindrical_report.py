"""Verify raw observations, finite differences, solver traces and shape controls."""
import json
from pathlib import Path
import sys

import numpy as np

from models import environment


def read(tag):
    r = json.loads((out.parent/(tag+"98.json")).read_text())
    assert r["environment"]["sha256"] == env["sha256"]
    return r


if __name__ == "__main__":
    out = Path(sys.argv[1])
    env = environment()
    checks = read("cylindrical_checks")
    rows = checks["cases"]
    assert len(rows) == 10 and all(r["ok"] and r["arc_edges"] > 0 for r in rows.values())
    maxima = {k: max(r["maxima"][k] for r in rows.values()) for k in checks["limits"]}
    assert all(v < checks["limits"][k] for k, v in maxima.items())
    probes = [p for r in rows.values() for p in r["probes"]]
    assert len(probes) == 116
    for row in rows.values():
        width = len(row["parameters"])
        assert np.asarray(row["jac"]).shape == (11, width)
        assert {(p["i"], p["h"]) for p in row["probes"]} == {
            (i, h) for i in range(width) for h in [1e-4, 5e-5]}
        for p in row["probes"]:
            for method in ("fresh", "frozen", "occt"):
                v = np.array(p["plus"][method]) - p["minus"][method]
                fd = v/(2*p["h"])
                err = abs(fd-np.array(row["jac"])[:, p["i"]])/np.maximum(abs(fd), checks["floor"])
                assert max(err) <= maxima[method] and np.array_equal(fd, p["fd"][method])
    samples = [p[k] for p in probes for k in ("minus", "plus")]
    changes = {k: sum(not s[k] for s in samples) for k in ("same_faces", "same_normal_indices")}
    controls = read("cylindrical_controls")["cases"]
    assert len(controls) == 8 and all(q["ok"] for q in controls.values())
    assert all("reason" in controls[k] for k in ["cone", "offset", "tilt", "open"])
    original = read("window_fit")
    fit = read("cylindrical_fit")
    for k in ("target", "parameters", "scale", "bounds", "segments"):
        assert fit[k] == original[k]
    assert len(fit["cases"]) == 4
    maximum = {}
    for method in ("arc", "chord"):
        cases = [q for q in fit["cases"] if q["method"] == method]
        assert len({tuple(q["start"]) for q in cases}) == len(cases) == 2
        for q in cases:
            base, = [v for v in original["cases"] if v["method"] == "dcad" and v["start"] == q["start"]]
            assert q["calls"][0]["x"] == q["start"]
            assert q["ok"] and len(q["spectrum"]) == 6 and q["spectrum"][-1] > 0
            assert all(q[k]["ok"] and q[k]["step"]["valid"] for k in ("fit", "edit"))
            assert np.array_equal(abs(np.array(q["prediction"])-original["withheld"]), q["error"])
            if method == "chord":
                assert np.allclose(base["prediction"], q["prediction"], atol=1e-8, rtol=0.)
        maximum[method] = dict(length_mm=max(max(q["error"][:-1]) for q in cases),
                               angle_deg=max(q["error"][-1] for q in cases),
                               calls=[q["nfev"] for q in cases])
    assert maximum["arc"]["length_mm"] < 1e-5 and maximum["chord"]["length_mm"] > .03
    data = dict(environment=env, cases=len(rows), stencils=len(probes), changed_index_arrays=changes,
                maxima=maxima, controls=len(controls), recovery=maximum)
    print(changes, maxima, maximum)
    out.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
