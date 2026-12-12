"""Check report consistency, independently evaluate analytic volumes and print results."""

import json
from pathlib import Path

import numpy as np

OUT = Path("docs/results/occt_inner")


def analytic(case, x):
    if case == "elbow":
        w, h, d, s = x
        area = 9 * w + 12 * (h - 9)
        return area * d, [9 * d, 12 * d, area, 0]
    if case == "window":
        w, a, d, angle, tx = x
        area = 30 * w - 12 * a
        return area * d, [30 * d, -12 * d, area, 0, 0]
    if case == "triangle":
        h, a, d, x0 = x
        area = 40 * h - 7 * a
        return area * d, [40 * d, -7 * d, area, 0]
    w, h, d, r = x
    area = w * h - (4 - np.pi) * 36 - np.pi * r**2
    return area * d, [h * d, w * d, area, -2 * np.pi * r * d]


def check_geometry(data):
    assert len(data["cases"]) == 8
    counts = {k: [0, 0] for k in ("frozen", "mesh", "occt")}
    for row in data["cases"]:
        case = row["name"].split("_")[0]
        vol, dv = analytic(case, row["x"])
        np.testing.assert_allclose(row["reference"][0], vol, rtol=1e-12)
        assert [m["segments"] for m in row["meshes"]] == ([24, 96, 384] if case == "round" else [96])
        for m in [row["step"], *row["meshes"]]:
            limits = data["limits"][m["limits"]]
            within = all(m["metrics"][k] <= v for k, v in limits.items())
            assert within == m["within"]
            assert m["ok"] == (within and m.get("topology_ok", m.get("valid")))
            assert m["metrics"]["boundary_mm"] == max(
                m[k]["max_mm"] for k in ("ref_to_candidate", "candidate_to_ref"))
        for m in row["meshes"]:
            jac = np.array(m["jacobian"])
            assert jac.shape == (10, len(dv))
            assert len(m["differences"]) == len(m["frozen"]) == 3
            for check in m["differences"]:
                np.testing.assert_allclose(check["occt"]["fd"][0], dv, rtol=1e-7, atol=1e-5)
            for k in counts:
                checks = m["frozen"] if k == "frozen" else [c[k] for c in m["differences"]]
                tol = data["limits"]["fd_occt" if k == "occt" else "fd_mesh"]
                for c in checks:
                    fd = np.array(c["fd"])
                    bound = tol["atol"] * np.array(data["units"])[:, None] + tol["rtol"] * abs(fd)
                    failed = np.argwhere(abs(fd - jac) > bound)
                    assert failed.tolist() == c["failures"] and c["ok"] == (len(failed) == 0)
                    counts[k][0] += len(failed)
                    counts[k][1] += jac.size
            print(row["name"], m["segments"], "STEP", row["step"]["ok"], "mesh", m["ok"],
                  "max abs dV error", max(abs(jac[0] - dv)))
    print("failed / total derivative entries", counts)


def check_recovery(data, longer, geometry):
    cases = {row["name"]: row for row in geometry["cases"]}
    expected = {(name, i, method) for name in cases for i in range(3)
                for method in ("occt", "dcad96", "adam96", "dcad384")
                if method != "dcad384" or name.startswith("round")}
    runs = data["runs"]
    assert len(runs) == len(expected) == 78
    assert expected == {(r["name"], r["start"], r["method"]) for r in runs}
    missed = {(r["name"], r["start"]) for r in runs if r["method"] == "adam96" and not r["ok"]}
    assert missed == {(r["name"], r["start"]) for r in longer["runs"]}
    for row in runs + longer["runs"]:
        ref = cases[row["name"]]
        family = row["name"].split("_")[0]
        bounds = np.array(list(data["bounds"][family].values()))
        frac = np.array(data["start_fractions"][row["start"]][:len(bounds)])
        np.testing.assert_allclose(row["initial"], bounds[:, 0] + frac * np.ptp(bounds, axis=1))
        target = np.array(ref["reference"])
        np.testing.assert_allclose(row.get("observation", target), target, atol=1e-10)
        np.testing.assert_allclose(row.get("truth", ref["x"]), ref["x"])
        delta = np.array(row["estimate"]) - ref["x"]
        diff = np.array(row["occt_at_estimate"]) - target
        errs = [max(abs(delta)), abs(diff[0] / target[0]), np.linalg.norm(diff[1:4]), max(abs(diff[4:]))]
        np.testing.assert_allclose(list(row["error"].values()), errs, atol=1e-10)
        assert row["ok"] == all(v <= data["limits"][k] for k, v in row["error"].items())
    for method in ("occt", "dcad96", "adam96", "dcad384", "longer"):
        rows = longer["runs"] if method == "longer" else [r for r in runs if r["method"] == method]
        print(method, sum(r["ok"] for r in rows), "/", len(rows),
              "max errors", {k: max(r["error"][k] for r in rows) for k in data["limits"]})


def main():
    if not __debug__:
        raise RuntimeError("Run without -O to enable consistency checks")
    geometry, recovery, longer, probe = [
        json.loads((OUT / f"{name}.json").read_text(encoding="utf8"))
        for name in ("geometry", "recovery", "longer", "probe")]
    assert geometry["environment"] == recovery["environment"] == longer["environment"] == probe["environment"]
    check_geometry(geometry)
    check_recovery(recovery, longer, geometry)
    assert len(probe["results"]) == 8
    for r in probe["results"]:
        if r["rounded"] and r["bored"]:
            m = next(row for row in geometry["cases"] if row["name"] == f"round_{r['index']}")["meshes"][1]
            np.testing.assert_allclose(r["sweep"][-1]["autograd"], m["jacobian"][6][1], atol=1e-10)
        for test in r["sweep"]:
            for j, k in enumerate(("frozen_fd", "rebuilt_fd")):
                if test[k] is not None:
                    np.testing.assert_allclose(test[k], (test["plus"][j] - test["minus"][j]) / (2 * test["h"]))
    print("Report consistency checks passed. Scientific misses are listed above.")


if __name__ == "__main__":
    main()
