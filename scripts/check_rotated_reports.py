"""Verify native mesh report coverage and compare paired process timings."""

import argparse
import json
from pathlib import Path

import numpy as np


def read(directory, name):
    return json.loads((directory/f"{name}.json").read_text())


def verify(directory):
    reference = read(directory, "dev")
    total = 0
    normal_checks = read(directory, "normals")
    assert normal_checks["sha256"] == reference["sha256"]
    normals = iter(normal_checks["rows"])
    for name, count in (("dev", 56), ("reserved", 64)):
        result = read(directory, name)
        assert result["sha256"] == reference["sha256"]
        assert len(result["rows"]) == count
        rows = result["rows"]
        ids = {(r["id"], r["case"]["circle"], r["case"]["segments"]) for r in rows}
        assert ids == {(i, c, n) for i in range(count//4) for c in (False, True) for n in (24, 48)}
        for i, row in enumerate(rows):
            assert row["ok"] and row["preserved"] and row["paired"] and row["same_buffers"]
            assert row["min_projected_mm2"] > 0 and row["nonpositive"] == row["degenerate"] == 0
            check = next(normals)
            assert check["source"] == name+".json" and check["index"] == i
            assert check["triangles"] == row["roof_triangles"]
            for dtype in ("float32", "float64"):
                assert check[dtype]["nonpositive"] == check[dtype]["disagree"] == 0
                assert check[dtype]["min_cos"] > 0
            total += row["roof_triangles"]
        print(name, count, "meshes, maximum relative volume error at 48 segments",
              max(r["relative"] for r in rows if r["case"]["segments"] == 48))
    assert next(normals, None) is None
    print(total, "positively oriented roof triangles")

    cost = read(directory, "cost")
    for key in ("sha256", "previous"):
        assert cost[key] == reference[key]
    for trial, original in zip(cost["rows"], reference["rows"], strict=True):
        assert trial["ok"] and trial["case"] == original["case"]
    print("tool segments assembler before_ms after_ms change")
    for disk in (False, True):
        for n in (24, 48):
            cases = [row for row in cost["rows"]
                     if row["case"]["circle"] == disk and row["case"]["segments"] == n]
            samples = np.array([[r[key] for key in ("before", "after")] for r in cases])
            assert samples.shape == (14, 2, 5, 2)
            assert np.isfinite(samples).all() and (samples > 0).all()
            before, after = np.median(np.median(samples, axis=2), axis=0)
            for i, method in enumerate(("solid", "brep")):
                print("disk" if disk else "square", n, method, f"{before[i]:.4f}", f"{after[i]:.4f}",
                      f"{after[i]/before[i]-1:+.1%}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("directory", type=Path)
    verify(parser.parse_args().directory)
