"""Re-evaluate both diagonals of moving inter-rim quadrilaterals on both sides of a switch."""

import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess

import numpy as np
import torch

import solidgrad._solidgrad
from check_bore_study import read, require
from validate_bore_correspondence import match, stations
from validate_paired_squares import model


def metrics(x, tris):
    """Use rational reference stations, ignoring roof height and rigid pose."""
    points = stations([*x[:-2], 0., 0.])[:, :2]
    gap = math.dist(x[5:7], x[8:10])-x[7]-x[10]
    areas, margins, costs = [], [], []
    for tri in tris:
        # Each triangle spans two openings on just one cap. The chord
        # joins consecutive vertices on the same opening.
        require(len({i//384 % 2 for i in tri}) == 1, "cross-cap change")
        i, j, k = next((i, j, k) for i, j, k in (tri, tri[1:]+tri[:1], tri[2:]+tri[:2])
                       if i//768 == j//768 != k//768)
        require((i-j) % 384 in (1, 383), "non-adjacent chord")
        a, b = points[[j, k]]-points[i]
        orientation = 1 if i//384 % 2 else -1
        twice = orientation*(a[0]*b[1]-a[1]*b[0])
        length = np.linalg.norm(a)
        areas.append(twice/2)
        margins.append(twice/length+length**2/(8*x[7+3*(i//768)])-gap)
        costs.append((a@a+b@b-a@b)/abs(twice))
    return dict(min_area_mm2=min(areas), min_margin_mm=min(margins), cost=float(sum(costs)))


def aligned_cost(x, tris):
    # The smooth trial's two extra switches occur at exact 45 degrees.
    # Only the radii change. The axis goes through the same spokes.
    require(x[8]-x[5] == x[9]-x[6], "expected a diagonal aligned pair")
    length = x[7]+x[10]
    nominal = length*(math.pi/192)**2
    gap = math.dist(x[5:7], x[8:10])-length
    require(0 < gap < nominal, "outside the virtual gap floor")
    shift = (nominal-gap)/math.sqrt(8)
    y = x.copy()
    for i in (5, 6):
        y[i] -= shift
        y[i+3] += shift
    return metrics(y, tris)["cost"]


def inspect(row, smooth=False):
    x = row["x"]
    p = model(x, row["reverse"], disk="both")

    def sample(y):
        v, f, *_ = p.forward_with_normals(torch.tensor(y, dtype=torch.float64),
                                         circle_segments=24, mesh_dtype=torch.float64)
        return v, f.numpy()

    v, f = sample(x)
    idx = match(v, stations(x))
    labels = np.full(len(v), -1)
    labels[idx] = np.arange(len(idx))
    for failure in row["failures"]:
        item = dict(seed=row["seed"], id=row["id"], reverse=row["reverse"], x=x,
                    param=failure["param"], delta=failure["delta"])
        y = x.copy()
        y[item["param"]] += item["delta"]
        try:
            w, g = sample(y)
            require(np.max(np.abs(w.numpy()[idx]-stations(y))) < 1e-7, "station motion")
            require(f.shape == g.shape, "face count")
            mask = (f != g).any(axis=1)
            old, new = labels[f[mask]], labels[g[mask]]
            require(len(old) > 0 and min(old.min(), new.min()) >= 0, "not an inter-rim flip")
            item.update(old=old.tolist(), new=new.tolist())
            for name, z in (("before", x), ("after", y)):
                item[name] = dict(old=metrics(z, item["old"]), new=metrics(z, item["new"]))
                if smooth:
                    for key in ("old", "new"):
                        item[name][key]["virtual"] = aligned_cost(z, item[key])
            field = "virtual" if smooth else "cost"
            item["crossing"] = (item["before"]["old"][field] < item["before"]["new"][field]
                                and item["after"]["old"][field] > item["after"]["new"][field])
        except Exception as exc:
            item["error"] = repr(exc)[:400]
        yield item


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--smooth", action="store_true", help="diagnose the two aligned radius switches of the smooth trial")
    args = parser.parse_args()
    digest = hashlib.sha256(Path(solidgrad._solidgrad.__file__).read_bytes()).hexdigest()
    require(json.loads(args.source.read_text())["sha256"] == digest, "different source build")
    inputs = [r for r in read(args.source) if r["failures"]]
    for case in ([] if args.smooth else read(Path("docs/results/bore-costs/audit-failures.json"))):
        failures = [dict(param=e["parameter"], delta=e["delta"]) for e in case["edits"] if not e["faces"]]
        inputs.append(dict(case, seed=627841, failures=failures))
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=digest, rows=[])
    for row in inputs:
        results = list(inspect(row, args.smooth))
        report["rows"].extend(results)
        print(row["seed"], row["id"], sum(bool(r.get("crossing")) for r in results), "of", len(results),
              results[0].get("error", ""), flush=True)
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
