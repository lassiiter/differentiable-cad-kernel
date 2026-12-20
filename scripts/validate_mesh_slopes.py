"""Replay mesh derivatives and the regression studies for split circular openings."""
import argparse
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path

import mpmath as mp
import numpy as np

from validate_junction_crossings import corpus, moments, near, require, rows, slots
from validate_local_mesh import check_frames, motion as frame_motion, PRIOR as FRAME_BASE
from validate_retained_junctions import exchange, motion
from validate_wall_crossings import reference

PRIOR = Path(__file__).resolve().parents[1] / "docs/results/step-transfer"


def controls(root):
    folder = root/"controls/after"
    base = PRIOR/"controls/after"
    files = {f.name.split(".")[0] for f in folder.glob("*.json*")}
    require(len(files) == 56, "control files")
    near(folder)
    moments(root/"controls", previous=base, expected=188)
    corpus(root/"controls", previous=base, captures=654, chord_wall=True, resampled=True)
    for name in sorted(files):
        for i, (x, y) in enumerate(zip(rows(base, name), rows(folder, name), strict=True)):
            if x == y:
                continue
            key = name, i
            require(set(y) == set(x), key)
            changed = {k for k in x if x[k] != y[k]}
            require(changed <= {"mesh", "rates", "size", "replay", "ids", "edits", "position",
                                "normal", "idx", "indices", "pairs", "loc", "middle", "caps"}, (key, changed))
            if "mesh" in changed:
                require(slots.valid(y["mesh"]), key)
            if "edits" in changed:
                for a, b in zip(x["edits"], y["edits"], strict=True):
                    for field in ("layout", "signature", "valid"):
                        require(a.get(field) == b.get(field), (key, field))
                    for field in ("fresh", "frozen"):
                        require((field in a) == (field in b), key)
                        if isinstance(b.get(field), dict):
                            for metric in ("normal", "worst"):
                                if metric in a[field] and a[field][metric] < 1e-6:
                                    require(b[field][metric] < 1e-6, (key, metric))
    after = root/"after"
    for name in ("near", "randomized"):
        for x, y in zip(rows(PRIOR/"after", name), rows(after, name), strict=True):
            require(dict(x, mesh=y["mesh"], replay=y["replay"], size=y["size"]) == y, name)
            require(slots.valid(y["mesh"]) and max(y["replay"]) < 1e-8, name)
    for name in ("rails", "randomized_rails"):
        records = rows(after, name)
        for x, y in zip(rows(PRIOR/"after", name), records, strict=True):
            require(x["spec"] == y["spec"] and x["edits"] == y["edits"], name)
        motion(records, name)
    exchange(after)
    require(rows(after, "raw") == rows(PRIOR/"after", "raw"), "raw STEP records")
    cases = check_frames(rows(after, "frames"), rows(FRAME_BASE, "screen")[::2])
    frame_motion(after, cases, False, restored=True)


def slopes(folder):
    baseline = folder.name == "before"
    counts = Counter()
    metrics = defaultdict(list)
    cases = product((-1e-5, -5e-5, -.0001, -.001, -.1), (False, True),
                    (48, 96, 128, 192, 256, 384, 512, 768, 1024))
    inputs = rows(folder, "resolution")
    if baseline:
        require(inputs == rows(PRIOR/"after", "resolution"), "baseline replay")
    for case, row, geometry, diffs in zip(cases, inputs, rows(folder, "chord"),
                                          rows(folder, "differences"), strict=True):
        gap, reverse, segments = case
        for record in (row, geometry["spec"], diffs):
            require((record["gap"], record["reverse"], record["segments"]) == case, case)
        require(row["mesh"] == geometry["mesh"] == diffs["mesh"] and slots.valid(row["mesh"]), case)
        expected = reference(gap)
        require(expected == tuple(diffs["target"]) and row["rates"] == diffs["rate"], case)
        require(max(diffs["replay"]) < 1e-8, case)
        for label, actual, target in zip(("radius", "translation"), row["rates"], expected[1:], strict=True):
            err = abs(actual/target-1.)
            counts[label] += int(err < .01)
            counts["wrong"] += int(actual*target <= 0.)
            metrics[label].append(err)
        metrics["vertices"].append(row["mesh"]["vertices"])
        metrics["cap stations"].append(geometry["rings"][0]["count"])
        metrics["volume bias"].append(abs(row["mesh"]["signed_mm3"]/expected[0]-1.))
        truth = np.array([row["mesh"]["signed_mm3"], *row["rates"]])-expected
        for ring in geometry["rings"]:
            require(ring["count"] == len(ring["angles"]), case)
            bias = np.array(ring["predicted"])
            negative = [v for v in ring["angles"] if v[0] < 0.]
            if len(negative) == 2:
                # A four-corner fan projects its center to the cylinder.
                # Subtract the pyramid over the chord rectangle, including
                # the derivative of the sagitta and the base width.
                angle, dr, dx = np.subtract(*negative[::-1])
                r = 1.7
                height = 10.
                area = 2*r*r*np.sin(angle/2)*(1-np.cos(angle/2))/3
                da = r*r*(np.cos(angle/2)-np.cos(angle))/3
                bias -= height*np.array([area, 2*area/r+dr*da, dx*da])
                counts["fan"] += 1
            metrics["chord residual"].append(max(abs(bias-truth)))
        for (j, frac), edit in zip(product((0, 1), (.02, .01, .005)), diffs["edits"], strict=True):
            require((edit["j"], edit["frac"]) == (j, frac)
                    and edit["step"] == min(-gap, 1e-5)*frac, case)
            require(edit["transpose"] < 1e-7, case)
            for mode in ("fresh", "frozen"):
                z = edit[mode]
                require(z["probes"] == [dict(valid=True, layout=True, signature=True)]*2, case)
                for key in ("pos", "norm", "rate"):
                    scale = max(abs(diffs[key][j]), 1e-4)
                    metrics[mode+" "+key].append(abs(z[key]-diffs[key][j])/scale)
                metrics[mode+" velocity"].append(z["velocity"])
    require(counts.pop("fan") == 20, "ten four-corner fans on two caps")
    print(folder.name, "mesh slopes", counts)
    require(counts == (dict(radius=58, translation=18, wrong=40) if baseline
                       else dict(radius=90, translation=90, wrong=0)), counts)
    for key, v in metrics.items():
        print(key, len(v), "median p95 max", *np.quantile(v, [.5, .95, 1.]))
        if key.startswith(("fresh", "frozen")):
            require(len(v) == 540 and max(v) < 1e-4, key)
    require(max(metrics["chord residual"]) < 1e-8, "chord decomposition")


def solid_rates(row):
    # Integrate the circular sector outside the plane minus the
    # triangle between the two crossing rays. Hold the branch fixed.
    with mp.workdps(60):
        k = row["scale"]
        radius = mp.mpf(1.7*k)
        d = mp.mpf(12.*k)-mp.mpf(12.*k-1.7*k+row["depth"])
        angle = mp.radians(-row["angle"])
        chord = angle < mp.acos(d/radius)

        def volume(r, offset):
            beta = mp.acos(offset/r)
            second = angle if chord else beta
            length = offset*(mp.tan(beta)+mp.tan(second))
            segment = (r*r*(beta+second)-offset*length)/2
            return 10*k*(12*k*10*k-mp.pi*r*r/2+segment)

        return [float(mp.diff(lambda r: volume(r, d), radius)),
                -float(mp.diff(lambda v: volume(radius, v), d))]


def neighbors(root):
    data = [rows(root/k, "neighbors") for k in ("before", "after")]
    require(len(data[0]) == 184, "neighbor coverage")
    for x, y in zip(*data, strict=True):
        require(np.allclose(x["truth"], solid_rates(x), rtol=1e-8, atol=1e-10), x)
        for key in ("group", "scale", "angle", "shift", "depth", "segments", "reverse", "truth"):
            require(x[key] == y[key], key)
    for label, records in zip(("before", "after"), data):
        for name in ("neighbors", "random", "transition"):
            sub = [r for r in records if r["group"] == name]
            result = Counter()
            for r in sub:
                require(slots.valid(r["mesh"]), r)
                result["radius"] += int(abs(r["rates"][0]/r["truth"][0]-1.) < .01)
                result["translation"] += int(abs(r["rates"][1]/r["truth"][1]-1.) < .01)
                result["wrong"] += int(r["rates"][1] < 0.)
                if label == "after" and r["span"] > np.pi/16:
                    require(max(abs(np.array(r["rates"])/r["truth"]-1)) < .01, r)
                for e in r["edits"]:
                    require(e["valid"], e)
                    if "error" in e:
                        result["recapture" if "sampling changed" in e["error"] else "refused"] += 1
                    else:
                        require(e["replay"] and e["same"] and max(e["distance"], e["normal"]) < 1e-8, e)
                        result["replay"] += 1
            print(label, name, len(sub), result)
            fields = ("radius", "translation", "wrong", "replay", "refused", "recapture")
            expected = {
                ("before", "neighbors"): (0, 0, 48, 96, 0, 0),
                ("before", "random"): (42, 0, 84, 238, 18, 0),
                ("before", "transition"): (0, 0, 8, 0, 16, 0),
                ("after", "neighbors"): (42, 42, 6, 96, 0, 0),
                ("after", "random"): (108, 96, 20, 236, 18, 2),
                ("after", "transition"): (8, 8, 0, 0, 16, 0),
            }
            require(tuple(result[k] for k in fields) == expected[label, name], result)


def timing(root):
    old, new = [rows(root/key, "paired") for key in ("before", "after")]
    truth = [rows(root/key, "resolution") for key in ("before", "after")]
    remaining = set(product(range(90), range(10)))
    groups = defaultdict(list)
    for x, y in zip(old, new, strict=True):
        i, j = x["case"], x["iteration"]
        remaining.remove((i, j))
        require((i, j) == (y["case"], y["iteration"]) and x["order"]+y["order"] == 1, i)
        for rec, source in zip((x, y), truth):
            require(rec["vertices"] == source[i]["mesh"]["vertices"] and rec["rate"] == source[i]["rates"], i)
        if j:
            for key in ("capture", "reverse", "replay", "vertices"):
                groups[key].append([x[key], y[key]])
    require(not remaining, "timing coverage")
    print("peak RSS KiB", *[max(x["rss"] for x in q) for q in (old, new)])
    for key, pairs in groups.items():
        a = np.array(pairs)
        print(key, len(a), "median", np.median(a, axis=0), "p95", np.quantile(a, .95, axis=0),
              "median ratio", np.median(a[:, 1]/a[:, 0]))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    root = parser.parse_args().root
    for name in ("before", "after"):
        slopes(root/name)
    neighbors(root)
    controls(root)
    timing(root)
