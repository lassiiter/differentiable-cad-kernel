"""Compare three paired batches of through-cut timings on the same machine."""

import argparse
import json
import math
from pathlib import Path
import statistics


def batch(prefix):
    """Require identical inputs, builds, settings and output sizes within a batch."""
    reports = [json.loads(Path(f"{prefix}-{i}.json").read_text()) for i in (1, 2, 3)]
    reference = reports[0]
    workload = []
    keys = ("build_step", "capture", "replay", "normals", "velocity", "reverse")
    times = {}
    for report in reports:
        for k in ("revision", "sha256", "system", "python", "threads"):
            if report[k] != reference[k]:
                raise ValueError(f"inconsistent {k} for {prefix}")
        workload.append([{k: v for k, v in row.items() if k != "ms"} for row in report["rows"]])
        if workload[-1] != workload[0]:
            raise ValueError(f"workload changed within {prefix}")
        for row in report["rows"]:
            for k in keys:
                samples = row["ms"][k]["warm"]
                if len(samples) != 5 or not all(math.isfinite(x) and x > 0 for x in samples):
                    raise ValueError(f"invalid {k} samples in {prefix}")
                key = (row["circle"], row["segments"], k)
                times.setdefault(key, []).append(statistics.median(samples))
    if len(times) != 4*len(keys) or any(len(v) != 3 for v in times.values()):
        raise ValueError(f"incomplete timing matrix for {prefix}")
    print(prefix, reference["revision"], "max RSS (KiB)", max(r["peak_rss_kib"] for r in reports))
    return (reference["system"], reference["python"], reference["threads"], workload[0]), times


def compare(before, after, *, mesh_change=False):
    old_work, old = batch(before)
    new_work, new = batch(after)
    if mesh_change:
        if old_work[:3] != new_work[:3]:
            raise ValueError("different host settings")
        for a, b in zip(old_work[3], new_work[3], strict=True):
            if any(a[k] != b[k] for k in ("x", "circle", "segments")):
                raise ValueError("different inputs")
            print("circle" if a["circle"] else "square", a["segments"],
                  "vertices", a["vertices"], b["vertices"],
                  "normals", a["split_normals"], b["split_normals"])
        print("Descriptive comparison with changed tessellation. The fixed-workload gate does not apply.")
    elif old_work != new_work:
        raise ValueError("different host settings, inputs or output sizes")
    ok = True
    print("tool segments operation baseline_ms candidate_ms min_ms max_ms speedup")
    for circle in (False, True):
        for n in (24, 48):
            for k in ("build_step", "capture", "replay", "normals", "velocity", "reverse"):
                key = (circle, n, k)
                a, b = statistics.median(old[key]), statistics.median(new[key])
                speedup = a/b
                flag = "investigate" if b > 1.1*a else ""
                print("circle" if circle else "square", n, k,
                      *(round(v, 4) for v in (a, b, min(new[key]), max(new[key]), speedup)), flag)
                if not mesh_change and k == "reverse" and speedup < 3:
                    ok = False
    return ok


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("before", type=Path, help="baseline file prefix without -1.json")
    parser.add_argument("after", type=Path, help="candidate file prefix without -1.json")
    parser.add_argument("--mesh-change", action="store_true",
                        help="report costs at equal inputs when vertex counts change, without scoring speed")
    args = parser.parse_args()
    raise SystemExit(int(not compare(args.before, args.after, mesh_change=args.mesh_change)))
