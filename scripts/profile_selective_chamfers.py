"""Time each successful stage on the six one-parameter box chamfer controls."""

import argparse
import hashlib
import json
from pathlib import Path
import resource
import subprocess
from time import perf_counter_ns

import numpy as np
import dcad._dcad
from probe_box_blends import model, PARAMETERS


def sample(scope, d):
    p = model("chamfer", scope, d)
    row = dict(scope=scope, size_mm=d, trials=[])
    for i in range(4):
        q = {}
        row["trials"].append(q)
        try:
            start = perf_counter_ns()
            step = p._rust.export_step_bytes([d])
            q["step_ms"] = (perf_counter_ns()-start)/1e6
            q["bytes"] = len(step)
            start = perf_counter_ns()
            h = p.capture([d], circle_segments=48)
            q["capture_ms"] = (perf_counter_ns()-start)/1e6
            q["vertices"] = len(h.vertices_f64_bytes())//24
            rng = np.random.default_rng(473)
            w, z = [rng.standard_normal(len(b)//8).tobytes() for b in
                    (h.vertices_f64_bytes(), h.corner_normals_f64_bytes())]
            start = perf_counter_ns()
            h.backward_with_normals_bytes(w, z)
            q["reverse_ms"] = (perf_counter_ns()-start)/1e6
        except Exception as exc:
            q["error"] = repr(exc)[:300]
    return row


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    report = dict(revision=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                  sha256=hashlib.sha256(Path(dcad._dcad.__file__).read_bytes()).hexdigest(), rows=[])
    for scope in ("one", "vertical"):
        for d in PARAMETERS:
            row = sample(scope, d)
            report["rows"].append(row)
            report["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
            args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
            print(scope, d, row["trials"][-1], flush=True)
