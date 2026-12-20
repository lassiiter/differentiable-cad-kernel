"""Time the three native calls independently on the stepped plate programs."""
import argparse
import json
from pathlib import Path
import random
import resource
from time import perf_counter_ns

import torch

from validate_stepped_cavities import cases, pilot, plan


def sample(p):
    t = p.initial_theta(dtype=torch.float64)
    a = perf_counter_ns()
    handle = p.capture(t, circle_segments=48)
    b = perf_counter_ns()
    m = handle.plate_moments()
    c = perf_counter_ns()
    jac = handle.plate_moments_jacobian()
    d = perf_counter_ns()
    return dict(capture=(b-a)/1e6, values=(c-b)/1e6, jacobian=(d-c)/1e6, moments=m, rates=jac)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    specs = list(cases())
    plans = [plan(s) for s in specs]
    rng = random.Random(969017)
    data = dict(**pilot.header(), rows=[dict(spec=s, first=sample(p), repeats=[])
                                        for s, p in zip(specs, plans, strict=True)])
    for _ in range(8):
        for i in rng.sample(range(len(specs)), len(specs)):
            data["rows"][i]["repeats"].append(sample(plans[i]))
    data["rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    args.output.write_text(json.dumps(data, allow_nan=False)+"\n")
    print("24 programs, eight repeats, peak KiB", data["rss_kib"])
