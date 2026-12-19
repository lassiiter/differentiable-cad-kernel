"""Recheck the discrete and continuous radius derivative comparisons."""

import argparse
import itertools
import json
from pathlib import Path

from check_bore_study import require
from probe_fillet_refinement import GRIDS, PARAMETERS, SIZE, reference
from validate_bore_arrays import STEPS
from validate_opening_replay import valid


def baseline(data):
    require(data["size"] == list(SIZE), "box")
    worst = 0.
    for row, (r, n) in zip(data["rows"], itertools.product(PARAMETERS, GRIDS), strict=True):
        require(row["x"] == [r] and row["segments"] == n and not row["ok"], (r, n))
        require(row["seeding"]["local_probe_steps"] == 1 and row["seeding"]["full_fallback_params"] == 0
                and valid(row["base"]) and valid(row["rounded"]) and row["discrete"], (r, n))
        mm3, slope = reference(r)
        shape_error = abs(row["mm3"]/mm3-1)
        slope_error = abs(row["slope"]/slope-1)
        require(abs(shape_error-row["relative_volume"]) < 1e-12
                and abs(slope_error-row["relative_slope"]) < 1e-12, (r, n))
        require(row["continuous"] == (max(shape_error, slope_error) < .01)
                and row["continuous"] == (n >= 64 or (n == 48 and r > .25)), (r, n))
        for q, p, h in zip(row["slopes"], row["probes"], STEPS, strict=True):
            require(q["h"] == p["h"] == h and p["parameter"] == 0, (r, n, h))
            gap = max(abs(q[key]/row["slope"]-1) for key in ("fresh", "replay"))
            require(abs(gap-q["max_rel"]) < 1e-12 and gap < 1e-6, (r, n, h))
            require(p["ok"] and max(p["errors"].values()) < 1e-6, (r, n, h))
            worst = max(worst, gap)
            for b, sign in zip(p["ends"], (1, -1), strict=True):
                require(b["sign"] == sign and b["ok"] and b["signature"] and b["same_layout"]
                        and max(b["position_mm"], b["normal"]) < 1e-7 and valid(b["mesh"])
                        and valid(b["replay"]) and min(b["rounded_cos"], b["rounded_replay_cos"]) > 0,
                        (r, n, h, sign))
    print("12 radius/grid settings, 48 signed edits, worst relative discrete slope difference", worst)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("report", type=Path)
    baseline(json.loads(parser.parse_args().report.read_bytes()))
