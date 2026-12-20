"""Time fresh f64 captures on the first development cut, including rejected builds."""
import argparse
import json
from pathlib import Path
import resource
from time import perf_counter

import torch

import solidgrad as dc
from probe_stock_rotation import header, model, samples


def run():
    data = dict(**header(), rows=[])
    i, s, angles = next(samples(False))
    for grid in (False, True):
        p = model(s["x"], s["sign"], s["reverse"], fixed=True, grid=grid, pure=True)
        for run_id in range(4):
            for angle in angles:
                t = torch.tensor([*s["x"], angle], dtype=torch.float64, requires_grad=True)
                row = dict(i=i, grid=grid, run=run_id, angle=angle)
                start = perf_counter()
                try:
                    result = p.forward_with_normals(t, circle_segments=48, height_segments=1,
                                                    mesh_dtype=t.dtype, retain_handle=True)
                except dc.SolidGradError as e:
                    row["ms"] = 1000.*(perf_counter()-start)
                    row["error"] = str(e)[:300]
                else:
                    row["ms"] = 1000.*(perf_counter()-start)
                    row["vertices"] = len(result[0])
                    del result
                data["rows"].append(row)
    data["peak_rss_kib"] = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    args.output.write_text(json.dumps(run(), allow_nan=False, indent=2)+"\n")
