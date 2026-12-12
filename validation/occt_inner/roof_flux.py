"""Surface quadrature and shape derivatives for the round roof fixture."""
from pathlib import Path
from subprocess import check_output
import json

import numpy as np

from roof_bore_fit import fit, central, measure, OUT, SCALE, STARTS


def observe(p, n):
    exe = Path("target/occt_inner/roof_flux163.exe")
    lines = check_output([str(exe), str(n), *map(str, p)], text=True).splitlines()
    assert lines[:-1] == ["faces=7"]
    v, j = json.loads(lines[-1])
    return np.array(v)/SCALE, np.array(j).T/SCALE[:, None]


def main():
    data = dict(checks=[], fits=[])
    for x in STARTS + [[2., .6, 9.4, .5], [2., 4., 4., 3.9]]:
        p = np.array(x)
        a, j = observe(p, 32)
        b, k = observe(p, 64)
        ref = measure(p)
        for h in [.0005, .00025]:
            occt = central(measure, p, h)
            fd = central(lambda q: observe(q, 32)[0], p, h)
            row = dict(x=x, h=h, values=a.tolist(), jac=j.tolist(), ref=ref.tolist(),
                       occt_fd=occt.tolist(), fresh_fd=fd.tolist(),
                       value_gap=float(abs(a-ref).max()), occt_error=float(abs(j-occt).max()),
                       fresh_error=float(abs(j-fd).max()), grid_gap=float(max(abs(a-b).max(), abs(j-k).max())))
            data["checks"].append(row)
            print(x, h, row["fresh_error"], row["occt_error"], row["value_gap"], flush=True)
    for label in ["fit", "noise"]:
        cases = json.loads((OUT/f"bore_{label}162.json").read_text())["fits"]
        for i in range(0, len(cases), 2):
            t = cases[i]
            target = np.array(t["target"])
            x, hist = fit(target, t["start"], False, native=observe, levels=[(32, 12)])
            ref = measure(x)
            row = dict(label=label, index=i, x=x.tolist(), history=hist, measured=ref.tolist(),
                       residual=float(np.linalg.norm(ref-target)), error=float(max(abs(x-t["truth"]))),
                       occt_gap=float(max(abs(x-cases[i+1]["result"]))))
            print(label, i, row["error"], row["occt_gap"], flush=True)
            data["fits"].append(row)
    (OUT/"bore_flux163.json").write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
