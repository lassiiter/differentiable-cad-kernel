"""Check the two previously budget-limited cases on actual refined meshes."""
import hashlib
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

from adaptive_patch import OUT, check_edges, norm, sample
from fixture_summary import text
from patch_second import parse
from rational_motion import roof

ROUND = int(sys.argv[1]) if len(sys.argv) > 1 else 134
assert ROUND in (132, 133, 134)
EXE = Path(f"target/occt_inner/quad_local{ROUND}.exe")


def main():
    log = text(f"local_test{ROUND}.log")
    assert "1 passed; 0 failed" in log
    rows = [parse(line) for line in log.splitlines() if "grid=" in line]
    probes = [parse(line) for line in log.splitlines() if "probe=" in line]
    fresh = [parse(line) for line in log.splitlines() if "fresh=" in line]
    assert len(rows) == len(fresh) == 2 and len(probes) == 26
    before = json.loads((OUT/"adaptive_limit131.json").read_text())
    ordinary = json.loads((OUT/"adaptive131.json").read_text())["grids"]
    control = [parse(line) for line in text(f"adapt_test{ROUND}.log").splitlines() if "grid=" in line]
    assert len(control) == len(ordinary) == 14
    for g, f in zip(control, ordinary, strict=True):
        assert all(g[k] == f[k] for k in ("grid", "angle", "chord", "nodes", "tris"))
        assert g["max"] < 1e-6
    h = 1e-4
    for multi, name, row in zip([False, True], ["single", "multi"], rows, strict=True):
        assert row["grid"] == multi and row["max"] < 1e-6
        s = roof(multi)
        raw = subprocess.check_output([str(EXE), name, "grid", "0.0001", "0"], input=b"")
        tri = np.frombuffer(raw, "<f8").reshape(-1, 3, 5)
        assert np.all(np.cross(tri[:, 1, 2:]-tri[:, 0, 2:], tri[:, 2, 2:]-tri[:, 0, 2:])[:, 2] > 0)
        audit = check_edges(s, raw, row)
        peak = max(r["peak"] for r in audit["peaks"] if r["metric"] == "chord")
        if ROUND >= 133:
            assert peak <= row["chord"]
        check = parse(text(f"peaks{ROUND}_{name}.log"))
        assert check["bad"] == check["open"] == check["flipped"] == 0
        assert check["nodes"] == row["nodes"] and check["chord"] == row["chord"]
        row.update(mesh=hashlib.sha256(raw).hexdigest(), surface=audit, peak=peak,
                   previous=before[name]["peak"], vertical=check)
        sub = [q for q in probes if q["probe"] == multi]
        assert len(sub) == 13
        uv = np.array([q["uv"] for q in sub])
        l, r = [sample(roof(multi, t), uv) for t in (-h, h)]
        for q, p, d in zip(sub, sample(s, uv), (r-l)/(2*h), strict=True):
            q.update(reference=p.tolist(), rate_fd=d.tolist(),
                     position_error=float(norm(p-q["point"])), rate_error=float(norm(d-q["rate"])))
            assert q["position_error"] < 1e-10 and q["rate_error"] < 1e-6
        print(name, row["nodes"], peak, check["peak"], audit["max_position"])
    result = dict(executable=hashlib.sha256(EXE.read_bytes()).hexdigest(), step=h,
                  fresh=fresh, refined=rows, probes=probes, ordinary=control)
    if ROUND >= 134:
        result["volumes"] = [parse(line) for line in log.splitlines() if "flux=" in line]
        result["rebuilt"] = [parse(line) for line in log.splitlines() if "rebuilt=" in line]
        assert len(result["volumes"]) == 2 and len(result["rebuilt"]) == 6
    (OUT/f"local{ROUND}.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main()
