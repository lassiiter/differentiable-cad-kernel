"""Compare actual adaptive triangle edges and their velocities with OCCT."""
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np
import OCP

from fixture_summary import text
from patch_second import parse
from rational_motion import roof

EXE = Path("target/occt_inner/quad131.exe")
OUT = Path("docs/results/occt_inner/fixtures")
FRACTIONS = [.125, .375, .625, .875]


def sample(s, uv):
    return np.array([s.Value(u, v).Coord() for u, v in uv])


def norm(a):
    return np.linalg.norm(a, axis=-1)


def check_edges(s, mesh, row):
    tri = np.frombuffer(mesh, "<f8").reshape(-1, 3, 5)
    assert len(tri) == row["tris"] - 10
    p, ids = np.unique(tri.reshape(-1, 5), axis=0, return_inverse=True)
    assert len(p) == row["nodes"] - 4
    err = norm(p[:, 2:] - sample(s, p[:, :2])).max()
    assert err < 1e-10
    i = ids.reshape(-1, 3)
    edges = np.stack([i, np.roll(i, -1, axis=1)], axis=-1).reshape(-1, 2)
    pairs, counts = np.unique(np.sort(edges, axis=1), axis=0, return_counts=True)
    assert sum(counts == 1) == 4 and counts.max() == 2
    a, b = p[pairs[:, 0]], p[pairs[:, 1]]
    d = b[:, 2:] - a[:, 2:]
    peaks = []
    for t in FRACTIONS:
        uv = (1-t)*a[:, :2] + t*b[:, :2]
        h = sample(s, uv) - a[:, 2:]
        alpha = np.clip((d*h).sum(axis=1)/(d*d).sum(axis=1), 0, 1)
        sag = norm(h - d*alpha[:, None])
        angle = 2*np.arctan2(norm(np.cross(h, d-h)), (h*(d-h)).sum(axis=1))
        for label, v in [("chord", sag), ("angle", angle)]:
            j = int(v.argmax())
            peaks.append(dict(t=t, metric=label, peak=float(v[j]),
                              endpoints=[a[j].tolist(), b[j].tolist()]))
    return dict(edges=len(pairs), max_position=float(err), peaks=peaks)


def check():
    log = text("adapt_test131.log")
    assert "1 passed; 0 failed" in log
    grids = [parse(line) for line in log.splitlines() if "grid=" in line]
    probes = [parse(line) for line in log.splitlines() if "probe=" in line]
    assert len(grids) == 14 and len(probes) == 182
    assert len({(r["grid"], r["chord"], r["angle"]) for r in grids}) == 14
    before = json.loads((OUT/"rational_report130.json").read_text())["adaptive"]
    after, edge_checks = {}, {}
    for multi, name in [(False, "single"), (True, "multi")]:
        h = 1e-4
        l, s, r = [roof(multi, t) for t in (-h, 0, h)]
        for q in probes:
            if q["probe"] != multi:
                continue
            a, b, c = [np.array(x.Value(*q["uv"]).Coord()) for x in (l, s, r)]
            q.update(reference=b.tolist(), rate_fd=((c-a)/(2*h)).tolist(),
                     position_error=float(norm(b-q["point"])),
                     rate_error=float(norm((c-a)/(2*h)-q["rate"])))
            assert q["position_error"] < 1e-10 and q["rate_error"] < 1e-6
        after[name] = [parse(x) for x in text(f"adaptive131_{name}.log").splitlines()]
        assert len(after[name]) == 4
        for q in after[name]:
            assert q["peak"] < q["chord"] and q["open"] == q["bad"] == q["flipped"] == 0
        for row in grids:
            if row["grid"] != multi:
                continue
            raw = subprocess.check_output([str(EXE), name, "grid", str(row["chord"]),
                                           str(row["angle"])], input=b"")
            key = hashlib.sha256(raw).hexdigest()
            if key not in edge_checks:
                edge_checks[key] = check_edges(s, raw, row)
            check = edge_checks[key]
            row.update(mesh=key)
            for metric in ("chord", "angle"):
                peak = max(q["peak"] for q in check["peaks"] if q["metric"] == metric)
                row["peak_"+metric] = peak
            print(name, row["chord"], row["angle"], row["nodes"], row["peak_chord"], row["peak_angle"])
    result = dict(ocp=OCP.__version__, executable=hashlib.sha256(EXE.read_bytes()).hexdigest(),
                  step=h, before=before, after=after, grids=grids, probes=probes, edges=edge_checks)
    (OUT/"adaptive131.json").write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    check()
