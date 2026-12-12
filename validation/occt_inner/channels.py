"""Independent Manifold CSG on exactly the same triangle operands as Rust."""
from collections import Counter
from importlib.metadata import version
from pathlib import Path
import hashlib
import json
import math
import subprocess
import sys

import manifold3d as md
import numpy as np

ANGLES = [*range(0, 360, 3), 6, 45, 48, 52, 58, 60, 88, 90, 96, 100, 105, 200]
COLUMNS = [(a+.7, r) for a in ANGLES for r in (33.5, 34.5, 35.5)]


def read(path):
    return (np.fromfile(path.with_suffix(".f32"), "<f4").reshape(-1, 3).astype(float),
            np.fromfile(path.with_suffix(".u32"), "<u4").reshape(-1, 3).astype(np.uint64))


def solid(mesh):
    s = md.Manifold(md.Mesh64(*mesh))
    assert s.status() == md.Error.NoError and not s.is_empty()
    return s


def rays(mesh):
    v, f = mesh
    a, b, c = v[f].transpose((1, 0, 2))
    u, w = b-a, c-a
    det = u[:, 0]*w[:, 1]-u[:, 1]*w[:, 0]
    lo = np.minimum(a, np.minimum(b, c))
    hi = np.maximum(a, np.maximum(b, c))
    result = []
    for angle, r in COLUMNS:
        x, y = r*math.cos(math.radians(angle)), r*math.sin(math.radians(angle))
        i = np.flatnonzero((abs(det) > 1e-12) & (lo[:, 0] <= x) & (x <= hi[:, 0])
                           & (lo[:, 1] <= y) & (y <= hi[:, 1]))
        dx, dy = x-a[i, 0], y-a[i, 1]
        s = (dx*w[i, 1]-dy*w[i, 0])/det[i]
        t = (dy*u[i, 0]-dx*u[i, 1])/det[i]
        keep = (s >= -1e-9) & (t >= -1e-9) & (s+t <= 1+1e-9)
        z = a[i, 2]+s*u[i, 2]+t*w[i, 2]
        result.append(sorted(z[keep].tolist()))
    return result


def compare(mesh, ref):
    v, f = mesh
    a, b, c = v[f].transpose((1, 0, 2))
    vol = float((a*np.cross(b, c)).sum()/6)
    counts = Counter((i, j) for t in f.tolist() for i, j in zip(t, t[1:]+t[:1]))
    bad = sum(n != 1 or counts[j, i] != 1 for (i, j), n in counts.items())
    delta = []
    worst = 0.
    for column, got, expected in zip(COLUMNS, rays(mesh), ref):
        distance = None if len(got) != len(expected) else max(
            (abs(x-y) for x, y in zip(got, expected)), default=0.)
        if distance is not None:
            worst = max(worst, distance)
        if distance is None or distance > 1e-3:
            delta.append(dict(column=column, z=got, reference=expected))
    pieces = None
    if not bad:
        s = md.Manifold(md.Mesh64(v, f))
        if s.status() == md.Error.NoError:
            pieces = sorted(m.volume() for m in s.decompose())
    return dict(triangles=len(f), volume=vol, bad_directed=bad, component_volumes=pieces,
                max_matched_mm=worst, discrepancies=delta)


def main(folder, output):
    binary = Path("target/occt_inner/cargo/release/occt-channels.exe")
    rows = []
    exact = solid(read(folder/"stock"))
    tools = sorted(folder.glob("tool*.f32"))
    assert len(tools) == 15
    for i, tool in enumerate(tools):
        exact = exact-solid(read(tool))
        assert exact.status() == md.Error.NoError
        m = exact.to_mesh64()
        ref = rays((m.vert_properties, m.tri_verts))
        raw = compare(read(folder/f"raw{i:02}"), ref)
        cut = compare(read(folder/f"cut{i:02}"), ref)
        stages = {k: compare(read(folder/f"{k}{i:02}"), ref) for k in ("stripped", "local")}
        rows.append(dict(tool=tool.stem, reference_volume=exact.volume(),
                         reference_components=len(exact.decompose()), raw=raw, cut=cut, **stages))
        print(tool.stem, len(raw["discrepancies"]), len(cut["discrepancies"]),
              cut["component_volumes"], cut["volume"]-exact.volume(), flush=True)
    data = dict(head=subprocess.check_output(["git", "rev-parse", "HEAD"], text=True).strip(),
                binary_sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                manifold=version("manifold3d"), numpy=np.__version__, columns=len(COLUMNS),
                distinct=len(set(COLUMNS)), tolerance_mm=.001, cuts=rows)
    output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(Path("target/occt_inner/channels")/sys.argv[1], Path(sys.argv[2]))
