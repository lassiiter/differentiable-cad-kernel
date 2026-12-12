"""Gate intermediate topology, volumes and rays, then measure the final boundary."""
import hashlib
import json
import sys
from importlib.metadata import version
from pathlib import Path

import channels
from channel_dense import boundary, broken_links


def run(folder, n):
    cuts = []
    mesh = channels.read(folder/"stock")
    assert len(mesh[0]) == n*6, (n, len(mesh[0]))
    exact = channels.solid(mesh)
    tools = sorted(folder.glob("tool*.f32"))
    assert len(tools) == 15
    for i, tool in enumerate(tools):
        exact = exact-channels.solid(channels.read(tool))
        assert exact.status() == channels.md.Error.NoError
        m = exact.to_mesh64()
        ref = (m.vert_properties, m.tri_verts)
        actual = channels.read(folder/f"cut{i:02}")
        row = channels.compare(actual, channels.rays(ref))
        errors = row["discrepancies"]
        links = broken_links(actual[1])
        ratio = abs(row["volume"]/exact.volume()-1)
        count = len(exact.decompose())
        passed = (len(row["component_volumes"] or []) == count == 1 and not links
                  and not row["bad_directed"] and not errors and ratio <= 1e-6)
        row.update(tool=tool.stem, broken_links=links, reference_volume=exact.volume(),
                   reference_components=count, volume_rel=ratio, discrepancies=errors[:5],
                   total_discrepancies=len(errors), ok=passed)
        cuts.append(row)
    forward = boundary(actual, ref)
    reverse = boundary(ref, actual)
    channels.COLUMNS = [(.137+.25*i, 33.45+.33*j) for i in range(1440) for j in range(7)]
    dense = channels.compare(actual, channels.rays(ref))
    errors = dense["discrepancies"]
    dense.update(total_discrepancies=len(errors), discrepancies=errors[:8])
    binary = Path("target/occt_inner/cargo/release/occt-channels.exe")
    return dict(manifold=version("manifold3d"), vtk=version("vtk"), n=n, cuts=cuts,
                sha256=hashlib.sha256(binary.read_bytes()).hexdigest(), dense=dense,
                to_ref=forward, from_ref=reverse,
                ok=all(r["ok"] for r in cuts) and not errors
                and max(forward["max_mm"], reverse["max_mm"]) < .001)


if __name__ == "__main__":
    n = int(sys.argv[1])
    prefix = sys.argv[3] if len(sys.argv) > 3 else "tube"
    result = run(Path("target/occt_inner/channels")/f"{prefix}{n}", n)
    print(n, [r["tool"] for r in result["cuts"] if not r["ok"]], result["dense"]["total_discrepancies"],
          result["to_ref"]["max_mm"], result["from_ref"]["max_mm"])
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, allow_nan=False)+"\n")
