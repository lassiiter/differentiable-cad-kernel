"""Independent surface samples, vertical intersections and vertex links."""
from collections import defaultdict
from importlib.metadata import version
from pathlib import Path
import json
import sys

import numpy as np
from vtkmodules.util.numpy_support import numpy_to_vtk, numpy_to_vtkIdTypeArray
from vtkmodules.vtkCommonCore import mutable, vtkPoints
from vtkmodules.vtkCommonDataModel import vtkCellArray, vtkPolyData, vtkStaticCellLocator

import channels


def boundary(source, target):
    points = vtkPoints()
    points.SetData(numpy_to_vtk(np.ascontiguousarray(target[0]), deep=True))
    cells = vtkCellArray()
    cells.SetData(3, numpy_to_vtkIdTypeArray(target[1].flatten().astype(np.int64), deep=True))
    surface = vtkPolyData()
    surface.SetPoints(points)
    surface.SetPolys(cells)
    assert surface.GetNumberOfCells() == len(target[1])
    locator = vtkStaticCellLocator()
    locator.SetDataSet(surface)
    locator.BuildLocator()
    v, f = source
    edges = np.concatenate([f[:, [0, 1]], f[:, [1, 2]], f[:, [2, 0]]])
    edges = np.unique(np.sort(edges, axis=1), axis=0)
    samples = np.vstack([v, v[edges].mean(1), v[f].mean(1)])
    closest, cell, sub, d2 = [0.]*3, mutable(0), mutable(0), mutable(0.)
    distances = []
    for p in samples:
        locator.FindClosestPoint(p, closest, cell, sub, d2)
        assert int(cell) >= 0
        distances.append(float(d2)**.5)
    return dict(n=len(samples), p99=float(np.percentile(distances, 99)),
                max_mm=max(distances), worst=samples[np.argmax(distances)].tolist(),
                above_005=sum(d > .005 for d in distances))


def broken_links(f):
    # Each oriented one-ring must be a single cycle, including vertices
    # that would look closed to an edge-only check.
    links = defaultdict(list)
    for a, b, c in f.tolist():
        links[a].append((b, c))
        links[b].append((c, a))
        links[c].append((a, b))
    bad = []
    for v, edges in links.items():
        adj = dict(edges)
        start = cur = edges[0][0]
        while cur in adj:
            cur = adj.pop(cur)
        if adj or start != cur or len(dict(edges)) != len(edges):
            bad.append(v)
    return bad


def main(out, case_name="fixed"):
    root = Path("target/occt_inner/channels")
    folder = root/case_name
    exact = channels.solid(channels.read(folder/"stock"))
    links = []
    for i, tool in enumerate(sorted(folder.glob("tool*.f32"))):
        exact = exact-channels.solid(channels.read(tool))
        links.append(broken_links(channels.read(folder/f"cut{i:02}")[1]))
    assert len(links) == 15
    mesh = exact.to_mesh64()
    ref = (mesh.vert_properties, mesh.tri_verts)
    channels.COLUMNS = [(.137+.25*i, 33.45+.33*j) for i in range(1440) for j in range(7)]
    reference = channels.rays(ref)
    data = dict(vtk=version("vtk"), columns=len(reference), fixed_broken_links=links)
    for case in ["diag", case_name]:
        for pattern in ("stock.*", "tool*"):
            for item in folder.glob(pattern):
                assert item.read_bytes() == (root/case/item.name).read_bytes()
        actual = channels.read(root/case/"cut14")
        row = channels.compare(actual, reference)
        discrepancies = row["discrepancies"]
        row["wrong_count"] = sum(len(x["z"]) != len(x["reference"]) for x in discrepancies)
        row["total_discrepancies"] = len(discrepancies)
        row["discrepancies"] = discrepancies[:12]
        row["to_reference"] = boundary(actual, ref)
        row["from_reference"] = boundary(ref, actual)
        data[case] = row
        print(case, {k: v for k, v in row.items() if k != "discrepancies"})
    out.write_text(json.dumps(data, allow_nan=False, indent=2)+"\n")


if __name__ == "__main__":
    main(Path(sys.argv[1]), *sys.argv[2:])
