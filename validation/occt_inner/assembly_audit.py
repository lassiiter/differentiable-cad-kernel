"""Compare the named occurrences in the Rust APIs with OCCT world corners."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from fixture_summary import text
from rational_reference import OUT


def load(log):
    return {q["name"]: q["result"] for q in map(json.loads, text(log).splitlines())}


def compare(name, q, expected):
    # Match by name, never by nearest occurrence. OCCT returned the leaf
    # blocks in construction order (the permuted case swapped their links).
    order = [f"Block{i}" for i in range(3)]
    if name == "nested.step":
        order.append("Foot")
    if name == "scattered.step":
        order = [f"member{i}" for i in range(12)]
    assert sorted(order) == sorted(q["names"]) and len(order) == len(expected["vertices"])
    rows = []
    for key, points, mat in zip(q["names"], q["corners"], q["instances"], strict=True):
        m = np.asarray(mat)
        p = np.array(points)
        assert p.shape == (8, 3)
        world = p @ m[:3, :3].T + m[:3, 3]
        i = order.index(key)
        vertices = np.array(expected["vertices"][i])
        distances = np.linalg.norm(world[:, None]-vertices[None, :], axis=2)
        direct = np.array(q["direct"][key]).T
        if name == "nested.step" and key != "Foot":
            # OCCT writes the single subassembly usage with an empty name.
            direct = np.array(q["direct"][""]).T @ direct
        rows.append(dict(name=key, center=float(np.linalg.norm(world.mean(axis=0)-expected["centers"][i])),
                         boundary=max(distances.min(axis=0).max(), distances.min(axis=1).max()).item(),
                         rotation=float(abs(np.linalg.det(m[:3, :3])-1)),
                         api=float(abs(direct-m).max())))
    return rows


def main(version):
    ref = json.loads((OUT/"assembly_reference169.json").read_bytes())["cases"]
    native = load(f"assembly{version}.log")
    assert len(ref) == 8 and set(ref) == set(native)
    audit = {}
    for name, q in native.items():
        src = Path("target/occt_inner/assemblies169")/name
        assert hashlib.sha256(src.read_bytes()).hexdigest() == ref[name]["hash"]
        assert (q["solids"], q["missing"], q["open"], q["bad_step_edges"]) == (1, 0, 0, 0)
        audit[name] = compare(name, q, ref[name])
    rows = [r for seq in audit.values() for r in seq]
    summary = {k:max(r[k] for r in rows) for k in ["center", "boundary", "rotation", "api"]}
    summary.update(n=len(rows), wrong=sum(r["boundary"]>1e-7 for r in rows))
    print(summary)
    for name, seq in audit.items():
        print(name, max(r["boundary"] for r in seq),max(r["api"] for r in seq))
    placed = json.loads((OUT/"far_placement167.json").read_bytes())["rows"]
    far = load(f"far_import{version}.log")
    assert len(far) == 120 and len(placed) == 20
    errors = []
    for trial in placed:
        name = f'placed{trial["index"]}.step'
        assert hashlib.sha256((Path("target/occt_inner/far_step167")/name).read_bytes()).hexdigest() == trial["sha256"]
        m = np.eye(4)
        m[:3, 3] = trial["location"][0]
        assert len(far[name]["instances"]) == 1
        errors.append(float(abs(m-far[name]["instances"][0]).max()))
    summary["placement_errors"] = errors
    print("Incorrect placements",sum(e!=0 for e in errors))
    for q in far.values():
        for body in [q]+([q["again"]] if "again" in q else []):
            assert (body["solids"], body["missing"], body["open"], body["bad_step_edges"]) == (1, 0, 0, 0)
            assert [r["n"] for r in body["trials"]] == [96,192,384]
            assert all(r["flat"] == r["bad"] == r["open"] == 0 and r["volume"]>0 for r in body["trials"])
    exe = Path(f"target/occt_inner/far_import{version}.exe")
    (OUT/f"assembly_audit{version}.json").write_text(json.dumps(dict(
        executable=hashlib.sha256(exe.read_bytes()).hexdigest(), summary=summary, errors=audit,
        raw=native, far=far), allow_nan=False, indent=2)+"\n")
    if version != 169:
        assert max(errors) == 0 and summary["boundary"] < 1e-7 and summary["api"] < 1e-10


if __name__ == "__main__":
    main(int(sys.argv[1]))
