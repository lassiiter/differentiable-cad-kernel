"""Quantify source rounding before evaluating fourth-generation OCCT exports."""
from decimal import Decimal
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import tempfile

from cadquery import Compound, Vertex

from assembly_fourth import OUT, boundary, check, environment, recenter, reference, single

WORLD = (10**9, -2*10**9, 3*10**9)
POINT = re.compile(r"#(\d+)\s*=\s*CARTESIAN_POINT\('',\s*\(([^)]+)\)\s*\);")


def shift_source(src, dst):
    # Specific to these ten flat OCCT files. Preserve the world frame and
    # all pcurve coordinates. Decimal subtraction uses the source text.
    s = src.read_text(encoding="ascii")
    assert "Open CASCADE Model" in s and s.count("MANIFOLD_SOLID_BREP(") == 1
    assert "AXIS2_PLACEMENT_3D('',#12,#13,#14)" in s
    pts = {}
    counts = dict(uv=0, origin=0)

    def change(m):
        p = [Decimal(q) for q in m[2].split(",")]
        if len(p) == 2:
            counts["uv"] += 1
            return m[0]
        if m[1] == "12":
            assert p == [0, 0, 0]
            counts["origin"] += 1
            return m[0]
        xyz = [x-y for x, y in zip(p, WORLD, strict=True)]
        assert max(map(abs, xyz)) < 100 and len(xyz) == 3
        pts[m[1]] = list(map(float, xyz))
        return m[0].replace(m[2], ",".join(f"{x:.18f}" for x in xyz))

    shifted, n = POINT.subn(change, s)
    assert n == s.count("CARTESIAN_POINT(") and counts["origin"] == 1 and counts["uv"]
    ids = re.findall(r"VERTEX_POINT\('',#(\d+)\)", s)
    assert len(ids) == s.count("VERTEX_POINT(") > 0
    dst.write_text(shifted, encoding="ascii")
    return [pts[k] for k in ids]


def main(version):
    fit = json.loads((OUT/"far_fit167.json").read_bytes())["trials"]
    base = Path("target/occt_inner")
    rows = []
    with tempfile.TemporaryDirectory(dir=base) as scratch:
        for i, spec in enumerate(fit):
            if spec["t"] != 1e9:
                continue
            name = f"cq{i}.step"
            src = base/"far_step167"/name
            last = base/f"far_export{version}_4"/name
            a = Path(scratch)/name
            b = Path(scratch)/("final"+name)
            pts = shift_source(src, a)
            origin = recenter(last, b)
            delta = tuple(float(x-y) for x, y in zip(origin, WORLD))
            rewritten = base/f"far_export{version}"/name
            c = Path(scratch)/("rewritten"+name)
            orig = recenter(rewritten, c)
            step1 = single(c).translate(tuple(float(x-y) for x, y in zip(orig, WORLD)))
            first = single(a)
            final = single(b).translate(delta)
            ctrl = reference(spec["kind"], spec["steps"][-1]["x"])
            # Each written vertex is compared to all control faces, avoiding
            # assumptions about coincident or differently located seams.
            shell = Compound.makeCompound(ctrl.Faces())
            distances = [Vertex.makeVertex(*p).distance(shell) for p in pts]
            row = dict(name=name, source=sha256(src.read_bytes()).hexdigest(),
                       step1=sha256(rewritten.read_bytes()).hexdigest(),
                       mid=check(step1, (0, 0, 0)), first_change=step1.Volume()-first.Volume(),
                       later_change=final.Volume()-step1.Volume(), to_first=boundary(final, step1),
                       from_first=boundary(step1, final), initial_to_source=boundary(step1, first),
                       initial_from_source=boundary(first, step1),
                       final=sha256(last.read_bytes()).hexdigest(), points=pts, distances=distances,
                       before=check(first, (0, 0, 0)), after=check(final, (0, 0, 0)),
                       control=ctrl.Volume(), source_error=first.Volume()-ctrl.Volume(),
                       change=final.Volume()-first.Volume(), to_source=boundary(final, first),
                       from_source=boundary(first, final), to_control=boundary(first, ctrl),
                       from_control=boundary(ctrl, first))
            rows.append(row)
            print(name, row["before"]["ok"], max(distances), row["source_error"], row["change"],
                  max(row[k]["max_mm"] for k in ("to_source", "from_source")))
    assert len(rows) == 10
    (OUT/f"assembly_source{version}.json").write_text(json.dumps(
        dict(environment=environment(), rows=rows), indent=2, allow_nan=False)+"\n")


if __name__ == "__main__":
    main(int(sys.argv[1]))
