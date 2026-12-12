"""Test four STEP re-export generations, including the original failure witnesses."""
import json
import hashlib
from pathlib import Path
import sys
from assembly_audit import load, OUT


def check(stage):
    assert (stage["solids"],stage["missing"],stage["open"],stage["bad_step_edges"]) == (1,0,0,0)
    assert len(stage["trials"]) == 3
    for n, row in zip([96,192,384],stage["trials"],strict=True):
        assert row["n"] == n and row["flat"] == row["bad"] == row["open"] == 0
        assert row["f"] and row["v"] and row["volume"]>0


def main(version):
    raw = json.loads((OUT/f"assembly_audit{version}.json").read_bytes())["far"]
    controls = load(f"seam_controls{version}.log")
    assert len(controls)==8 and all("trials" in q for q in controls.values())
    def healed(d):
        return any(n.startswith("restored cylindrical seam") for n in d["notes"])
    assert [k for k,v in controls.items() if healed(v)]==["paired.step"]
    assert {k for k,v in raw.items() if healed(v)} == {f"cq{i}.step" for i in range(22,30)}
    later = [load(f"far_import{version}_{i}.log") for i in range(2,5)]
    flat = {name for name in raw if not name.startswith("placed")}
    assert len(flat) == 100 and all(set(q)==flat for q in later)
    rows = []
    for name in sorted(flat):
        first = raw[name]
        seq = [first, first["again"]]
        for stage in later:
            prev, next_read = seq[-1],stage[name]
            for attr in ("topology","trials","notes","instances"):
                assert prev[attr] == next_read[attr], (name,attr)
            seq.append(next_read["again"])
        for stage in seq:
            check(stage)
        assert all(not healed(stage) for stage in seq[1:])
        top = [q["topology"] for q in seq]
        meshes = [[[t["v"],t["f"]] for t in q["trials"]] for q in seq]
        volume = [[t["volume"] for t in q["trials"]] for q in seq]
        hashes = []
        for suffix in ["", "_2", "_3", "_4"]:
            contents = (Path(f"target/occt_inner/far_export{version}{suffix}")/name).read_bytes()
            hashes.append(hashlib.sha256(contents).hexdigest())
        drift = [max(abs(x-y) for x,y in zip(volume[0],v,strict=True)) for v in volume[1:]]
        rows.append(dict(name=name, topology=top, meshes=meshes, volume=volume, drift=drift, hashes=hashes))
    summary = {}
    for group in ("fit", "cq", "move", "shift"):
        b=[r for r in rows if r["name"].startswith(group)]
        summary[group]=dict(count=len(b), topology_changes=sum(any(t!=r["topology"][0] for t in r["topology"]) for r in b),
                            mesh_changes=sum(any(t!=r["meshes"][0] for t in r["meshes"]) for r in b),
                            byte_changes=sum(len(set(r["hashes"]))>1 for r in b),
                            max_drift=[max(r["drift"][j] for r in b) for j in range(4)])
    print(summary)
    (OUT/f"assembly_repeat{version}.json").write_text(json.dumps(dict(summary=summary,controls=controls,rows=rows),
                                                                indent=2,allow_nan=False)+"\n")


if __name__=="__main__":
    main(int(sys.argv[1]))
