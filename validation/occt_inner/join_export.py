"""Check the full OCCT transfer, including material outside any returned solid."""
from pathlib import Path
import json
import sys

from taper_handle import OUT, cq, solidgrad, environment, parts, sha256, stats


def export(model, theta, path, ref, capture):
    out = dict(reference=stats(ref))
    assert out["reference"]["valid"] and out["reference"]["solids"]==1
    sentinel = b"preserve previous artifact on failure"
    path.write_bytes(sentinel)
    try:
        if capture:
            handle = model.capture(theta, circle_segments=192)
            out["mesh"] = handle.volume
            path.write_bytes(handle.export_step_bytes())
        else:
            model.export_step(theta,path)
    except solidgrad._solidgrad.SolidGradError as exc:
        out.update(refused=True, error=str(exc), unchanged=path.read_bytes()==sentinel)
        return out
    solids = cq.importers.importStep(str(path)).vals()
    out.update(refused=False, digest=sha256(path.read_bytes()).hexdigest(), roots=len(solids), ok=False)
    if len(solids)!=1:
        return out
    s = solids[0]
    out.update(whole=stats(s), children=[a.ShapeType() for a in s])
    if len(s.Solids())==1:
        only = s.Solids()[0]
        out.update(solid=stats(only), relative=s.Volume()/ref.Volume()-1)
        out["ok"] = (s.isValid() and only.isValid() and len(s.Shells())==len(only.Shells())
                     and len(s.Faces())==len(only.Faces()) and len(s.Edges())==len(only.Edges())
                     and abs(out["relative"])<1e-4 and abs(only.Volume()/ref.Volume()-1)<1e-4)
    return out


def run(n):
    rows = []
    path = Path(f"target/occt_inner/handle_check{n}.step")
    for i, case in enumerate(json.loads(Path(__file__).with_name("handle218.json").read_bytes())["trials"]):
        m, cup, grip, stock, arm = parts(case)
        ref = stock.fuse(arm)
        tests = [("cup",cup,stock), ("handle",grip,arm)]
        for yaw in [0,90,180,-45]:
            base = cup.rotate(0,0,yaw) if yaw else cup
            tests += [(f"join{yaw}",base.union(grip),ref), (f"reverse{yaw}",grip.union(base),ref)]
        for name, part, control in tests:
            for capture in [False,True]:
                item = export(m.compile(part),[],path,control,capture)
                item.update(index=i,kind=name,capture=capture)
                rows.append(item)
                print(i,name,capture,item.get("ok"),item.get("relative"),item.get("error","")[-85:],flush=True)
    import mug
    for key, x in mug.TRIALS.items():
        for capture in [False,True]:
            ctrl = mug.build(key,x,False)
            item = export(mug.build(key,x,True),x,path,ctrl,capture)
            item.update(kind=key,capture=capture)
            rows.append(item)
            print(key,capture,item.get("ok"),item.get("error","")[-85:],flush=True)
    (OUT/f"join{n}.json").write_text(json.dumps(dict(environment=environment(),rows=rows),
                                            indent=2,allow_nan=False)+"\n")
    return all(r.get("ok") or (r["kind"].startswith(("join","reverse")) and r.get("unchanged")
        and any(s in r["error"] for s in ("CLOSED_SHELL","BooleanFallback"))) for r in rows)


if __name__ == "__main__":
    raise SystemExit(int(not run(int(sys.argv[1]))))
