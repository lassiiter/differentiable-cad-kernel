"""Check paired historical / corrected runs including timing and failure evidence."""
import hashlib
import json
from pathlib import Path
import sys

from fixture_summary import ROOT, text
from opening_repair import results


def comparison(folder):
    sha = {n:hashlib.sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()
           for n in (54,56,57)}
    def read(name, n, size, failed):
        path = folder/f"{name}{n}.json"
        data = json.loads(path.read_text(encoding="utf8"))
        assert data["environment"]["sha256"]["_dcad.pyd"] == sha[n], path
        rows = data["cases"]
        assert len(rows) == size and sum(not r["ok"] for r in rows) == failed, path
        return rows
    out = dict(packages=sha, turns={}, small_angles={}, varied={})
    for n in sha:
        sharp = read("opening_sharp",n,4,int(n == 54))
        assert all(r["gradient"]["ok"] for r in sharp)
        turns = read("opening_turn",n,44,8 if n == 54 else 0)
        assert all(r["step"]["ok"] and r["boundary"]["ok"] for r in turns)
        assert len({(r["angle"],r["pair"],r["rotate_first"]) for r in turns}) == 44
        out["turns"][n] = dict(failed=sum(not r["ok"] for r in turns),
            min_area=min(r["min_area64"] for r in turns),
            bad_edges=sum(r["mesh"]["bad_directed_edges"] for r in turns),
            max_volume_rel=max(r["mesh"]["error"]["volume_rel"] for r in turns),
            max_mm=max(r["boundary"][k]["max_mm"] for r in turns for k in ("to_ref","from_ref")))
    for n in (54,57):
        tiny = read("opening_small_angle",n,18,7 if n == 54 else 0)
        assert len({(r["angle"],r["rotate_first"]) for r in tiny}) == 18
        assert all(len(r["probes"]) == 2 and len(r["native"]) == 16 for r in tiny)
        assert all(r["rotate_first"] for r in tiny if not r["ok"])
        out["small_angles"][n] = dict(failed_angles=[r["angle"] for r in tiny if not r["ok"]],
            position_mm=max(r["error_mm"] for r in tiny),
            occt_mm=max(r["occt_error_mm"] for r in tiny),
            derivative=max(r["analytic_error"] for r in tiny),
            fd={k:max(p["errors"][k] for r in tiny for p in r["probes"])
                for k in ("fresh","frozen","occt")})
        varied = read("opening_varied",n,32,15 if n == 54 else 0)
        assert all(r["shape"]["step"]["ok"] and r["shape"]["boundary"]["ok"] for r in varied)
        assert len({(r["pair"],r["index"]) for r in varied}) == 32
        assert all(len(r["probes"]) == 2 and len(r["jacobian"]) == 5 for r in varied)
        out["varied"][n] = dict(failed=sum(not r["ok"] for r in varied),
            slivers=sum(r["shape"]["mesh"]["min_area"] <= 1e-12 for r in varied),
            bad_meshes=sum(bool(r["shape"]["mesh"]["bad_directed_edges"]) for r in varied),
            failed_grad=sum(r["jac_error"] >= 1e-8 for r in varied),
            scaled_jac=max(r["jac_error"] for r in varied),
            scaled_fd={k:max(p["error"][k] for r in varied for p in r["probes"])
                       for k in ("fresh","frozen","occt")},
            volume_rel=max(r["shape"]["mesh"]["error"]["volume_rel"] for r in varied),
            max_mm=max(r["shape"]["boundary"][k]["max_mm"]
                       for r in varied for k in ("to_ref","from_ref")))
        inputs = [(r["z"],r["direction"],r["pair"]) for r in varied]
        if n == 54:
            baseline = inputs
        else:
            assert inputs == baseline
    return out


if __name__ == "__main__":
    output = Path(sys.argv[1])
    summary = comparison(output.parent)
    summary["focused56"] = text("window56.log")
    assert "4 passed; 0 failed" in summary["focused56"]
    if (ROOT/"pytest57loaded.log").is_file():
        summary["loaded"] = text("pytest57loaded.log")
        if "failed" in summary["loaded"]:
            assert "synthesis_ms" in summary["loaded"] and "1 failed, 27 passed" in summary["loaded"]
    summary["regression"] = results(output.parent,57)
    print({k:v for k,v in summary.items() if k in ("turns","small_angles","varied")})
    output.write_text(json.dumps(summary,indent=2,allow_nan=False)+"\n",encoding="utf8")
