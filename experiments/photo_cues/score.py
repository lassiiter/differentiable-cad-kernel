"""Only this process reads scans, after every prediction is frozen."""
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import torch
import trimesh
from scipy.ndimage import distance_transform_edt

from benchmarks.photo_input import sha
from idr.metrics import compute_exact_chamfer_mm
from parts import build, geometry, Camera, trace, KINDS, OPEN, dcad
from fit import ARMS


def render(cam, vertices, faces):
    v = cam.transform(torch.as_tensor(vertices, dtype=torch.float64)).numpy()
    hit = trace(v, faces, cam.rays)
    depth = hit["tfar"].reshape(320, 320).astype(float)
    depth[hit["primID"].reshape(320, 320) < 0] = np.nan
    z = ((cam.rays*depth[..., None]-cam.offset.numpy()) @ np.linalg.inv(cam.rot.numpy()))[..., 2]
    return depth, z


def relief(z, mask, patch):
    high = np.nanpercentile(z[mask], 95)
    center = np.nanmedian(z[patch])
    return dict(high=high, center=center, relief=high-center, hits=int(np.isfinite(z[patch]).sum()))


def compare(row, path):
    cam = Camera(row["packet"]["camera"])
    ref = trimesh.load(path, force="mesh", process=False)
    vs = np.asarray(ref.vertices)*1000
    fs = np.asarray(ref.faces, dtype=np.int32)
    rd, rz = render(cam, vs, fs)
    mask = np.isfinite(rd)
    core = distance_transform_edt(mask) > 4
    y, x = np.nonzero(mask)
    cy, cx = (y.min()+y.max())/2, (x.min()+x.max())/2
    yy, xx = np.indices(mask.shape)
    patch = core & ((yy-cy)**2+(xx-cx)**2 <= (.08*min(np.ptp(y), np.ptp(x)))**2)
    scores = {}
    result = dict(scan=path.parent.parent.name, sha=sha(path), rays=int(core.sum()), scores=scores)
    if row["kind"] in OPEN:
        result["reference"] = relief(rz, core, patch)
    models = build(row["kind"], row["seed"])
    xs = {"seed": list(row["seed"].values())}
    xs.update({arm: fit["history"][-1]["x"] for arm, fit in row["fits"].items()})
    for arm, params in xs.items():
        v, f, _, _ = geometry(models, torch.tensor(params, dtype=torch.float64))
        v, f = v.numpy(), f.numpy()
        d, z = render(cam, v, f)
        covered = np.isfinite(d)
        valid = core & covered
        err = (d-rd)[valid]
        bias = np.median(err)
        missing = int((core & ~covered).sum())

        def mae(a):
            return (np.abs(a).sum()+50*missing)/core.sum()

        surface = compute_exact_chamfer_mm(v/1000, f, vs/1000, fs, n_samples=20000,
                                           seed=0, device="cpu")
        rec = dict(centered=mae(err-bias), absolute=mae(err), bias=bias, missed=missing,
                   surface=surface, coverage=float(valid.sum()/core.sum()))
        if "reference" in result:
            r = relief(z, core, patch)
            rec.update(profile=r, recess=abs(r["relief"]-result["reference"]["relief"]))
        scores[arm] = rec
    return result


def summary(rows):
    report = {}
    for arm in ["seed", "outline", *ARMS[1:]]:
        def pairs(key):
            return np.array([[r["scores"][a][key] for a in (arm, "outline")]
                             for r in rows.values() if key in r["scores"][arm]])
        metrics = {k: pairs(k)[:, 0].mean() for k in
                   ("centered", "absolute", "surface", "coverage", "recess")}
        for key in ("centered", "surface", "recess"):
            a, b = pairs(key).T
            metrics[key+"_wins"] = int((a < b).sum())
        metrics["gain"] = 1-metrics["centered"]/pairs("centered")[:, 1].mean()
        metrics["passes"] = bool(arm not in ("seed", "outline") and metrics["gain"] >= .05
                                 and metrics["centered_wins"] >= 6 and metrics["recess_wins"] >= 2
                                 and metrics["surface"] <= pairs("surface")[:, 1].mean())
        report[arm] = metrics
    return report


def main():
    torch.set_num_threads(1)
    frozen = Path("frozen.json")
    data = json.loads(frozen.read_text())
    assert list(data["rows"]) == list(KINDS)
    assert all(list(row["fits"]) == ARMS for row in data["rows"].values())
    assert sha(Path(dcad._dcad.__file__)) == data["sha"]
    result = dict(frozen_sha=sha(frozen), protocol_sha=sha(Path("protocol.md")), rows={})
    for name, row in data["rows"].items():
        path, = Path(sys.argv[1]).glob("???_"+name+"/gt_eval_only/tsdf_nontextured.ply")
        result["rows"][name] = compare(row, path)
        print(name, "scored", flush=True)
    result["summary"] = summary(result["rows"])
    assert sha(frozen) == result["frozen_sha"]
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, allow_nan=False))
    print(json.dumps(result["summary"], indent=2))


if __name__ == "__main__":
    main()
