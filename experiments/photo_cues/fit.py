"""Paired single-frame experiment. Reads isolated packets only. CPU, mm."""
from pathlib import Path
import json
from time import perf_counter
import numpy as np
import torch
import torch.nn.functional as F
from scipy.ndimage import distance_transform_edt
from scipy.spatial import cKDTree

from benchmarks.photo_input import sha
from parts import Camera, KINDS, initial, build, geometry, trace, dcad

ROOT = Path("scratch/packets")
ARMS = ["outline", "normal", "depth", "both", "zoom_normal", "zoom_depth", "zoom_both"]


def boundary(mask):
    # Pixel centers immediately inside the silhouette.
    return np.nonzero(mask & ~(np.roll(mask, 1, 0) & np.roll(mask, -1, 0)
                               & np.roll(mask, 1, 1) & np.roll(mask, -1, 1)))


def standard(x):
    return (x-x.mean()) / x.std().clamp_min(1e-10)


def robust(squared):
    return 2*((1+squared).sqrt()-1).mean()


class Observation:
    def __init__(self, packet, folder):
        self.camera = Camera(packet["camera"])
        self.obs = {}
        for name in ("obs", "zoom"):
            with np.load(folder/(name+".npz")) as data:
                if name == "obs":
                    self.mask = data["mask"]
                self.obs[name] = (torch.from_numpy(data["disp"]).double(),
                                  torch.from_numpy(data["normal"]).double().permute(2, 0, 1)[None])
        self.xy = np.column_stack(boundary(self.mask)[::-1]) + .5
        self.tree = cKDTree(self.xy)
        self.core = distance_transform_edt(self.mask) > 4
        l, t, r, b = packet["prompt"]["box"]
        self.crop = np.s_[max(t-40, 0):b+40, max(l-40, 0):r+40]

    def loss(self, mesh, arm):
        v, f, n, _ = mesh
        cam = self.camera
        vc = cam.transform(v)
        hits = trace(vc.detach().numpy(), f.numpy(), cam.rays[self.crop])
        ids = np.full((320, 320), -1, dtype=np.int32)
        ids[self.crop] = hits["primID"].reshape(ids[self.crop].shape)
        visible = ids >= 0
        edge = boundary(visible)
        overlap = self.core & visible
        if overlap.sum() < 100 or not len(edge[0]):
            raise ValueError("lost overlap")
        uv = np.zeros((320, 320, 2))
        uv[self.crop] = np.stack([hits["u"], hits["v"]], -1).reshape(uv[self.crop].shape)

        def sample(index):
            face = torch.from_numpy(ids[index]).long()
            bc = torch.from_numpy(uv[index])
            weights = torch.cat([1-bc.sum(1, keepdim=True), bc], 1)[..., None]
            tri = vc[f[face].long()]
            return (tri*weights).sum(1), tri, face, weights

        # Bidirectional contour distances with fixed material correspondences
        # for one backward pass. Recompute visibility on the next proposal.
        points = sample(edge)[0]
        xy = np.column_stack(edge[::-1]) + .5
        projected = cam.project(points)
        nearest = self.tree.query(xy)[1]
        reverse = cKDTree(xy).query(self.xy)[1]
        target = torch.from_numpy(self.xy)
        residual = torch.cat([projected-target[nearest], projected[reverse]-target])
        contour = robust(residual.square().sum(1)/4)
        total = contour
        stats = dict(contour=contour.item(), iou=float((self.mask & visible).sum() /
                                                       (self.mask | visible).sum()))
        if arm == "outline":
            return total, stats
        disp, normals = self.obs["zoom" if arm.startswith("zoom") else "obs"]
        index = np.nonzero(overlap)
        # Limit work without favoring any particular feature.
        stride = max(1, len(index[0])//3000)
        index = tuple(a[::stride] for a in index)
        points, tri, face, weights = sample(index)
        if arm.endswith(("normal", "both")):
            # DSINE orients normals along the camera ray. Sample its field at
            # moving CAD material points to propagate errors across creases.
            pred = -F.normalize((n[face]*weights).sum(1) @ cam.rot, dim=-1)
            grid = (cam.project(points)/160-1)[None, None]
            truth = F.grid_sample(normals, grid, align_corners=False)[0, :, 0].T
            cosine = (pred*F.normalize(truth, dim=-1)).sum(1).clamp(-1, 1)
            cue = robust((1-cosine)/.10)
            total = total + cue
            stats["normal"] = cue.item()
        if arm.endswith(("depth", "both")):
            # Optical depth at a fixed pixel by intersecting the local plane.
            ray = torch.from_numpy(cam.rays[index]).double()
            plane = F.normalize(torch.linalg.cross(tri[:, 1]-tri[:, 0],
                                                    tri[:, 2]-tri[:, 0]), dim=-1)
            dot = (plane*ray).sum(1)
            good = dot.abs() > .10
            inv = dot[good] / (plane*points).sum(1)[good]
            cue = robust(((standard(inv)-standard(disp[index][good]))/.50).square())
            total = total + cue
            stats["depth"] = cue.item()
        return total, stats


def fit(obs, kind, seed, arm):
    start = perf_counter()
    models = build(kind, seed)
    x0 = torch.tensor(list(seed.values()), dtype=torch.float64)
    scale = x0*.15
    scale[-3:] = torch.tensor([12., 12., .30 if kind in ("box", "handled") else 0.])
    if "wall" in seed:
        scale[-4], scale[-5] = 1.5, .12 if kind == "plate" else .045
    q = torch.zeros_like(x0, requires_grad=True)
    opt = torch.optim.Adam([q], lr=.105)
    history, failures = [], []
    signatures = None
    best = float("inf")
    for i in range(36):
        if i in (18, 28):
            opt.param_groups[0]["lr"] *= .4
        opt.zero_grad(set_to_none=True)
        x = x0+scale*q
        try:
            mesh = geometry(models, x, signatures)
            if signatures is None:
                signatures = mesh[-1]
            data, stats = obs.loss(mesh, arm)
            loss = data + .10*q.square().mean()
            if not torch.isfinite(loss):
                raise ValueError("nonfinite loss")
            loss.backward()
            if not torch.isfinite(q.grad).all():
                raise ValueError("nonfinite gradient")
        except (dcad.CadBuildError, dcad.TopologyChangedError,
                dcad.UnsupportedSurfaceError, ValueError) as exc:
            failures.append([i, str(exc)])
            if not history:
                raise
            with torch.no_grad():
                q.copy_(incumbent)
            opt.state.clear()
            opt.param_groups[0]["lr"] *= .5
            continue
        if loss.item() < best:
            incumbent = q.detach().clone()
            best = loss.item()
            history.append(dict(step=i, loss=best, **stats, x=x.detach().tolist()))
        opt.step()
        with torch.no_grad():
            q.clamp_(-1.5, 1.5)
    return dict(history=history, failures=failures, seconds=perf_counter()-start)


def main():
    torch.set_num_threads(1)
    data = dict(binary=dcad._dcad.__file__, sha=sha(Path(dcad._dcad.__file__)),
                torch=torch.__version__, rows={})
    for name, kind in KINDS.items():
        d = ROOT/name
        packet = json.loads((d/"input.json").read_text())
        assert packet["view_index"] == 0 and packet["rgb_sha256"] == sha(d/"rgb.png")
        meta, zoom = [json.loads((d/(k+".json")).read_text()) for k in ("meta", "zoom")]
        assert sha(d/"obs.npz") == meta["obs_sha"] and sha(d/"zoom.npz") == zoom["obs_sha"]
        obs = Observation(packet, d)
        seed = initial(kind, packet)
        row = dict(kind=kind, packet=packet, seed=seed, meta=meta, zoom=zoom, fits={})
        data["rows"][name] = row
        for arm in ARMS:
            result = fit(obs, kind, seed, arm)
            row["fits"][arm] = result
            print(name, arm, round(result["seconds"], 2), len(result["failures"]),
                  result["history"][-1], flush=True)
            Path("scratch/partial.json").write_text(json.dumps(data, allow_nan=False))
    with Path("frozen.json").open("x") as out:
        json.dump(data, out, allow_nan=False, indent=1)


if __name__ == "__main__":
    main()
