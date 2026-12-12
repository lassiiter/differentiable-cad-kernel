"""CPU dcad and Embree helpers. All coordinates in mm, camera right/down/forward."""
import numpy as np
import torch
import dcad
from embreex.rtcore_scene import EmbreeScene
from embreex.mesh_construction import TriangleMesh

from benchmarks.photo_geometry import footprint, init, programs, handle_outline

KINDS = dict(bowl="bowl", mug="handled", plate="plate", mustard_bottle="waisted",
             bleach_cleanser="bottle", tomato_soup_can="taper", sugar_box="box",
             cracker_box="box", potted_meat_can="box")
OPEN = ("bowl", "plate", "handled")


def initial(kind, packet):
    stock = footprint(packet["camera"], packet["prompt"])
    seed = init(kind, stock)
    if kind in OPEN:
        pose = {k: seed.pop(k) for k in ("x", "y", "yaw")}
        # A shallow dish vs a deep vessel. Keep the inner floor independent
        # of outer height and independently vary the interior wall slope.
        seed["floor_fraction"] = 0.28 if kind == "plate" else 0.10
        seed["wall"] = 3.0
        seed.update(pose)
    return seed


def build(kind, seed):
    if kind not in OPEN:
        return programs(kind, seed)

    def component(handle):
        m = dcad.Model()
        p = {k: m.param(k, v) for k, v in list(seed.items())[:-3]}
        if handle:
            solid = m.extrude(handle_outline(p), (0, -10, 0), origin=(0, 5, 0),
                              x_dir=(1, 0, 0), y_dir=(0, 0, 1))
        else:
            a, b, h = p["base_radius"], p["rim_radius"], p["height"]
            wall, floor = p["wall"], p["floor_fraction"] * h
            outer = [(a, 0)]
            if kind == "bowl":
                outer += [(a+(b-a)*0.48, h*0.22), (a+(b-a)*0.81, h*0.60)]
            if kind == "plate":
                outer += [(a+(b-a)*0.56, h*0.66)]
            outer.append((b, h))
            inside = [(r-wall, z) for r, z in reversed(outer[1:])]
            solid = m.revolve([(0, 0), *outer, *inside, (a-wall, floor), (0, floor)])
        return m.compile(solid)

    return [component(False)] + ([component(True)] if kind == "handled" else [])


def geometry(models, x, signatures=None, *, native=False):
    vs, fs, ns, sigs = [], [], [], []
    for i, m in enumerate(models):
        v, f, n, attr, _, meta = m.forward_with_normals(
            x[:-3], probe_h=1e-6, circle_segments=64, height_segments=2, mesh_dtype=torch.float64,
            expected_signature=None if signatures is None else signatures[i])
        fs.append(f + sum(map(len, vs)))
        if x.requires_grad and not native and len(v) > 8:
            # The installed native position VJP failed the fresh mesh check.
            # Use new dcad captures for those derivatives only.
            params = x[:-3].detach()
            h = torch.where(params < 1., 1e-4, 2e-3)
            jac = []
            for step in torch.eye(len(params), dtype=x.dtype)*h:
                def probe(theta):
                    verts, faces, _ = m.forward(theta, circle_segments=64, height_segments=2,
                                                mesh_dtype=torch.float64,
                                                expected_signature=meta.signature)
                    if faces.shape != f.shape or verts.shape != v.shape or (verts-v.detach()).abs().max() > .1:
                        raise ValueError("probe tessellation changed")
                    return verts
                jac.append((probe(params+step)-probe(params-step))/(2*step.sum()))
            v = v.detach() + torch.einsum("i,ijk->jk", x[:-3]-params, torch.stack(jac))
        vs.append(v)
        ns.append(n[attr.long()])
        sigs.append(meta.signature)
    c, s, z = x[-1].cos(), x[-1].sin(), x[-1]*0
    rot = torch.stack([c, s, z, -s, c, z, z, z, z+1]).reshape(3, 3)
    pos = torch.stack([x[-3], x[-2], z])
    return torch.cat(vs) @ rot + pos, torch.cat(fs), torch.cat(ns) @ rot, sigs


class Camera:
    def __init__(self, camera):
        p = np.asarray(camera["proj"])
        self.f = torch.tensor([160*p[0, 0], -160*p[1, 1]])
        self.center = torch.tensor([160*(1-p[0, 2]), 160*(1-p[1, 2])])
        cv = np.array(camera["view"])[:3] * np.array([[1], [-1], [-1]])
        self.rot = torch.tensor(cv[:, :3].T)
        self.offset = torch.tensor(cv[:, 3]*1000)
        xy = np.indices((320, 320))[::-1].transpose(1, 2, 0) + 0.5
        rays = (xy-self.center.numpy()) / self.f.numpy()
        self.rays = np.dstack([rays, np.ones((320, 320))]).astype("f")

    def project(self, v):
        return self.f*v[..., :2]/v[..., 2:] + self.center

    def transform(self, v):
        return v @ self.rot + self.offset


def trace(v, f, rays):
    scene = EmbreeScene()
    mesh = TriangleMesh(scene, np.ascontiguousarray(v, "f"), np.ascontiguousarray(f, "i"))
    rays = np.ascontiguousarray(rays.reshape(-1, 3), "f")
    return scene.run(np.zeros_like(rays), rays, output=1)
