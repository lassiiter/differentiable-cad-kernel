"""Draw docs/figures/teaser.png: how one bracket moves with each of its dimensions.

Needs matplotlib. Run from the repository root.
"""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import torch

import solidgrad as sg

PARAMS = [("thickness", "wall thickness"), ("fillet", "fillet radius"), ("hole", "hole radius")]


def bracket():
    m = sg.Model()
    t, r, h = m.param("thickness", 9.0), m.param("fillet", 10.0), m.param("hole", 7.0)
    # An L profile whose inner corner is rounded, 40 deep, with a hole in each leg.
    s = m.sketch()
    s.move_to(0, 0).line_to(64, 0).line_to(64, t).line_to(t + r, t)
    s.arc_to(t, t + r, center=(t + r, t + r), ccw=False)
    s.line_to(t, 56).line_to(0, 56).close()
    solid = s.extrude(40.0)
    solid = solid - m.cylinder(h, 40.0).rotate(-90.0, 0.0, 0.0).translate(44.0, -10.0, 20.0)
    solid = solid - m.cylinder(h, 40.0).rotate(0.0, 90.0, 0.0).translate(-10.0, 38.0, 20.0)
    return m.compile(solid)


def normal_rates(program):
    """The rate of every mesh corner along its normal, one row per dimension, by reverse mode."""
    theta = program.initial_theta(dtype=torch.float64)
    v, f, n, fn, ids, meta = program.forward_with_normals(
        theta, mesh_dtype=torch.float64, circle_segments=96)
    f, fn = f.long(), fn.long()
    corners, inverse = torch.unique(torch.stack([f.reshape(-1), fn.reshape(-1)], 1), dim=0,
                                    return_inverse=True)
    x, normal = v[corners[:, 0]], n[corners[:, 1]].detach()
    along = (x * normal).sum(1)
    rates = np.stack([torch.autograd.grad(along[i], theta, retain_graph=True)[0].numpy()
                      for i in range(len(along))], 1)
    return x.detach().numpy(), normal.numpy(), inverse.reshape(-1, 3).numpy(), rates


def view(x):
    """Turn points to the camera: right, up and towards the viewer."""
    back = np.array([0.62, 0.45, 0.64])
    back /= np.linalg.norm(back)
    right = np.cross([0.0, 1.0, 0.0], back)
    right /= np.linalg.norm(right)
    return x @ np.stack([right, np.cross(back, right), back], 1)


def draw(x, normal, tri, rate, limit, width=1300):
    """Shade the mesh with a depth buffer, and draw the edges where its normals jump."""
    seen, n = view(x), view(normal)
    low, high = seen.min(0), seen.max(0)
    margin = 0.03 * (high - low)[:2].max()
    scale = width / ((high - low)[0] + 2 * margin)
    height = int(scale * ((high - low)[1] + 2 * margin))
    px = np.c_[(seen[:, 0] - low[0] + margin) * scale, (high[1] - seen[:, 1] + margin) * scale]
    if rate is None:
        rgb = np.tile([0.80, 0.83, 0.86], (len(x), 1))
    else:
        rgb = plt.get_cmap("RdBu_r")(0.5 + 0.5 * rate / limit)[:, :3]
    light = np.array([-0.25, 0.75, 0.61])
    rgb = rgb * (0.62 + 0.38 * np.clip(n @ light, 0, 1))[:, None]
    image, depth = np.ones((height, width, 3)), np.full((height, width), -np.inf)

    for t in tri:
        p = px[t]
        area = np.linalg.det(np.c_[p[1] - p[0], p[2] - p[0]])
        if abs(area) < 1e-9:
            continue
        (i0, j0), (i1, j1) = np.floor(p.min(0)).astype(int), np.ceil(p.max(0)).astype(int) + 1
        i, j = np.meshgrid(np.arange(max(i0, 0), min(i1, width)), np.arange(max(j0, 0), min(j1, height)))
        d = np.stack([i - p[0, 0], j - p[0, 1]], -1)
        b = (d[..., 0] * (p[2, 1] - p[0, 1]) - d[..., 1] * (p[2, 0] - p[0, 0])) / area
        c = (d[..., 1] * (p[1, 0] - p[0, 0]) - d[..., 0] * (p[1, 1] - p[0, 1])) / area
        w = np.stack([1 - b - c, b, c], -1)
        z = w @ seen[t, 2]
        put = (w > -1e-9).all(-1) & (z > depth[j, i])
        depth[j[put], i[put]] = z[put]
        image[j[put], i[put]] = w[put] @ rgb[t]

    where = np.unique(np.round(x, 9), axis=0, return_inverse=True)[1].reshape(-1)
    sides = {}
    for t in tri:
        for a, b in ((t[0], t[1]), (t[1], t[2]), (t[2], t[0])):
            a, b = sorted((a, b), key=lambda k: where[k])
            sides.setdefault((where[a], where[b]), []).append((a, b))
    for (a, b), (c, d) in (pair for pair in sides.values() if len(pair) == 2):
        if (a, b) == (c, d) or min(normal[a] @ normal[c], normal[b] @ normal[d]) > 0.999:
            continue
        s = np.linspace(0, 1, int(np.linalg.norm(px[a] - px[b])) * 2 + 2)[:, None]
        q = np.rint(px[a] * (1 - s) + px[b] * s).astype(int)
        z = seen[a, 2] * (1 - s[:, 0]) + seen[b, 2] * s[:, 0]
        for u in range(-2, 3):
            for v in range(-2, 3):
                i, j = np.clip(q[:, 0] + u, 0, width - 1), np.clip(q[:, 1] + v, 0, height - 1)
                near = depth[np.clip(q[:, 1], 0, height - 1), np.clip(q[:, 0], 0, width - 1)]
                show = z > near - 0.6
                image[j[show], i[show]] = 0.13
    return image


def main():
    x, normal, tri, rates = normal_rates(bracket())
    limit = float(np.abs(rates).max())
    fig, axes = plt.subplots(1, 4, figsize=(12, 3.3), layout="constrained")
    shown = [(None, "(a) solid")] + [
        (rates[i], f"({'bcd'[i]}) {label}") for i, (_, label) in enumerate(PARAMS)]
    for ax, (rate, title) in zip(axes, shown, strict=True):
        ax.imshow(draw(x, normal, tri, rate, limit))
        ax.set_title(title, fontsize=12, family="serif", y=-0.12)
        ax.axis("off")
    scale = plt.cm.ScalarMappable(plt.Normalize(-limit, limit), "RdBu_r")
    bar = fig.colorbar(scale, ax=axes, shrink=0.75, pad=0.01)
    bar.set_label("normal velocity (mm per mm)", family="serif")
    fig.savefig(Path(__file__).with_suffix(".png"), dpi=130)
    print(len(x), "corners, largest rate", limit, rates.min(1), rates.max(1))


if __name__ == "__main__":
    main()
