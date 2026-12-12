"""Differentiable circular-segment corrections for stratified solids about Z.

Assumes closed, consistently indexed meshes of horizontal planes, vertical
planes and upright circular walls centered on the Z axis. Split normals
classify edges only. All continuous terms use the native vertex graph.
"""
import numpy as np
import torch


def rim_edges(vertices, faces, normals, normal_faces):
    """Directed horizontal edges bordered by a concentric circular wall."""
    v = vertices.detach().numpy()
    f = faces.numpy().astype(np.int64)
    t = v[f]
    n = normals.detach().numpy()[normal_faces.numpy().astype(np.int64)]
    cap = (abs(n[:, :, 2]) > 1-1e-10).all(axis=1)
    side = (abs(n[:, :, 2]) < 1e-9).all(axis=1)
    plane = (abs(n-n[:, :1]) < 1e-9).all(axis=(1, 2))
    radial = (n[:, :, :2]*t[:, :, :2]).sum(axis=2)
    radius = np.linalg.norm(t[:, :, :2], axis=2)
    cyl = (side & ~plane & (np.ptp(radius, axis=1) < 1e-8)
           & (np.ptp(radial, axis=1) < 1e-8)
           & (abs(abs(radial)-radius).max(axis=1) < 1e-8))
    if not np.all((cap & plane) | (side & plane) | cyl):
        raise ValueError("Expected horizontal caps and vertical planes or coaxial cylinders")
    if np.any(np.ptp(t[cap, :, 2], axis=1) > 1e-8):
        raise ValueError("Non-horizontal cap")
    # Each oriented edge occurs exactly once. Match by native vertex ID.
    a = f.ravel()
    b = np.roll(f, -1, axis=1).ravel()
    codes = a*len(v)+b
    order = codes.argsort()
    reverse = (b*len(v)+a).argsort()
    if np.any(np.diff(codes[order]) == 0) or not np.array_equal(codes[order], (b*len(v)+a)[reverse]):
        raise ValueError("Unpaired or ambiguous edge")
    other = np.empty_like(a)
    other[order] = reverse//3
    take = cap.repeat(3) & cyl[other]
    c = np.sign(n[:, 0, 2]).repeat(3)[take]
    s = np.sign(radial[other[take], 0])
    return a[take], b[take], c, s


def cross(a, b):
    return a[:, 0]*b[:, 1] - a[:, 1]*b[:, 0]


def outer(u):
    return u[:, :, None]*u[:, None, :]


def corrected(v, f, n, nf):
    """Return volume, center, six upper covariance components and surface area."""
    i, j, cap, side = rim_edges(v, f, n, nf)
    a, b, z = v[i, :2], v[j, :2], v[i, 2]
    theta = torch.atan2(cross(a, b), (a*b).sum(1))
    if (theta.abs() >= torch.pi/2).any():
        raise ValueError("Arc span must be smaller than a quarter turn")
    r = (a.norm(dim=1)+b.norm(dim=1))/2
    e = torch.nn.functional.normalize(a+b, dim=1)
    # Signed sector minus triangle (0,a,b), in the XY plane.
    tri = cross(a, b)/2
    da = r.square()*theta/2-tri
    first = (2*r**3*torch.sin(theta/2)/3)[:, None]*e - tri[:, None]*(a+b)/3
    eye = torch.eye(2, dtype=v.dtype)
    sector = theta[:, None, None]*eye + theta.sin()[:, None, None]*(2*outer(e)-eye)
    second = r[:, None, None]**4*sector/8 - tri[:, None, None]*(outer(a)+outer(b)+outer(a+b))/12

    # Base polyhedron, integrated on oriented tetrahedra. The difference
    # from the true solid is the sum of circular segments extruded to z.
    t = v[f.long()]
    p, q, u = t.unbind(1)
    w = (p*torch.linalg.cross(q, u)).sum(1)/6
    sums = t.sum(1)
    volume = w.sum() + z@da
    shift = torch.cat([z@first, (z.square()@da/2)[None]])
    center = (w@sums/4 + shift)/volume
    raw = (w[:, None, None]*(t.transpose(1, 2)@t + outer(sums))).sum(0)/20
    xy = z@second.flatten(1)
    xz = z.square()@first/2
    delta = torch.stack([xy[0], xy[1], xz[0], xy[3], xz[1], z.pow(3)@da/3])
    cov = (raw/volume - torch.outer(center, center))[tuple(torch.triu_indices(3, 3))]
    # Each upper rim adds arc-minus-chord times z to the lateral area.
    # Lower rims subtract it. Cavity walls reverse radial direction.
    area = torch.linalg.cross(q-p, u-p).norm(dim=1).sum()/2
    excess = r*theta - theta.sign()*(a-b).norm(dim=1)
    area = area + da@v.new_tensor(cap) + (excess*z)@v.new_tensor(side)
    return torch.cat([volume[None], center, cov+delta/volume, area[None]])


def observe(model, x, segments):
    v, f, n, nf, _, _ = model.forward_with_normals(
        x, circle_segments=segments, height_segments=2, mesh_dtype=torch.float64)
    return corrected(v, f, n, nf)
