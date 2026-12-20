"""Centers of narrow cylindrical faces follow their boundary samples."""
import math

import pytest
import torch

from tests.geometry.test_rim_clearance import vectors
from tests.geometry.test_trimmed_moments import program


@pytest.mark.parametrize("reverse", [False, True])
@pytest.mark.parametrize("scale,shift,gap,tilt", [
    (.6, -.4557721150877371, -.1645811808127058, 0.),
    (1.4, -.6497511023953371, -.3840730754637236, 23.),
])
def test_cylinder_fan_tracks_rim(scale, shift, gap, tilt, reverse):
    p = program(gap, reverse, angle=-33., tilt=tilt, shift=shift, scale=scale)
    t = p.initial_theta(dtype=torch.float64)

    def build(u):
        return p.forward_with_normals(u, circle_segments=48, mesh_dtype=t.dtype, retain_handle=True)

    v, f, n, attr, _, meta = build(t)
    h = meta.handle
    a = math.radians(tilt)
    axis = t.new_tensor([0., -math.sin(a), math.cos(a)])
    mid = ((v.detach()@axis-5.*scale).abs() < 1e-5).nonzero().flatten()
    center, = [i for i in mid if torch.isin(f[(f == i).any(1)].long(), mid).sum() == (f == i).sum()]
    tris = f[(f == center).any(1)]
    ring = tris[tris != center].unique().long()
    corner = attr[f == center].unique().long().item()

    mean = v.detach()[ring].mean(0)
    values = t.detach().tolist()
    origin = t.new_tensor([values[1]+values[7], values[2]*math.cos(a), values[2]*math.sin(a)])
    foot = origin + axis * ((mean-origin)@axis)
    radial = (mean-foot)/(mean-foot).norm()
    torch.testing.assert_close(v[center], foot+t[0]*radial, atol=1e-8, rtol=0.)
    torch.testing.assert_close(n[corner], -radial, atol=1e-8, rtol=0.)

    w = t.new_tensor([.23, -.61, .47])
    loss = v[center]@w + n[corner]@w.roll(1)
    grad, = torch.autograd.grad(loss, t)
    for j in (0, 1, 6):
        du = torch.zeros_like(t)
        step = 5e-7*scale if j != 6 else 1e-5
        du[j] = step
        motion = vectors(h.forward_velocities_bytes(j))[center]
        results = []
        for u in (t.detach()-du, t.detach()+du):
            pos, faces, normal, ids, _, fresh = build(u)
            assert meta.signature == fresh.signature
            if j != 6 or tilt != 0.:
                assert h.same_mesh_layout(fresh.handle)
            # A tiny rotation through zero can flip a remote diagonal.
            # Verify the complete fan and its normal slot independently.
            torch.testing.assert_close(faces[(faces == center).any(1)], tris)
            assert ids[faces == center].unique().item() == corner
            q = vectors(h.evaluate_frozen_f64_bytes(u.tolist()))[center]
            m = vectors(h.evaluate_frozen_normals_f64_bytes(u.tolist()))[corner]
            results.append((q, m, pos[center], normal[corner]))
        for k in (0, 2):
            dp, dn = [(results[1][i]-results[0][i])/(2*step) for i in (k, k+1)]
            torch.testing.assert_close(motion, dp, atol=1e-6, rtol=0.)
            torch.testing.assert_close(grad[j], dp@w+dn@w.roll(1), atol=1e-6, rtol=0.)
