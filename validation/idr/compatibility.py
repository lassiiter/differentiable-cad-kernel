"""Version 1 of the IDR development programs. Run with the installed SolidGrad package."""
import hashlib
import json
import math
from pathlib import Path
import tempfile

import torch

import solidgrad as sg
from solidgrad import _solidgrad

# Dimensions are local millimetres. Every program has one scalar, height.
HEIGHT_MM = {"IDR-RBOX-001": 90., "IDR-SLOT-001": 10.}
SEGMENTS = 96


def program(case):
    """Return an editable SolidGrad program with the lower left stock corner at zero."""
    model = sg.Model()
    h = HEIGHT_MM[case]
    height = model.param("height_mm", h, bounds=(.8 * h, 1.1 * h))
    if case == "IDR-RBOX-001":
        body = model.sketch().rounded_rect(0., 0., 60., 40., 4.).extrude(height)
    else:
        slot = (model.sketch().move_to(21., 16.).line_to(39., 16.)
                .arc_to(39., 24., center=(39., 20.))
                .line_to(21., 24.).arc_to(21., 16., center=(21., 20.))
                .extrude(14.).translate(0., 0., -1.))
        body = model.cube(60., 40., height) - slot
    return model.compile(body)


def area_mm2(case):
    if case == "IDR-RBOX-001":
        return 60 * 40 - (4 - math.pi) * 4**2
    return 60 * 40 - (18 * 8 + math.pi * 4**2)


def step_check(path, height, area):
    import cadquery as cq

    shape = cq.Compound.makeCompound(cq.importers.importStep(str(path)).vals())
    assert shape.isValid() and len(shape.Solids()) == 1
    b = shape.BoundingBox()
    bounds = [b.xmin, b.ymin, b.zmin, b.xmax, b.ymax, b.zmax]
    center = shape.Center().toTuple()
    for actual, expected in [(bounds, [0, 0, 0, 60, 40, height]), (center, [30, 20, height / 2])]:
        assert max(abs(x - y) for x, y in zip(actual, expected, strict=True)) < 1e-5
    volume = shape.Volume()
    assert abs(volume / (height * area) - 1) < 1e-8
    return dict(bounds_mm=bounds, center_mm=center, volume_mm3=volume)


def measure(p, t):
    v, f, normals, _, ids, meta = p.forward_with_normals(
        t, circle_segments=SEGMENTS, retain_handle=True,
    )
    a, b, c = v[f.long()].unbind(dim=1)
    volume = (a * torch.cross(b, c, dim=1)).sum() / 6
    return volume, v[:, 2].max() - v[:, 2].min(), normals, ids, meta.handle


def check(case, path):
    p = program(case)
    h = HEIGHT_MM[case]
    area = area_mm2(case)
    # Recover a known height from a scalar span using the mesh pullback.
    t = p.initial_theta()
    seed = .8 * t
    _, span, _, _, _ = measure(p, seed)
    rate, = torch.autograd.grad(span, seed)
    recovered = (seed + (h - span.detach()) / rate).item()
    assert abs(recovered - h) < 1e-8
    rows = []
    reference = None
    for height in (.8 * h, recovered, 1.1 * h):
        t = torch.tensor([height], dtype=torch.float64, requires_grad=True)
        volume, _, normals, ids, cap = measure(p, t)
        cap.check_mesh_motion()
        if reference is None:
            reference = cap
        assert reference.same_mesh_layout(cap)
        assert cap.triangle_faces_u32_bytes() == reference.triangle_faces_u32_bytes()
        assert ids.numel() == cap.num_triangles
        stats = cap.analytical_seeding_stats()
        assert stats["full_fallback_params"] == stats["local_probe_steps"] == 0
        weights = torch.cos(.31 * torch.arange(normals.numel(), dtype=t.dtype))
        loss = normals.flatten() @ weights
        dv, = torch.autograd.grad(volume, t, retain_graph=True)
        dn, = torch.autograd.grad(loss, t)
        assert abs(dn.item()) < 1e-8
        step = .01
        plus, minus = [measure(p, t.detach() + s * step) for s in (1., -1.)]
        fd = ((plus[0] - minus[0]) / (2 * step)).item()
        assert abs(fd - dv.item()) / area < 1e-8
        assert abs(dv.item() / area - 1) < .001
        assert torch.equal(plus[2], minus[2])
        moments = p.plate_moments(t, circle_segments=SEGMENTS, pre_captured=cap)
        solid_rate, = torch.autograd.grad(moments[0], t)
        assert abs(moments[0].item() / (area * height) - 1) < 1e-8
        assert abs(solid_rate.item() / area - 1) < 1e-8
        exchange = step_check(p.export_step(t, path), height, area)
        path.write_bytes(cap.export_step_bytes())
        captured = step_check(path, height, area)
        rows.append(dict(height_mm=height, mesh_dv_dh_mm2=dv.item(), fresh_fd_mm2=fd,
                         solid_dv_dh_mm2=solid_rate.item(), normal_rate=dn.item(), stats=stats, direct=exchange, captured=captured,
                         faces=cap.signature.faces, triangle_faces=len(ids.unique())))
    # A plain stock block is a structural alternative. It must be recaptured.
    model = sg.Model()
    plain = model.compile(model.cube(60., 40., h))
    try:
        plain.capture([], circle_segments=SEGMENTS, expected_signature=reference.signature)
    except sg.TopologyChangedError:
        pass
    else:
        raise AssertionError("accepted an incompatible stock signature")
    return dict(case=case, version=1, recovered_mm=recovered, area_mm2=area,
                topology_refused=True, rows=rows)


if __name__ == "__main__":
    with tempfile.TemporaryDirectory() as folder:
        results = [check(case, Path(folder) / "part.step") for case in HEIGHT_MM]
    binary = Path(_solidgrad.__file__)
    print(json.dumps(dict(extension=binary.name, sha256=hashlib.sha256(binary.read_bytes()).hexdigest(),
                          results=results), indent=2, allow_nan=False))
