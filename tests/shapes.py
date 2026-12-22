"""Check everything that holds for any part made of ordinary cuts."""
import numpy as np


def vectors(data):
    return np.frombuffer(data, np.float64).reshape(-1, 3)


def closed_volume(handle):
    """The volume in the mesh, which must be closed and face outwards."""
    v = vectors(handle.vertices_f64_bytes())
    f = np.frombuffer(handle.triangles_u32_bytes(), np.uint32).reshape(-1, 3).astype(np.int64)
    one = (f*len(v)+np.roll(f, -1, 1)).ravel()
    other = (np.roll(f, -1, 1)*len(v)+f).ravel()
    assert len(np.unique(one)) == len(one)
    np.testing.assert_array_equal(np.sort(one), np.sort(other))
    a, b, c = v[f].transpose(1, 0, 2)
    area = np.cross(b-a, c-a)
    n = vectors(handle.corner_normals_f64_bytes())
    at = np.frombuffer(handle.attr_triangles_u32_bytes(), np.uint32).reshape(-1, 3)
    assert (np.einsum("ij,ikj->ik", area, n[at]) > 0).all()
    return np.einsum("ij,ij->", a, area)/6


def check(program, values, *, segments=24, rows=2, step=2e-6, mesh=.01, atol=1e-5):
    """Compare the mesh, the replay and all rates with fresh captures."""
    values = [float(x) for x in values]
    base = program.capture(values, circle_segments=segments, height_segments=rows)
    exact = np.array(base.plate_moments())
    assert abs(closed_volume(base)/exact[0]-1) < mesh
    rates = np.array(base.plate_moments_jacobian())
    for i in range(len(values)):
        ends, points, normals = [], [], []
        for h in (step, -step):
            trial = list(values)
            trial[i] += h
            fresh = program.capture(trial, circle_segments=segments, height_segments=rows)
            assert fresh.signature == base.signature
            moved = base.trial(trial)
            ends.append(np.array(fresh.plate_moments()))
            points.append(vectors(moved.vertices_f64_bytes()))
            normals.append(vectors(moved.corner_normals_f64_bytes()))
            if base.same_mesh_layout(fresh):
                np.testing.assert_allclose(points[-1], vectors(fresh.vertices_f64_bytes()), atol=1e-7, rtol=0.)
                np.testing.assert_allclose(normals[-1], vectors(fresh.corner_normals_f64_bytes()), atol=1e-7, rtol=0.)
        np.testing.assert_allclose(rates[i], (ends[0]-ends[1])/(2*step), atol=1e-4, rtol=1e-6)
        speed = vectors(base.forward_velocities_bytes(i))
        np.testing.assert_allclose(speed, (points[0]-points[1])/(2*step), atol=atol, rtol=1e-5)
    return base
