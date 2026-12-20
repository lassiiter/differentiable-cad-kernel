"""A rigid tilt must move a shallow frustum just like its sampled mesh."""

import math

import numpy as np
import pytest
import torch

import solidgrad
from solidgrad.expr import cos, sin


def tilted_frustum(base, rim, height, sweep, origin, yaw, initial_tilt):
    model = solidgrad.Model()
    tilt = model.param("tilt", initial_tilt)
    axis = (0.0, -sin(tilt), cos(tilt))
    radial = (math.cos(yaw), math.sin(yaw) * cos(tilt), math.sin(yaw) * sin(tilt))
    profile = [(0, 0), (base, 0), (rim, height), (0, height)]
    return model.compile(model.revolve(
        profile, origin=origin, x_dir=radial, y_dir=axis,
        axis_origin=origin, axis_dir=axis, angle_deg=sweep,
    ))


@pytest.mark.parametrize("rim", [7.9995, 8.0005])
@pytest.mark.parametrize("sweep", [360.0, 227.5])
def test_shallow_cone_tilt(rim, sweep):
    origin = (3.5, -2.0, 1.0)
    program = tilted_frustum(8, rim, 18, sweep, origin, 0.27, -0.42)
    theta = program.initial_theta(dtype=torch.float64, requires_grad=False)

    def sample(t):
        v, f, n, af, _, meta = program.forward_with_normals(
            t, circle_segments=64, height_segments=2, mesh_dtype=torch.float64, retain_handle=True,
        )
        return v.numpy(), f.numpy(), n.numpy(), af.numpy(), meta.handle

    def corners(vertices, faces, normals, attrs):
        positions = np.empty_like(normals)
        positions[attrs] = vertices[faces]
        return np.column_stack((positions, normals))

    v, f, n, af, handle = sample(theta)
    for h in (1e-5, 5e-6):
        for step in (-h, h):
            moved = theta + step
            fresh_v, fresh_f, fresh_n, fresh_af, _ = sample(moved)
            replay_v = np.frombuffer(handle.evaluate_frozen_f64_bytes(moved.tolist()), np.float64).reshape(-1, 3)
            replay_n = np.frombuffer(handle.evaluate_frozen_normals_f64_bytes(moved.tolist()), np.float64).reshape(-1, 3)
            c, s = math.cos(step), math.sin(step)
            rotation = np.array([[1, 0, 0], [0, c, -s], [0, s, c]])
            expected_v = (v - origin) @ rotation.T + origin
            expected_n = n @ rotation.T
            # Fresh face traversal can change. Match split corners by both position and normal.
            expected = corners(expected_v, f, expected_n, af)
            actual = corners(fresh_v, fresh_f, fresh_n, fresh_af)
            assert actual.shape == expected.shape
            errors = np.linalg.norm(actual[:, None] - expected[None, :], axis=2)
            assert np.unique(errors.argmin(axis=1)).size == len(expected)
            assert errors.min(axis=1).max() < h * 1e-6
            assert np.linalg.norm(replay_v - expected_v, axis=1).max() < h * 1e-6
            assert np.linalg.norm(replay_n - expected_n, axis=1).max() < h * 1e-6


@pytest.mark.parametrize("sweep", [360.0, 227.5])
def test_scaled_cone_tilt_velocity(sweep):
    origin = (1.75, -2.0, 1.0)
    program = tilted_frustum(32, 31.998, 72, sweep, origin, -0.64, 0.57)
    theta = program.initial_theta(dtype=torch.float64, requires_grad=True)
    v, _, meta = program(theta, circle_segments=64, height_segments=2,
                         mesh_dtype=torch.float64, retain_handle=True)
    expected = np.cross([1.0, 0.0, 0.0], v.detach().numpy() - origin)
    velocity = np.frombuffer(meta.handle.forward_velocities_bytes(0, 1e-6), np.float64).reshape(-1, 3)
    assert np.linalg.norm(velocity - expected, axis=1).max() < 1e-6
    grad, = torch.autograd.grad(v[:, 1].mean(), theta)
    assert abs(grad.item() - expected[:, 1].mean()) < 1e-6
