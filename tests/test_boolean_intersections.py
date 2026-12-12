"""Exact-mode surface intersection regressions."""

import math

import pytest

import dcad as dc


@pytest.mark.parametrize("scale", [1.0, 10.0])
@pytest.mark.parametrize("reverse", [False, True])
def test_shallow_torus_cylinder_intersection_is_uncertified(scale, reverse):
    major, minor, radius = 5.0 * scale, 2.0 * scale, 3.23 * scale
    half_height = 3.0 * scale
    # At rho=radius the torus equation has two real roots on the cylinder
    # wall, strictly between the caps. The overlap has positive volume.
    z_squared = minor**2 - (radius - major)**2
    assert 0.0 < z_squared
    assert math.sqrt(z_squared) < half_height

    model = dc.Model()
    torus = model.torus(major, minor)
    cylinder = model.cylinder(radius, 2.0 * half_height).translate(0, 0, -half_height)
    left, right = (cylinder, torus) if reverse else (torus, cylinder)
    program = model.compile(left.intersection(right))

    with pytest.raises(dc.CadBuildError, match="uncertified surface-surface intersection"):
        program.forward(program.initial_theta())
