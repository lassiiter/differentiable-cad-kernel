"""Keep the A0 reference comparisons active throughout the kernel migration."""


import pytest

from benchmarks.gradients.architecture import CONTROLS, check


@pytest.mark.parametrize("name", CONTROLS)
def test_architecture_control(name):
    check(name)
