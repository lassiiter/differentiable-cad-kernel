"""Exercise every gradient benchmark against the installed wheel."""
import pytest

from benchmarks.gradients.audit_ops import audit, cases


@pytest.mark.parametrize(("name", "builder"), [
    pytest.param(name, builder, id=name) for name, builder in cases()
])
def test_volume_pullback(name, builder):
    audit(name, builder)
