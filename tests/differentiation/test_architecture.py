"""Keep the A0 reference comparisons active throughout the kernel migration."""

import json
from pathlib import Path

import pytest

from benchmarks.gradients.architecture import CONTROLS, check, control


@pytest.mark.parametrize("name", CONTROLS)
def test_architecture_control(name):
    check(name)


def test_native_history_fixture_matches_authored_graph():
    root = Path(__file__).resolve().parents[2]
    fixture = root / "crates/solidgrad-core/tests/fixtures/shared_tool.json"
    assert json.loads(fixture.read_text()) == json.loads(control("shared_tool").spec_json)
