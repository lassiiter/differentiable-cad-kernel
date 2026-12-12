"""Collect fixture and regression evidence without replacing earlier rounds."""
from pathlib import Path
import hashlib
import json
import re
import sys

from summarize import ROOT, rust


def text(name):
    raw = (ROOT/name).read_bytes()
    return raw.decode("utf-16" if raw.startswith(b"\xff\xfe") else "utf8").replace("\r\n", "\n")


def collect(n):
    matrix = json.loads(text(f"matrix{n}.json"))
    assert all(r["ok"] for r in matrix["operations"].values())
    package = ROOT/f"pkg{n}"/"dcad"/"_dcad.pyd"
    digest = hashlib.sha256(package.read_bytes()).hexdigest()
    assert digest == matrix["environment"]["sha256"]["_dcad.pyd"]
    log = text(f"rust{n}.log")
    cargo = rust(f"rust{n}.log")
    assert cargo["groups"] and not cargo["failed"] and not cargo["errors"]
    pytest = text(f"pytest{n}.log").strip().splitlines()[-1]
    assert "passed" in pytest and "failed" not in pytest
    pattern = (r"^test (.*(?:gear_teeth|overhanging_teeth|split_cylinder_rims|through_hole_reconstructs|"
               r"flanged_hub_mesh_validation|support_check_is_clean|full_shell_|seam_repair|"
               r"manifold_csg_preserves|make_manifold_stitches|slit_repair_|"
               r"arc_endpoint_radius|fillet_.*arc_profile).*?) \.\.\. ok$")
    tests = re.findall(pattern, log, re.M)
    data = dict(cargo=cargo, restored=tests, pytest=pytest, survey=matrix)
    if (ROOT/f"hub{n}.log").is_file():
        data["hub_test"] = text(f"hub{n}.log")
    if (ROOT/f"arctest{n}.log").is_file():
        data["arc_test"] = text(f"arctest{n}.log")
        data["arc_example"] = text(f"arcexample{n}.log")
    return data


if __name__ == "__main__":
    n = int(sys.argv[1])
    data = collect(n)
    print(data["cargo"], data["restored"], data["pytest"], len(data["survey"]["operations"]))
    Path(sys.argv[2]).write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
