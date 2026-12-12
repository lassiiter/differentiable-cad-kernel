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


def check_resolution(folder, digest):
    """Require complete trials from one native package before summarizing."""
    counts = dict(arc=4, arc_fit=4, caps=12, cone=12, dense_fd=9, fields=3, landmark=2, loft=4,
                  resolution=14, span=12)
    out = {}
    for label, count in counts.items():
        trial = json.loads((folder/f"{label}31.json").read_text(encoding="utf8"))
        assert trial["environment"]["sha256"]["_dcad.pyd"] == digest, label
        rows = trial.get("cases", trial.get("rows", trial.get("results")))
        if label == "arc":
            rows = list(rows.values())
        elif isinstance(rows, dict):
            rows = [row for family in rows.values() for row in family]
        assert len(rows) == count and all(row["ok"] for row in rows), label
        if label == "dense_fd":
            checks = [c for row in rows for c in row["checks"]]
            out["max_relative"] = {
                key: [max(c["relative"][key][i] for c in checks) for i in (0, 1)]
                for key in ["fresh", "frozen", "polygon", "occt"]}
            out["changed_face_indices"] = sum(not c[side]["same_faces"]
                                               for c in checks for side in ["minus", "plus"])
        out[label] = count
    return out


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
               r"arc_endpoint_radius|fillet_.*arc_profile|tangent_bands|overlapping_rims|"
               r"explicit_resolution|circular_caps_share|numerical_probes_use|"
               r"m14_analytical_normal_pullback).*?) \.\.\. ok$")
    tests = re.findall(pattern, log, re.M)
    data = dict(cargo=cargo, restored=tests, pytest=pytest, survey=matrix)
    if (ROOT/f"hub{n}.log").is_file():
        data["hub_test"] = text(f"hub{n}.log")
    if (ROOT/f"arctest{n}.log").is_file():
        data["arc_test"] = text(f"arctest{n}.log")
        data["arc_example"] = text(f"arcexample{n}.log")
    if (ROOT/f"band{n}.log").is_file():
        data["band_test"] = text(f"band{n}.log")
        assert "FAILED" not in data["band_test"] and "test result: ok" in data["band_test"]
    if n == 29:
        data["trial28"] = dict(cargo=rust("rust28.log"), band_test=text("band28.log"),
                               pytest=text("pytest28.log"), survey=json.loads(text("matrix28.json")),
                               repeats=[text(f"m14old{i}.log") for i in [1, 2, 3]])
    return data


if __name__ == "__main__":
    n = int(sys.argv[1])
    data = collect(n)
    if n == 31:
        digest = data["survey"]["environment"]["sha256"]["_dcad.pyd"]
        data["checks"] = check_resolution(Path(sys.argv[2]).parent, digest)
    print(data["cargo"], data["restored"], data["pytest"], len(data["survey"]["operations"]))
    Path(sys.argv[2]).write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
