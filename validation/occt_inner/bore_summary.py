"""Verify complete through-bore trials and compare with the failed controls."""
import hashlib
import json
from pathlib import Path
import sys

from fixture_summary import ROOT, collect, text, rust


def summarize(folder, n):
    digest = hashlib.sha256((ROOT/f"pkg{n}/dcad/_dcad.pyd").read_bytes()).hexdigest()
    result = dict(sha256=digest, checks={})
    def check(label, count, passed=None):
        data = json.loads((folder/f"{label}{n}.json").read_text(encoding="utf8"))
        assert data["environment"]["sha256"]["_dcad.pyd"] == digest, label
        rows = data.get("cases", data.get("rows", data.get("results")))
        if isinstance(rows, dict):
            rows = list(rows.values())
        assert len(rows) == count, label
        status = [bool(r["ok"]) for r in rows]
        assert status == ([True]*count if passed is None else passed), (label, status)
        result["checks"][label] = dict(count=count, passed=sum(status))
        return rows

    if n == 38:
        rows = check("bores", 5, [False]*5)
        assert all("inner loops" in row[k]["exception"] for row in rows for k in ("mesh", "step"))
        return result
    cases = check("bores", 5)
    result["samples"] = sum(r["boundary"][k]["samples"] for r in cases for k in ("to_ref", "from_ref"))
    result["max_distance_mm"] = max(r["boundary"][k]["max_mm"] for r in cases
                                    for k in ("to_ref", "from_ref"))
    if n == 39:
        result.update(cargo=rust("rust39.log"), two_tests=text("bore39.log"))
        assert result["cargo"]["passed"] and not result["cargo"]["failed"]
        check("bore_grad_initial", 5, [False]*5)
        check("bore_corners", 2, [False]*2)
    else:
        result.update(collect(n))
        for label, count in dict(arc=4, fields=3, mixed=4, mixed_fields=3, mixed_integrals=12,
                                 mixed_fit=4, lens=1, lens_integrals=3, chord=6, chord_fields=6,
                                 chord_transition=2, seams=3, tolerances=27, pose=8, pose_normals=2,
                                 pose_occt=8, bore_corners=2, bore_fit=4).items():
            check(label, count)
        clearance = check("bore_clearance", 12)
        assert all(not q["occt"]["ok"] for q in clearance if q["gap"] <= 0)
    g = check("bore_grad", 5, [False, True, False, True, True] if n == 39 else None)
    assert all(len(r["probes"]) == 10 for r in g)
    result["scaled_error"] = {k: max(max(c["relative"][k]) for r in g for c in r["probes"])
                              for k in ("fresh", "frozen", "occt", "formula", "occt_fd")}
    for label in (["bore_fields"] if n == 39 else ["bore_fields", "bore_before"]):
        rows = check(label, 5, [False]*5 if n == 39 else None)
        assert all(len(r["probes"]) == 12 and r["samples"] == r["inside"] == r["unique"] for r in rows)
        result[label] = dict(samples=sum(r["samples"] for r in rows), corners=sum(r["corners"] for r in rows),
                             max_abs={k: [max(c["absolute"][k][i] for r in rows for c in r["probes"])
                                          for i in (0, 1)] for k in ("fresh", "frozen", "analytic")})
    return result


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    data = {str(n): summarize(dest.parent, n) for n in (38, 39, 40)}
    print(data["40"]["cargo"], data["40"]["pytest"], len(data["40"]["survey"]["operations"]))
    dest.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
