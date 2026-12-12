"""Require native build identity, all three APIs, derivatives and refusal reasons."""
from pathlib import Path
import json
import sys

from fixture_summary import collect, text


def summary(folder):
    data = collect(41)
    digest = data["survey"]["environment"]["sha256"]["_dcad.pyd"]
    assert len(data["survey"]["operations"]) == 27
    assert "circular_bores_all_edge_query_obeys_fillet_limits ... ok" in text("rust41.log")
    data["cases"] = {}
    for label, count in dict(bore_dispatch=3, bore_all=15, bore_clearance=12, bore_grad=5,
                             bore_fields=5, bore_corners=2, bore_fit=4).items():
        d = json.loads((folder/f"{label}41.json").read_text(encoding="utf8"))
        assert d["environment"]["sha256"]["_dcad.pyd"] == digest
        rows = d.get("cases", d.get("results"))
        assert len(rows) == count and all(r["ok"] for r in rows), label
        data["cases"][label] = count
        if label == "bore_all":
            expected = {(k, r) for k in ["plate", "rounded", "pair", "disk", "half"]
                        for r in ["fillet", "fillet_edges", "edge_blend"]}
            assert {(r["kind"], r["route"]) for r in rows} == expected
            for name in ("max_value_change", "max_jac_change"):
                data[name] = max(r[name] for r in rows)
            data["max_step_volume_rel"] = max(r["step"]["error"]["volume_rel"] for r in rows)
            data["max_step_mm"] = max(r["boundary"][k]["max_mm"] for r in rows
                                      for k in ("to_ref", "from_ref"))
        elif label == "bore_clearance":
            places = dict(flat="outer wall", curved="outer wall",
                          other_bore="between circular bores", caps="between the caps")
            for row in rows:
                if row["gap"] > 0:
                    continue
                assert not row["occt"]["ok"]
                for method in ("mesh", "step"):
                    message = row[method]["exception"]
                    assert places[row["case"]] in message
                    assert f"gap is {3+row['gap']:.6f} mm" in message
                    assert "must exceed 3.000001 mm" in message
        elif label == "bore_grad":
            data["gradient_max"] = {k: max(max(p["relative"][k]) for r in rows for p in r["probes"])
                                    for k in d["limits"]}
        elif label == "bore_fit":
            data["max_recovery_error_mm"] = max(max(r["error"]) for r in rows if r["method"]=="dcad")
    return data


if __name__ == "__main__":
    dest = Path(sys.argv[1])
    result = summary(dest.parent)
    print({k: v for k, v in result.items() if k not in ("survey", "restored")})
    dest.write_text(json.dumps(result, indent=2, allow_nan=False)+"\n", encoding="utf8")
