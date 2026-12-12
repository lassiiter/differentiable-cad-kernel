"""Cross-check topology, exact STEP, derivatives, recovery and regression coverage."""
import json
from pathlib import Path
import re
import sys

from fixture_summary import collect, text


def summarize(folder):
    result = collect(47)
    assert len(result["survey"]["operations"]) == 27
    digest = result["survey"]["environment"]["sha256"]["_dcad.pyd"]
    assert all(f"{key} ... ok" in text("rust47.log") for key in [
        "through_cuts_have_reciprocal_edges_and_pocket_floors_stay_outward",
        "fillet_after_difference_preserves_the_cut", "each_decline_names_its_own_cause",
        "through_hole_reconstructs_full_circles", "gauge_port",
        "can_with_radial_nozzle_then_cavity", "thin_wall_port_bore_is_judged_on_its_overlap"])
    routes = {"fillet", "fillet_edges", "edge_blend"}

    def cases(label, count):
        data = json.loads((folder/f"bore_{label}47.json").read_text(encoding="utf8"))
        assert data["environment"]["sha256"]["_dcad.pyd"] == digest
        rows = data.get("cases", data.get("results"))
        assert len(rows) == count
        if label != "scope":
            assert all(row["ok"] for row in rows), label
        return rows

    scoped = cases("scope", 20)
    assert {(r["kind"], r["route"]) for r in scoped} == {
        (kind, name) for kind in ("sketch", "boolean", "blind", "counterbore", "rectangle")
        for name in routes | {None}}
    for row in scoped:
        expected = row["route"] is None or row["kind"] in {"sketch", "boolean"}
        assert row["ok"] == expected
        if not expected:
            for stage in ["step", "mesh"]:
                assert "cannot preserve the inner loops" in row[stage]["exception"]
    result["open_fillets"] = [r["kind"] for r in scoped if not r["ok"] and r["route"]=="fillet"]
    dispatch = cases("boolean_dispatch", 3)
    assert {r["route"] for r in dispatch if r["kind"]=="boolean"} == routes
    result["route_changes"] = {k: max(r[k] for r in dispatch)
                               for k in ["max_value_change", "max_jac_change"]}
    fits = cases("boolean_fit", 4)
    assert len({(tuple(r["start"]), r["method"]) for r in fits}) == 4
    result["fit_error_mm"] = {method: max(max(r["error"]) for r in fits if r["method"]==method)
                              for method in ["dcad", "occt"]}
    valid = [r for r in scoped if r["ok"]] + dispatch
    valid.extend(r[k] for r in fits if r["method"]=="dcad" for k in ["fit", "edit"])
    result["geometry"] = dict(count=len(valid),
        max_step_mm=max(r["boundary"][k]["max_mm"] for r in valid for k in ["to_ref", "from_ref"]),
        max_imported_tol_mm=max(r["boundary"]["imported"]["max_mm"] for r in valid),
        errors={stage: {key: max(r[stage]["error"][key] for r in valid)
                        for key in ["volume_rel", "area_rel", "center_mm", "covariance_mm2"]}
                for stage in ["mesh", "step"]})
    grad = cases("grad", 3)
    assert {r["kind"] for r in grad} == {"boolean", "plate", "pair"}
    row = next(r for r in grad if r["kind"]=="boolean")
    assert len(row["probes"]) == 10
    result["gradient_scaled_max"] = {key: max(max(p["relative"][key]) for p in row["probes"])
                                     for key in ["frozen", "fresh", "occt", "formula", "occt_fd"]}
    grids = [cases(f"boolean_{k}", 1)[0] for k in ("before", "after")]
    assert all(len(r["probes"])==12 and r["samples"]==r["unique"]==r["inside"]==7294 for r in grids)
    result["field_abs_max"] = {k: [max(p["absolute"][k][i] for r in grids for p in r["probes"])
                                    for i in range(2)] for k in ["analytic", "frozen", "fresh"]}
    result["topology"] = {}
    for n in (41, 47):
        log = text(f"topo{n}.log")
        groups = re.split(r"(?m)^(\w+): \d+ faces,", log)[1:]
        totals = {k: sum(map(int, re.findall(r"open=(\d+)", s))) for k, s in zip(groups[::2], groups[1::2])}
        assert len(totals)==5 and totals["through"]==(564 if n==41 else 0)
        assert (totals["pair"] == 0) == (n==47)
        result["topology"][n] = dict(open_half_edges=totals, raw=log)
    return result


if __name__ == "__main__":
    output = Path(sys.argv[1])
    data = summarize(output.parent)
    print({k: v for k, v in data.items() if k not in ("topology", "survey", "restored")})
    output.write_text(json.dumps(data, indent=2, allow_nan=False)+"\n", encoding="utf8")
