"""Feed the A0 programs to the isolated Rust work and heap counter."""

import argparse
import json
from pathlib import Path
import subprocess

import numpy as np
import solidgrad as sg
from .architecture import CONTROLS, control, scaled, scaling_programs, weights


def trace(binary, program, *, moments, faces=False, recorded=False):
    theta = program.initial_theta().tolist()
    cap = program.capture(theta)
    w = weights(cap)
    payload = dict(spec=json.loads(program.spec_json), theta=theta,
                   weights=w.reshape(-1, 3).tolist(), moments=moments)
    cmd = [binary, "--once"] if faces else [binary]
    if recorded:
        cmd.append("--recorded-mesh")
    result = subprocess.run(cmd, input=json.dumps(payload), text=True, stdout=subprocess.PIPE,
                            stderr=None if faces else subprocess.PIPE)
    if result.returncode or result.stderr:
        raise RuntimeError(result.stderr or f"trace failed with status {result.returncode}")
    data = json.loads(result.stdout)
    mesh, _ = cap.backward_bytes(w.tobytes())
    if scaled(data["mesh"], mesh) > 1e-10:
        raise AssertionError("mesh pullback changed under instrumentation")
    if recorded and moments:
        load = [0.3, 0.02, -0.04, 0.07]
        expected = mesh + np.asarray(cap.plate_moments_jacobian()) @ load
        if scaled(data["combined"], expected) > 1e-10:
            raise AssertionError("joint gradient disagrees with separate checked references")
    elif moments and scaled(data["moments"], cap.plate_moments_jacobian()) > 1e-10:
        raise AssertionError("plate derivatives changed under instrumentation")
    return data


def verify(name, result):
    samples = result["samples"]
    if len(samples) != 3:
        raise AssertionError("expected three warmed samples")
    for sample in samples:
        if "joint" in sample:
            if sample["after_drop_bytes"] or sample["reverse_visits"] != sample["capture"]["work"]["built_nodes"]:
                raise AssertionError(f"{name} retained allocations or missed reverse visits")
        for phase in ("capture", "first", "cached", "joint" if "joint" in sample else "moments"):
            if sample[phase] is None:
                continue
            record = sample[phase]
            work = record["work"]
            if work != samples[0][phase]["work"]:
                raise AssertionError(f"{name} {phase} work counts varied")
            if not 0 < record["live_bytes"] <= record["peak_bytes"]:
                raise AssertionError(f"{name} {phase} invalid heap measurement")
            if phase == "capture":
                if work["full_builds"] != 1 or not work["built_nodes"]:
                    raise AssertionError(f"{name} construction was not counted")
                continue
            if phase == "cached" and (work["surface_comparisons"] or work["seed_nodes"]):
                raise AssertionError(f"{name} repeated seed work on cached backward")
            if name == "probe_control" and phase == "first":
                if (work["local_probes"], work["built_nodes"], work["full_builds"],
                        work["output_probes"]) != (1, 2, 0, 0):
                    raise AssertionError("prism should exercise one local ±h pair")
            elif any(work[k] for k in ("local_probes", "output_probes", "built_nodes", "full_builds")):
                raise AssertionError(f"{name} {phase} used a numerical probe or rebuild")
            if name == "fillet_all" and "reverse_visits" in sample:
                if work.get("fillet_wall_tests", 0) or work["checked_rows"] != 120 or work["seed_nodes"]:
                    raise AssertionError(f"recorded fillet {phase} searched walls or lost constraints")
            elif name == "fillet_all":
                expected = 2 * 26 * 6 if phase == "first" else 0
                if work.get("fillet_wall_tests", 0) != expected or work["checked_rows"] != 240:
                    raise AssertionError(f"fillet {phase} wall tests or dependent checks changed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--recorded-mesh", action="store_true", help="trace the nine A4 plate cases")
    mode.add_argument("--recorded-fillet", action="store_true", help="trace the A5 box fillet")
    mode.add_argument("--faces", action="store_true", help="trace the single through-cut on stderr")
    args = parser.parse_args()
    if args.faces:
        trace(args.binary, control("bool_diff_hole"), moments=True, faces=True)
        return
    programs = {name: control(name) for name in CONTROLS}
    programs.update(scaling_programs())
    # Separate positive control for the local numerical fallback counters.
    model = sg.Model()
    programs["probe_control"] = model.compile(model.prism(6, model.param("radius", 3.0), 4.0))
    results = {}
    for name, program in programs.items():
        plate = name not in ("fillet_all", "probe_control")
        if args.recorded_mesh and not plate:
            continue
        if args.recorded_fillet and name != "fillet_all":
            continue
        result = trace(args.binary, program, moments=plate,
                       recorded=args.recorded_mesh or args.recorded_fillet)
        verify(name, result)
        results[name] = result
    print(json.dumps(results, allow_nan=False))


if __name__ == "__main__":
    main()
