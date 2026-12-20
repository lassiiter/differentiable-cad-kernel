"""Feed the A0 programs to the isolated Rust work and heap counter."""

import argparse
import json
from pathlib import Path
import subprocess

import solidgrad as sg
from .architecture import CONTROLS, control, scaled, scaling_programs, weights


def trace(binary, program, *, moments, faces=False):
    theta = program.initial_theta().tolist()
    cap = program.capture(theta)
    w = weights(cap)
    payload = dict(spec=json.loads(program.spec_json), theta=theta,
                   weights=w.reshape(-1, 3).tolist(), moments=moments)
    cmd = [binary, "--once"] if faces else [binary]
    result = subprocess.run(cmd, input=json.dumps(payload), text=True, stdout=subprocess.PIPE,
                            stderr=None if faces else subprocess.PIPE)
    if result.returncode or result.stderr:
        raise RuntimeError(result.stderr or f"trace failed with status {result.returncode}")
    data = json.loads(result.stdout)
    mesh, _ = cap.backward_bytes(w.tobytes())
    if scaled(data["mesh"], mesh) > 1e-10:
        raise AssertionError("mesh pullback changed under instrumentation")
    if moments and scaled(data["moments"], cap.plate_moments_jacobian()) > 1e-10:
        raise AssertionError("plate derivatives changed under instrumentation")
    return data


def verify(name, result):
    samples = result["samples"]
    if len(samples) != 3:
        raise AssertionError("expected three warmed samples")
    for sample in samples:
        for phase in ("capture", "first", "cached", "moments"):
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
            if name == "fillet_all" and work["checked_rows"] == 0:
                raise AssertionError("fillet lost dependent-row checks")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("binary", type=Path)
    parser.add_argument("--faces", action="store_true", help="trace the single through-cut on stderr")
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
        result = trace(args.binary, program, moments=name not in ("fillet_all", "probe_control"))
        verify(name, result)
        results[name] = result
    print(json.dumps(results, allow_nan=False))


if __name__ == "__main__":
    main()
