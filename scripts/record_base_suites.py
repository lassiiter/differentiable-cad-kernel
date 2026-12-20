"""Write a release test summary for the multi-bore base comparison."""

import argparse
import hashlib
import json
from pathlib import Path
import re
import subprocess

import solidgrad._solidgrad


def describe(rust, python):
    text = rust.read_text()
    if "test result: FAILED" in text or "error: " in text:
        raise ValueError("Rust test log includes failures")
    counts = re.findall(r"^test result: ok. (\d+) passed; (\d+) failed; (\d+) ignored;", text, re.M)
    if not counts or not any(int(x[0]) for x in counts):
        raise ValueError("empty Rust test log")
    ignored = [line.split(" ...")[0][5:] for line in text.splitlines()
               if line.startswith("test ") and " ... ignored" in line]
    lines = python.read_text().strip().splitlines()
    if not lines or not re.match(r"^\d+ passed, \d+ skipped in ", lines[-1]):
        raise ValueError("expected the complete CPU Python suite with skip reasons")
    return dict(rust=dict(zip(("passed", "failed", "ignored"), [sum(map(int, col)) for col in zip(*counts)])),
                ignored=ignored,
                python=dict(summary=lines[-1], skipped=[s for s in lines if s.startswith("SKIPPED")]))


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def revision(name):
    return subprocess.check_output(["git", "rev-parse", name], text=True).strip()


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("rust_log", type=Path)
    parser.add_argument("python_log", type=Path)
    args = parser.parse_args()
    root = args.folder
    loaded = Path(solidgrad._solidgrad.__file__).resolve()
    first = json.loads((root/"initial/static.json").read_bytes())
    current = json.loads((root/"static.json").read_bytes())
    previous = json.loads((root/"before.json").read_bytes())
    if sha(loaded) != current["sha256"]:
        raise ValueError("different Python extension for the suite and the array geometry")
    report = dict(protocol=revision("4315043b"), first_protocol=revision("6565c5fb"),
                  previous=dict(revision=revision("56b7eb2b"), sha256=previous["sha256"]),
                  initial={k: first[k] for k in ("revision", "sha256", "native_sha256")},
                  extension=str(loaded.relative_to(Path.cwd())), **{k: current[k] for k in
                  ("revision", "sha256", "native_sha256")}, **describe(args.rust_log, args.python_log))
    (root/"suites.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(report["rust"], report["python"]["summary"])
