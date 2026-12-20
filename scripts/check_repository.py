"""Enforce the kernel's tracked-file budget and separation from research data."""
from pathlib import Path, PurePosixPath
import subprocess


def main():
    root = Path(__file__).resolve().parents[1]
    # Read staged blobs. Local caches, untracked benchmark outputs and line
    # ending conversion in a Windows checkout should have no effect.
    entries = subprocess.check_output(
        ["git", "ls-files", "--stage", "-z"], cwd=root
    ).decode().split("\0")[:-1]
    rows = [entry.split("\t", 1) for entry in entries]
    objects = "".join(meta.split()[1] + "\n" for meta, _ in rows)
    sizes = subprocess.check_output(
        ["git", "cat-file", "--batch-check=%(objectsize)"],
        input=objects, text=True, cwd=root,
    ).splitlines()
    errors = []
    total = 0
    for (_, name), size in zip(rows, sizes, strict=True):
        path = PurePosixPath(name)
        total += int(size)
        if int(size) > 1024**2:
            errors.append(f"{name}: exceeds 1 MiB")
        if name.startswith(("docs/results/", "validation/occt_inner/", "artifacts/", "out/", "target/")):
            errors.append(f"{name}: generated or archived directory")
        elif path.parts[0] in {"docs", "validation", "benchmarks", "scripts", "tests"}:
            if "fixtures" not in path.parts and path.suffix.lower() in {
                ".json", ".jsonl", ".gz", ".zip", ".log", ".step", ".stp", ".stl", ".npz"
            }:
                errors.append(f"{name}: keep run data in solidgrad-benchmarks")
    print(f"{len(rows)} files, {total / 1024**2:.2f} MiB tracked")
    if total > 25 * 1024**2:
        errors.append("Kernel exceeds the 25 MiB working-tree budget")
    if errors:
        raise SystemExit("\n".join(errors))


if __name__ == "__main__":
    main()
