"""Verify the source and reconstructed report hashes in compact kernel rechecks."""

import argparse
import hashlib
import json
import os
from pathlib import Path


def compare(directory, name, record, expected, source=None, output=None):
    """Allow new build metadata and timings only where previously recorded."""
    path = directory / (name+".json")
    raw = path.read_bytes()
    actual = json.loads(raw)
    header = {k: actual[k] for k in ("revision", "sha256", "extension_sha256", "native_sha256", "binary_hash", "peak_rss_kib")
              if k in record["header"] and k in actual}
    expected.update(header)
    changes = {}
    for field in ("forward_ms", "ms"):
        if field in record:
            changes[field] = [row[field] for row in actual["rows"]]
            for row, value in zip(expected["rows"], changes[field], strict=True):
                row[field] = value
    if actual != expected:
        raise ValueError(f"evaluated fields differ in {path}")
    if output is not None:
        rebuilt = (json.dumps(expected, indent=2, allow_nan=False)+"\n").encode()
        if raw != rebuilt or set(header) != set(record["header"]):
            raise ValueError(f"cannot reconstruct {path} exactly")
        return dict(source=os.path.relpath(source, output.parent), source_sha256=record["source_sha256"],
                    after_sha256=hashlib.sha256(raw).hexdigest(), header=header, **changes)


def verify(manifest, directory=None, output=None):
    checks = json.loads(manifest.read_text())["rechecks"]
    updated = {}
    for name, record in checks.items():
        path = manifest.parent / record["source"]
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != record["source_sha256"]:
            raise ValueError(f"{name} source hash mismatch for {path}")
        report = json.loads(raw)
        report.update(record["header"])
        for field in ("forward_ms", "ms"):
            if field in record:
                for row, value in zip(report["rows"], record[field], strict=True):
                    row[field] = value
        rebuilt = (json.dumps(report, indent=2, allow_nan=False)+"\n").encode()
        if hashlib.sha256(rebuilt).hexdigest() != record["after_sha256"]:
            raise ValueError(f"{name} reconstructed hash mismatch in {manifest}")
        if directory is not None:
            updated[name] = compare(directory, name, record, report, path, output)
    if output is not None:
        if not updated:
            raise ValueError("no regenerated reports")
        # Only the rechecks belong to this run. Never carry forward suite
        # counts, skipped tests or the revision from an earlier milestone.
        with output.open("x") as f:
            json.dump({"rechecks": updated}, f, indent=2, allow_nan=False)
            f.write("\n")
        verify(output)
    print(f"{manifest} verified {len(checks)} reports")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("manifests", type=Path, nargs="+")
    parser.add_argument("--compare", type=Path, help="directory of freshly regenerated JSON reports")
    parser.add_argument("--record", type=Path, help="write matching new checks to a fresh manifest")
    args = parser.parse_args()
    if args.record and (not args.compare or len(args.manifests) != 1):
        parser.error("--record requires --compare and one reference manifest")
    for path in args.manifests:
        verify(path, args.compare, args.record)
