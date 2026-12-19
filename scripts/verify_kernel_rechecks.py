"""Verify the source and reconstructed report hashes in compact kernel rechecks."""

import argparse
import hashlib
import json
from pathlib import Path


def compare(directory, name, record, expected):
    """Recheck evaluated fields while allowing fresh build metadata and timings."""
    path = directory / (name+".json")
    actual = json.loads(path.read_text())
    for field in ("revision", "sha256", "extension_sha256", "peak_rss_kib"):
        if field in record["header"] and field in actual:
            actual[field] = expected[field]
    for field in ("forward_ms", "ms"):
        if field in record:
            for row, value in zip(actual["rows"], record[field], strict=True):
                if field in row:
                    row[field] = value
    if actual != expected:
        raise ValueError(f"evaluated fields differ in {path}")


def verify(manifest, directory=None):
    checks = json.loads(manifest.read_text())["rechecks"]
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
            compare(directory, name, record, report)
    print(f"{manifest} verified {len(checks)} reports")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("manifests", type=Path, nargs="+")
    parser.add_argument("--compare", type=Path, help="directory of freshly regenerated JSON reports")
    args = parser.parse_args()
    for path in args.manifests:
        verify(path, args.compare)
