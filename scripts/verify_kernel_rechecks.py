"""Verify the source and reconstructed report hashes in compact kernel rechecks."""

import argparse
import hashlib
import json
from pathlib import Path


def verify(manifest):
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
    print(f"{manifest} verified {len(checks)} reports")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("manifests", type=Path, nargs="+")
    for path in parser.parse_args().manifests:
        verify(path)
