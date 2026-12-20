"""Archive the paired-drilling controls without copying unchanged single-drill rows.

The stored digest covers the entire normalized JSON value including revision
and binary hash. Older diagnostic fixtures are kept at their original revision.
"""

import argparse
import gzip
import hashlib
import json
from pathlib import Path


def encode(value):
    return json.dumps(value, separators=(",", ":"), allow_nan=False, sort_keys=True).encode()+b"\n"


def read(path):
    return json.loads(gzip.decompress(path.read_bytes()))


def archive(folder, work):
    original = folder.parent/"shallow-motion"
    index = {}
    for path in sorted(work.glob("*.json.gz")):
        record = read(path)
        base = read(original/path.name)
        row = {"sha256": hashlib.sha256(encode(record)).hexdigest()}
        if record == base:
            row["replace"] = {}
        elif isinstance(base, dict) and base.keys() == record.keys() and all(
                base[k] == value for k, value in record.items() if k not in ("extension", "revision")):
            row["replace"] = {k: v for k, v in record.items() if base[k] != v}
        else:
            controls = folder/"controls"
            controls.mkdir(exist_ok=True)
            (controls/path.name).write_bytes(path.read_bytes())
        index[path.name] = row
    (folder/"controls.json").write_text(json.dumps(index, indent=2)+"\n")


def restore(folder, work):
    work.mkdir(exist_ok=True, parents=True)
    index = json.loads((folder/"controls.json").read_text())
    for name, row in index.items():
        if Path(name).name != name or not name.endswith(".json.gz"):
            raise ValueError(name)
        if "replace" in row:
            record = read(folder.parent/"shallow-motion"/name)
            if row["replace"]:
                record.update(row["replace"])
        else:
            record = read(folder/"controls"/name)
        content = encode(record)
        if hashlib.sha256(content).hexdigest() != row["sha256"]:
            raise ValueError(name)
        (work/name).write_bytes(gzip.compress(content, mtime=0))
    print("Verified controls", len(index))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    parser.add_argument("work", type=Path)
    parser.add_argument("--archive", action="store_true")
    args = parser.parse_args()
    (archive if args.archive else restore)(args.folder, args.work)
