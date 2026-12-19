"""Preserve two changed reports in full and compress unchanged regression reports."""

import argparse
import hashlib
import json
from pathlib import Path
import shutil

from verify_kernel_rechecks import compare, verify


def record(raw, out):
    previous = Path(__file__).resolve().parents[1]/"docs/results/narrow-web"
    for group, folder, changed in (("bores", "bores", "paired"), ("squares", "mixed/squares", "native"),
                                   ("web", "web", None)):
        output = out/(group+".json")
        if changed:
            manifest = previous/(group+".json")
            verify(manifest)
            records = json.loads(manifest.read_bytes())["rechecks"]
            records.pop(changed)
            shutil.copyfile(raw/folder/(changed+".json"), out/(changed+"-control.json"))
        else:
            records = {}
            for name in ("after", "reserved", "confirmation", "sweep", "independent", "motion"):
                path = previous/(name+".json")
                data = path.read_bytes()
                header = {k: v for k, v in json.loads(data).items() if k in ("revision", "sha256", "peak_rss_kib")}
                records[name] = dict(header=header, source=path.name, source_sha256=hashlib.sha256(data).hexdigest())
        results = {}
        for name, entry in records.items():
            source = previous/entry["source"]
            results[name] = compare(raw/folder, name, entry, json.loads(source.read_bytes()), source, output)
        with output.open("x") as f:
            json.dump({"rechecks": results}, f, indent=2, allow_nan=False)
            f.write("\n")
        verify(output)
    verify(previous/"mixed.json", raw/"mixed", out/"mixed.json")
    verify(previous/"single.json", raw/"rows", out/"single.json")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("raw", type=Path)
    parser.add_argument("out", type=Path)
    args = parser.parse_args()
    record(args.raw, args.out)
