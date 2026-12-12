"""Machine-readable regression summary. Run once both cargo and pytest exit."""

import json
from pathlib import Path
import re

ROOT = Path("target/occt_inner")


def rust(name):
    raw = (ROOT / name).read_bytes()
    log = raw.decode("utf-16" if raw.startswith(b"\xff\xfe") else "utf8", errors="replace").replace("\r\n", "\n")
    counts = re.findall(r"test result: \w+\. (\d+) passed; (\d+) failed; (\d+) ignored;", log)
    if not counts:
        raise ValueError(f"Missing test counts in {name}")
    return dict(groups=len(counts), passed=sum(int(r[0]) for r in counts),
                failed=sum(int(r[1]) for r in counts), ignored=sum(int(r[2]) for r in counts),
                failed_tests=re.findall(r"^test (.+?) \.\.\. FAILED", log, re.M),
                failures=re.findall(r"^thread .*?panicked at .*?\n.*?(?=\nnote:|\n\n)", log, re.M | re.S),
                errors=re.findall(r"^error(?:\[[^]]+\])?: .+", log, re.M),
                ignored_tests=re.findall(r"^test (.+?) \.\.\. ignored.*", log, re.M))


def main():
    matrix = json.loads((ROOT/"matrix14.json").read_text(encoding="utf8"))
    tests = dict(environment=matrix["environment"],
                 operations=len(matrix["operations"]),
                 discrepancies={k: [g for g in ("step", "mesh", "rebuilt", "frozen", "occt")
                                    if not v.get(g, {}).get("ok")]
                                for k, v in matrix["operations"].items() if not v["ok"]},
                 cargo=rust("rust14.log"), focused=rust("focused14.log"),
                 pytest=(ROOT/"pytest14.log").read_text(encoding="utf8").strip().splitlines()[-1])
    print(tests["operations"], tests["discrepancies"], tests["pytest"])
    print(tests["cargo"]["passed"], tests["cargo"]["failed"], tests["cargo"]["ignored"])
    # Include earlier failures only when the local development logs exist.
    previous = {}
    for log in ("rust6", "rust7", "focused8", "rust8", "focused9", "focused13", "rust13"):
        if (ROOT/f"{log}.log").exists():
            previous[log] = rust(f"{log}.log")
    for log in ("pytest7", "pytest7repeat", "pytest8", "pytest13"):
        file = ROOT/f"{log}.log"
        if file.exists():
            previous[log] = file.read_text(encoding="utf8").strip().splitlines()[-7:]
    if previous:
        (ROOT/"history.json").write_text(json.dumps(previous, indent=2)+"\n", encoding="utf8")
    (ROOT/"tests.json").write_text(json.dumps(tests, indent=2)+"\n", encoding="utf8")
    assert tests["operations"] == 27
    for key in ("cargo", "focused"):
        assert not tests[key]["errors"] and not tests[key]["failed"]
    assert tests["pytest"].startswith("28 passed")


if __name__ == "__main__":
    main()
