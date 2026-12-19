"""Recompute the stock correspondence, sampling and volume gates from the archive."""

import argparse
from collections import Counter, defaultdict
from functools import partial
from pathlib import Path
from statistics import median

from check_bore_study import require
from probe_joined_stock_slope import extrapolate, STEPS
from check_joined_bores import headers, records, static
from validate_joined_stock import (RES, SCOPES, cohort, directions, matches, mixed,
                                   reference, schedule)


def radius_check(folder, source):
    data = headers(folder, "slope")
    require(all(data[k] == source[k] for k in ("sha256", "revision")), "slope binary")
    errors = defaultdict(list)
    for r, row in zip(records(data, generate=partial(cohort, "all")), source["rows"], strict=True):
        require(r["ok"], r["id"])
        for state, x in (("base", row["x"]), ("mixed", mixed(row))):
            for pair, h in zip(r[state], STEPS, strict=True):
                for end, sign in zip(pair, (-1, 1), strict=True):
                    y = x.copy()
                    y[3] += sign*h
                    vol = reference("all", y, row["shift"])["mm3"]
                    require(end["radius"] == y[3] and abs(end["exact"]-vol) < 1e-9
                            and all(abs(end[n]/vol-1) < .01 for n in RES), r["id"])
            exact = reference("all", x, row["shift"])["gradient"][3]
            require(abs(extrapolate(r[state], "exact")-exact) < 1e-8, r["id"])
            for n in RES:
                mesh = extrapolate(r[state], n)
                predicted = row[state][n]["slopes"][3]
                delta = abs(mesh-predicted)/abs(exact)
                bias = abs(mesh/exact-1)
                require(delta < 1e-4 and (bias >= .01) == (n == "24"), r["id"])
                errors[n, state].append((delta, bias))
    for key, values in errors.items():
        delta, bias = zip(*values)
        print(key, len(delta), "fresh slope discrepancy", max(delta), "bias range", min(bias), max(bias))


def check(folder):
    step = headers(folder, "step")
    static(step, "static", partial(cohort, edited=True))
    require(len(step["rows"]) == 232, "STEP rows")
    exports = {(r.get("angle"), r["seed"], r["id"], r["reverse"]): r for r in step["rows"]}
    require(len(exports) == 232, "program identity")
    stats = defaultdict(list)
    slopes = defaultdict(list)
    for scope in SCOPES:
        data = headers(folder, scope)
        require(all(data[k] == step[k] for k in ("sha256", "revision")), scope)
        require(len(data["rows"]) == 58, scope)
        for row in records(data, generate=partial(cohort, scope)):
            key = row.get("angle"), row["seed"], row["id"], row["reverse"]
            export = exports.pop(key)
            require(export["scope"] == scope and export["x"] == mixed(row), key)
            ok = True
            for n in RES:
                for state, x in (("base", row["x"]), ("mixed", mixed(row))):
                    q = row[state][n]
                    ref = reference(scope, x, row["shift"])
                    require(abs(q["mass"]/ref["mm3"]-1) < .01 and abs(q["volume"]-ref["mm3"]) < 1e-9, key)
                    if state == "mixed":
                        m = export["native"][n]
                        require(m["unique"] == q["vertices"] and abs(m["volume"]-q["mass"]) < 1e-8, key)
                    for i, v, exact in zip(directions(row), q["slopes"], q["exact"], strict=True):
                        require(abs(ref["gradient"][i]-exact) < 1e-10, key)
                        slopes[n, state, scope, i].append(abs(v-exact)/max(1., abs(exact)))
            for entry, (trial, x) in zip(row["trials"], schedule(row), strict=True):
                require(all(entry[k] == v for k, v in trial.items()), key)
                resize = trial.get("threshold", 0.) > 0
                group = ("above" if resize else "below" if "threshold" in trial else
                         "mixed" if "mixed" in trial else "signed")
                for n in RES:
                    m = entry[n]
                    ok &= matches(m, resize)
                    added = (2 if scope == "one" else 8) if resize else 0
                    require(m["vertices"] == row["base"][n]["vertices"]+added, key)
                    if group == "mixed":
                        q = row["mixed"][n]
                        require(abs(abs(q["mass"]/q["volume"]-1)-m["volume_error"]) < 1e-12, key)
                    if not resize:
                        require(0 <= m["nearest"] <= m["indexed"]+1e-12, key)
                    stats[n, group].append((scope, m))
            require(row["ok"] == ok and ok, key)
    require(not exports, "missing exports")
    radius_check(folder, headers(folder, "all"))
    for n in RES:
        for label, count in (("signed", 3480), ("mixed", 232), ("below", 116), ("above", 116)):
            trials = stats[n, label]
            require(len(trials) == count, (n, label))
            q = [m for _, m in trials]
            require(all(m["layout"] == m["rails"] == (label != "above") for m in q), label)
            print(n, label, count, "layout changes", Counter(s for s, m in trials if not m["layout"]),
                  "rail changes", sum(not m["rails"] for m in q), "worst relative volume", max(m["volume_error"] for m in q),
                  "nearest", max(m["nearest"] for m in q))
            if label != "above":
                err = [m["indexed"] for m in q]
                print("Indexed mm median/max", median(err), max(err),
                      "minimum retained cosine", min(m["minimum_cosine"] for m in q))
        for state in ("base", "mixed"):
            errors = [v for (k, s, _, _), values in slopes.items() if k == n and state == s for v in values]
            require(len(errors) == 870 and (n == "24" or max(errors) < .01), (n, state))
            misses = {(c, j): sum(v >= .01 for v in vs)
                      for (k, s, c, j), vs in slopes.items() if k == n and s == state and max(vs) >= .01}
            require(misses == ({("all", 3): 58} if n == "24" else {}), misses)
            print(n, state, len(errors), "volume slopes median/max", median(errors), max(errors), "misses", misses)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("folder", type=Path)
    check(parser.parse_args().folder)
