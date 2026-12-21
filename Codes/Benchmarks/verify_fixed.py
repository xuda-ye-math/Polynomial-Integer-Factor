#!/usr/bin/env python3
"""Check the 22 fixed, previously used inputs independently of the main sample."""
import argparse
from collections import Counter
import hashlib
import json
import math
from pathlib import Path
from statistics import median

from verify_calls import check, check_number, read


def polynomial(data):
    n, *values = map(int, data.split())
    check(len(values) == n and n > 0 and values[-1] != 0, "polynomial encoding")
    return values


def verify_product(root, entry, records):
    """Reconstruct one fixed input from the canonical integer factors on disk."""
    name = entry["id"]
    source = (root / "inputs" / (name + ".poly")).read_bytes()
    check(hashlib.sha256(source).hexdigest() == entry["sha256"], name + " input hash")
    values = polynomial(source)
    height = 1 + (max(map(abs, values))-1).bit_length()
    check((len(values)-1, height) == (entry["d"], entry["H"]), name + " size")
    saved = (root / "factors" / (name + ".txt")).read_bytes()
    digest = hashlib.sha256(saved).hexdigest()
    content, *lines = saved.splitlines()
    check(len(lines) == entry["wanted"], name + " factor count")
    for row in records:
        if row["completed"] == "1":
            check(row["factors_sha256"] == digest and int(row["factors"]) == len(lines),
                  name + " recorded factors")
    product = [int(content)]
    seen = set()
    for line in lines:
        raw_e, raw_f = line.split(b" ", 1)
        e = int(raw_e)
        f = polynomial(raw_f)
        check(len(f) > 1 and f[-1] > 0 and math.gcd(*f) == 1 and tuple(f) not in seen,
              name + " primitive factors")
        check(0 < e and len(product) + e*(len(f)-1) <= len(values), name + " multiplicity")
        seen.add(tuple(f))
        for _ in range(e):
            result = [0] * (len(product)+len(f)-1)
            for i, x in enumerate(product):
                if x:
                    for j, y in enumerate(f):
                        result[i+j] += x*y
            product = result
    check(product == values, name + " exact product")


def verify(folder, products=None):
    table = {r["id"]: r for r in read(folder / "fixed.csv")}
    calls = list(read(folder / "fixed-calls.csv"))
    check(len(calls) == 348 and len(table) == 22, "coverage")
    if products is not None:
        original = json.loads((products / "protocol.json").read_text(encoding="utf-8"))
        manifest = {row["id"]: row for row in original["groups"]}
        check(set(manifest) == set(table), "fixed product coverage")
    check(Counter((int(r["calls_per_library"]), int(r["limit_s"]))
                  for r in table.values()) == {(9, 60): 17, (5, 120): 4, (1, 600): 1}, "limits")
    for name, row in table.items():
        n = int(row["calls_per_library"])
        obs = [x for x in calls if x["group"] == name]
        if products is not None:
            info = manifest[name]
            check((info["d"], info["H"], info["cap_s"], info["rounds"]) ==
                  (int(row["d"]), int(row["H"]), int(row["limit_s"]), n), name + " parameters")
            verify_product(products, info, obs)
        check(len(obs) == 2*n, name)
        check(len({x["factors_sha256"] for x in obs if x["completed"] == "1"}) == 1, name)
        for j in range(n):
            pair = [x for x in obs if int(x["round"]) == j]
            check(sorted(x["method"] for x in pair) == ["large", "stock"], name)
            check({x["position"] for x in pair} == {"0", "1"}, name)
            check(len({(x["seed"], x["core"]) for x in pair}) == 1, name)
        for x in obs:
            censored = name == "S10" and x["method"] == "stock"
            check(x["cap_s"] == row["limit_s"] and x["d"] == row["d"]
                  and x["H"] == row["H"], name)
            check(int(x["completed"]) == int(not censored) and
                  int(x["timeout"]) == int(censored), name)
            if censored:
                check(x["wall_ns"] == "", name)
            else:
                check(0 < int(x["wall_ns"]) < int(x["cap_s"]) * 10**9, name)
                check(len(x["factors_sha256"]) == 64, name)
        for method, key in [("large", "prism_ms"), ("stock", "flint_ms")]:
            if name == "S10" and method == "stock":
                check(row["flint_timeout"] == "1" and not row[key] and not row["ratio"], name)
                continue
            ns = median(int(x["wall_ns"]) for x in obs if x["method"] == method)
            check_number(row[key], ns/1e6)
        if name != "S10":
            check(row["flint_timeout"] == "0", name)
            check_number(row["ratio"], float(row["flint_ms"]) / float(row["prism_ms"]))
    print("Verified 348 calls on 22 fixed polynomials, including one censored FLINT call.")
    if products is not None:
        print("Checked all 347 completed factor digests and multiplied back 22 fixed polynomials.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--tables", type=Path, default=Path(__file__).resolve().parents[2] / "Report/data")
    parser.add_argument("--products", type=Path, help="directory containing the archived inputs and factors")
    args = parser.parse_args()
    verify(args.tables, args.products)
