#!/usr/bin/env python3
"""Reproduce paired percentile limits for the published single-call experiment.

This companion to verify_calls.py reads existing timing logs. No factorization
routine is needed. All source identifiers in a given setting are distinct.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from verify_calls import HERE, MEASURES, METHODS, N, check, check_number, read

B = 2000


def draws(raw, group):
    name = group["id"]
    rows = sorted(read(raw / (name + ".inputs.csv.gz")), key=lambda r: r["origin"])
    # The original resampler indexes sorted source IDs. An observation here
    # is the whole triple of wall times for a single source.
    check(len(rows) == len({r["origin"] for r in rows}) == N, "source IDs " + name)
    index = {r["seed"]: i for i, r in enumerate(rows)}
    wall = np.zeros((N, 3), dtype=np.int64)
    for r in read(raw / (name + ".csv.gz")):
        i, j = index[r["seed"]], METHODS.index(r["method"])
        check(wall[i, j] == 0, "duplicate timing " + name)
        wall[i, j] = int(r["wall_ns"])
    check(np.all(wall > 0), "missing timing " + name)

    rng = np.random.default_rng([group["start"], 825700177])
    ratios = np.empty((B, 2, 3))
    for start in range(0, B, 64):
        k = min(B - start, 64)
        take = rng.integers(N, size=(k, N))
        # Sort separately by method after drawing the matched records.
        batch = wall.T[:, take].copy()
        batch.sort(axis=-1)
        stats = np.stack((np.median(batch, axis=-1),
                          batch[..., -101:].mean(axis=-1),
                          batch[..., -21:].mean(axis=-1)), axis=-1)
        ratios[start:start+k] = (stats[0] / stats[1:]).transpose(1, 0, 2)
    return ratios


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw", type=Path, default=HERE / "bridge")
    parser.add_argument("--tables", type=Path, default=HERE)
    args = parser.parse_args()
    groups = json.loads((args.raw / "run.json").read_text())["groups"]
    table = {(r["group"], r["method"]): r for r in read(args.tables / "installed.csv")}
    check(len(groups) == 89 and len(table) == 178, "coverage")
    checked = set()
    for g in groups:
        lo, hi, adj = np.quantile(draws(args.raw, g), [.025, .975, .05/3], axis=0)
        for j, label in enumerate(("Prism", "Prism_three_primes")):
            key = (g["id"], label)
            row = table[key]
            for k, stat in enumerate(MEASURES):
                check_number(row[stat + "_lo95"], lo[j, k])
                check_number(row[stat + "_hi95"], hi[j, k])
            check_number(row["min_lower_joint95"], adj[j].min())
            checked.add(key)
    check(checked == set(table), "setting and method pairs")
    print(f"Verified {len(checked)} paired comparisons, {7 * len(checked)} limits, "
          f"{B} resamples per setting.")


if __name__ == "__main__":
    main()
