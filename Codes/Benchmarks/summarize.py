#!/usr/bin/env python3
"""Rebuild the single-call tables from the measurement archive with NumPy."""

import argparse
import csv
import json
from itertools import permutations
from pathlib import Path
from statistics import mean, median

import numpy as np
from bootstrap import draws
from verify_calls import EXCLUDED, MEASURES, METHODS, N, read, summarize, verify

LABELS = ("Prism", "Prism_three_primes")


def write(path, rows):
    with path.open("w", newline="") as out:
        tab = csv.DictWriter(out, rows[0].keys(), lineterminator="\n")
        tab.writeheader()
        for row in rows:
            tab.writerow(
                {
                    k: (round(float(x), 8) if isinstance(x, (float, np.floating)) else x)
                    for k, x in row.items()
                }
            )


def groups(raw, dest):
    plan = json.loads((raw / "run.json").read_text())["groups"]
    settings = []
    orders = []
    means = []
    for j, g in enumerate(plan, 1):
        name = g["id"]
        times = read(raw / (name + ".csv.gz"))
        inputs = sorted(read(raw / (name + ".inputs.csv.gz")), key=lambda x: int(x["seed"]))
        keys = [x["seed"] for x in inputs]
        measurements = {(r["seed"], r["method"]): r for r in times}
        sequence = {
            k: " ".join(sorted(METHODS, key=lambda m: int(measurements[k, m]["pos"]))) for k in keys
        }
        wall = {m: [int(measurements[k, m]["wall_ns"]) for k in keys] for m in METHODS}
        base = wall["stock"]
        stats = {m: summarize(wall[m]) for m in METHODS}
        lo, hi, lb = np.quantile(draws(raw, g), [0.025, 0.975, 0.05 / 3], axis=0)
        for idx, (m, label) in enumerate(zip(METHODS[1:], LABELS)):
            x = wall[m]
            ex = [a - b for a, b in zip(x, base)]
            d = dict(
                group=name,
                generator=g["family"],
                d=g["d"],
                H_median=median(int(r["H"]) for r in inputs),
                parameter_b=g["b"],
                first_seed=g["start"],
                N=N,
                restricted=int(g["family"] not in EXCLUDED),
                method=label,
            )
            for h, metric in enumerate(MEASURES):
                f, p = stats["stock"][h], stats[m][h]
                for k, v in zip(
                    ("flint_ms", "prism_ms", "speedup", "lo95", "hi95"),
                    (f / 1e6, p / 1e6, f / p, lo[idx, h], hi[idx, h]),
                ):
                    d[metric + "_" + k] = v
            d.update(
                min_lower_joint95=lb[idx].min(),
                wins=sum(a < 0 for a in ex),
                ties=ex.count(0),
                losses=sum(a > 0 for a in ex),
                losses_1ms=sum(a >= 10**6 for a in ex),
                losses_2x_and_1ms=sum(a >= max(b, 10**6) for a, b in zip(ex, base)),
                max_prism_over_flint=max(a / b for a, b in zip(x, base)),
                max_prism_minus_flint_ms=max(ex) / 1e6,
                trial_pct=100 * sum(int(measurements[k, m]["trials"]) > 0 for k in keys) / N,
                lattice_pct=100 * sum(int(measurements[k, m]["lll"]) > 0 for k in keys) / N,
            )
            settings.append(d)
            means.append(
                dict(
                    group=name,
                    method=label,
                    N=N,
                    flint_mean_ms=mean(base) / 1e6,
                    prism_mean_ms=mean(x) / 1e6,
                    ratio_of_means=sum(base) / sum(x),
                )
            )
            for perm in permutations(METHODS):
                order = " ".join(perm)
                take = [i for i, k in enumerate(keys) if sequence[k] == order]
                f, p = [median(v[i] for i in take) for v in [base, x]]
                orders.append(
                    dict(
                        group=name,
                        method=m,
                        order=order,
                        N=len(take),
                        stock_median_ms=f / 1e6,
                        median_ms=p / 1e6,
                        median_speedup=f / p,
                        wins=sum(x[i] < base[i] for i in take),
                    )
                )
        if j % 10 == 0:
            print(j, "settings", flush=True)
    write(dest / "installed.csv", settings)
    write(dest / "order.csv", orders)
    write(dest / "means.csv", means)
    totals = []
    for subset in ["all", "restricted"]:
        for m in LABELS:
            rows = [r for r in settings if r["method"] == m and (subset == "all" or r["restricted"])]
            d = dict(
                method=m,
                settings=subset,
                n_settings=len(rows),
                faster_all_three=sum(min(r[k + "_speedup"] for k in MEASURES) > 1 for r in rows),
            )
            for k in MEASURES:
                d[k + "_speedup"] = median(r[k + "_speedup"] for r in rows)
            for k in ("wins", "ties", "losses", "losses_1ms", "losses_2x_and_1ms"):
                d[k] = sum(r[k] for r in rows)
            d["min_lower_joint95"] = min(r["min_lower_joint95"] for r in rows)
            d["no_trial_settings"] = sum(not r["trial_pct"] for r in rows)
            totals.append(d)
    write(dest / "aggregate.csv", totals)
    verify(raw, dest, dest / "losses.csv")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("raw", type=Path)
    ap.add_argument("tables", type=Path)
    args = ap.parse_args()
    args.tables.mkdir(parents=True, exist_ok=True)
    groups(args.raw, args.tables)
