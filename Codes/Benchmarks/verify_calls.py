#!/usr/bin/env python3
"""Recompute the main paper and site comparisons from the 538,272 timed calls.

Python 3.10+, standard library. No build, internet access or third-party packages.
In the extracted archive run python3 verify_calls.py from any directory.
"""
import argparse
from collections import Counter
import csv
import gzip
import hashlib
from itertools import permutations
import io
import json
from pathlib import Path
from statistics import median

HERE = Path(__file__).resolve().parent
MEASURES = ["median", "slowest5", "slowest1"]
METHODS = ["stock", "large", "large3"]
EXCLUDED = {"sd", "sdp", "split", "splitmix", "splitpair", "ctrl", "slope"}
N = 2016


def check(condition, description):
    if not condition:
        raise ValueError(description)


def check_number(got, expected):
    check(abs(float(got)-expected) <= 1.01e-7, f"reported {got} vs recomputed {expected}")


def read(path):
    reader = gzip.open if path.suffix == ".gz" else open
    with reader(path, "rt", newline="", encoding="utf-8") as f:
        yield from csv.DictReader(f)


def summarize(ns):
    x = sorted(ns, reverse=True)
    check(len(x) == N, "incomplete timing series")
    return [median(x), sum(x[:101])/101, sum(x[:21])/21]


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(raw, tables, out, default_losses=False):
    run = json.loads((raw/"run.json").read_text())
    cpus = run["cpus"]
    check(len(cpus)==16 and run["warmups"]==1 and len(run["groups"])==89, "experiment size")
    check(run["flint"]=="3.6.0" and run["flags"].find("-O3")>=0, "build")
    check(len(set(cpus)) == 16 and run["thread_limit"] == 1, "thread plan")
    check(digest(raw / "plan.txt") == run["plan_sha256"], "parameter file")
    means = {(x["group"], x["method"]): x for x in read(tables / "means.csv")}
    by_order = {(x["group"], x["method"], x["order"]): x for x in read(tables / "order.csv")}
    check(len(means) == 178 and len(by_order) == 1068, "mean and order coverage")
    result = {(x["group"],x["method"]):x for x in read(tables/"installed.csv")}
    for name, count in [("installed", 178), ("aggregate", 4), ("order", 1068), ("means", 178)]:
        check(sum(1 for _ in read(tables / (name + ".csv"))) == count, "row count " + name)
    check(len(result)==178, "summary coverage")
    aggregate = {(x["method"],x["settings"]):x for x in read(tables/"aggregate.csv")}
    check(len(aggregate)==4, "summary counts")
    labels = ["Prism", "Prism_three_primes"]
    totals = {(m,s):[] for m in labels for s in ("all","restricted")}
    losses = io.StringIO(newline="")
    writer = csv.writer(losses, lineterminator="\n")
    writer.writerow(["group","method","d","H","seed","poly_tag","core","order","flint_ns",
                     "prism_ns","extra_ns","p","r","lifts","trials","lll"])
    tags = set()
    n_calls = 0
    for g in run["groups"]:
        name = g["id"]
        check(g["n"]==N and g["methods"]==METHODS and g["rounds"]==1, name)
        check(g["screens"]==0 and g["cap_ms"]==0, name)
        conf = json.loads((raw/(name+".json")).read_text())
        check(conf["max_observed_threads"] == 1 and conf["verified"] == 3*N, "single-thread calls " + name)
        inputs, calls = raw/(name+".inputs.csv.gz"),raw/(name+".csv.gz")
        check(digest(inputs)==conf["inputs_sha256"], "input archive "+name)
        check(digest(calls)==conf["measurements_sha256"], "timing archive "+name)
        source = {int(r["seed"]):r for r in read(inputs)}
        seeds = list(range(g["start"], g["start"]+N))
        check(sorted(source)==seeds, "seed coverage "+name)
        tags.update(x["poly_tag"] for x in source.values())
        wall = {s:{} for s in seeds}
        work = {}
        order = {s:[""]*3 for s in seeds}
        for x in read(calls):
            seed, method, pos = int(x["seed"]),x["method"],int(x["pos"])
            cpu = cpus[(seed-g["start"])%16]
            check(int(x["core"])==cpu==int(source[seed]["core"]), "core")
            check(method in METHODS and 0<=pos<3 and method not in wall[seed], "invocation")
            check(not order[seed][pos] and int(x["cpu_ns"])>0 and int(x["wall_ns"])>0, "record")
            order[seed][pos] = method
            wall[seed][method] = int(x["wall_ns"])
            work[seed, method] = tuple(int(x[k]) for k in ("p","r","lifts","trials","lll"))
            n_calls += 1
        orders = Counter((int(source[s]["core"]),tuple(order[s])) for s in seeds)
        check(orders==Counter({(cpu,perm):21 for cpu in cpus for perm in permutations(METHODS)}), "orders")
        base = [wall[s]["stock"] for s in seeds]
        reference = summarize(base)
        for label,m in zip(labels, METHODS[1:]):
            r = result[name,label]
            kept = g["family"] not in EXCLUDED
            check(int(r["restricted"])==int(kept) and g["family"]==r["generator"], "population")
            check(int(r["first_seed"])==g["start"] and int(r["N"])==N and int(r["parameter_b"])==g["b"], "origin")
            check({int(x["d"]) for x in source.values()}=={int(r["d"])}=={g["d"]}, "degree")
            check_number(r["H_median"],median(int(x["H"]) for x in source.values()))
            times = [wall[s][m] for s in seeds]
            avg = means[name, label]
            check(int(avg["N"]) == N, "mean sample size")
            check_number(avg["flint_mean_ms"], sum(base) / (N * 1e6))
            check_number(avg["prism_mean_ms"], sum(times) / (N * 1e6))
            check_number(avg["ratio_of_means"], sum(base) / sum(times))
            for perm in permutations(METHODS):
                selected = [s for s in seeds if tuple(order[s]) == perm]
                section = by_order[name, m, " ".join(perm)]
                check(int(section["N"]) == len(selected) == 336, "order sample size")
                f, p = (median(wall[s][key] for s in selected) for key in ("stock", m))
                check_number(section["stock_median_ms"], f / 1e6)
                check_number(section["median_ms"], p / 1e6)
                check_number(section["median_speedup"], f / p)
                check_number(section["wins"], sum(wall[s][m] < wall[s]["stock"] for s in selected))
            statistics = summarize(times)
            ratios = []
            for key,t0,t1 in zip(MEASURES,reference,statistics):
                check_number(r[key+"_flint_ms"],t0/1e6)
                check_number(r[key+"_prism_ms"],t1/1e6)
                check_number(r[key+"_speedup"],t0/t1)
                ratios.append(t0/t1)
            paired = list(zip(times,base))
            n = [sum(a<b for a,b in paired),sum(a==b for a,b in paired),sum(a>b for a,b in paired),
                 sum(a-b>=1000000 for a,b in paired),sum(a>=2*b and a-b>=1000000 for a,b in paired)]
            for col,value in zip(("wins","ties","losses","losses_1ms","losses_2x_and_1ms"),n):
                check_number(r[col],value)
            check_number(r["max_prism_over_flint"],max(a/b for a,b in paired))
            check_number(r["max_prism_minus_flint_ms"],max(a-b for a,b in paired)/1e6)
            for k,col in ((3,"trial_pct"),(4,"lattice_pct")):
                check_number(r[col],100*sum(work[s,m][k]>0 for s in seeds)/N)
            for s,(a,b) in zip(seeds,paired):
                if a>b and (not default_losses or m == "large"):
                    x=source[s]
                    writer.writerow([name,label,x["d"],x["H"],s,x["poly_tag"],x["core"],
                                     " ".join(order[s]),b,a,a-b,*work[s,m]])
            for scope in ("all","restricted") if kept else ("all",):
                totals[label,scope].append((ratios,n,all(work[s,m][3]==0 for s in seeds)))
    check(len(tags)==N*89 and n_calls==538272,"input and call coverage")
    for pair,stats in totals.items():
        r=aggregate[pair]
        check_number(r["n_settings"],len(stats))
        check_number(r["faster_all_three"],sum(min(x[0])>1 for x in stats))
        check_number(r["no_trial_settings"],sum(x[2] for x in stats))
        method, scope = pair
        lower = min(float(z["min_lower_joint95"]) for z in result.values()
                    if z["method"] == method and (scope == "all" or int(z["restricted"])))
        check_number(r["min_lower_joint95"], lower)
        for k,col in enumerate(("wins","ties","losses","losses_1ms","losses_2x_and_1ms")):
            check_number(r[col],sum(x[1][k] for x in stats))
        estimates=[median(x[0][j] for x in stats) for j in range(3)]
        for k,col in enumerate(MEASURES):
            check_number(r[col+"_speedup"],estimates[k])
        print(*pair,len(stats),"settings, FLINT / Prism",*(f"{z:.4f}" for z in estimates),
              " losses",sum(x[1][2] for x in stats))
    if out:
        out.write_bytes(losses.getvalue().encode())
    else:
        check((tables/"losses.csv").read_bytes()==losses.getvalue().encode(),"losses table")
    print("Verified",n_calls,"calls and",len(tags),"distinct input fingerprints across",N*89,
          "records. Timings, paired losses, counters, orders, means and group medians agree.")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--raw",type=Path,default=HERE/"bridge")
    p.add_argument("--tables",type=Path,default=HERE)
    p.add_argument("--write-losses",type=Path)
    p.add_argument("--default-losses", action="store_true",
                   help="check only the default mode in losses.csv, as in Report/data")
    a=p.parse_args()
    verify(a.raw,a.tables,a.write_losses,a.default_losses)


if __name__=="__main__":
    main()
