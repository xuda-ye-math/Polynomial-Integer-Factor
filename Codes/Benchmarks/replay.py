#!/usr/bin/env python3
"""Run the 89 settings with one thread per method on separate Linux physical cores."""

import argparse
import csv
import gzip
import hashlib
import io
import json
import os
import platform
import subprocess
import time
from datetime import datetime, timezone
from pathlib import Path

METHODS = ["stock", "large", "large3"]
FIELDS = "id family d b start n rounds methods screens screen_methods cap_ms".split()


def groups(path):
    ret = []
    for text in path.read_text().splitlines():
        cells = text.partition("#")[0].split()
        if not cells:
            continue
        g = dict(zip(FIELDS, cells, strict=True))
        for k in "d b start n rounds screens cap_ms".split():
            g[k] = int(g[k])
        for k in ("methods", "screen_methods"):
            g[k] = [] if g[k] == "-" else g[k].split(",")
        require(
            g["methods"] == METHODS
            and g["n"] == 2016
            and g["rounds"] == 1
            and not g["screens"]
            and not g["cap_ms"]
            and not g["screen_methods"]
            and g["id"].replace("_", "").isalnum(),
            text,
        )
        ret.append(g)
    require(len(ret) == len({g["id"] for g in ret}) == 89, "plan size")
    return ret


def require(v, msg):
    if not v:
        raise ValueError(msg)


def now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def sha(f):
    return hashlib.sha256(f.read_bytes()).hexdigest()


def save(f, data):
    temp = f.with_suffix(".part")
    temp.write_text(json.dumps(data, indent=2) + "\n")
    temp.replace(f)


def collect(f, src, n):
    rows = [s.read_bytes().splitlines() for s in src]
    require(all(len(x) == n + 1 and x[0] == rows[0][0] for x in rows), f)
    raw = b"\n".join([rows[0][0]] + [line for block in rows for line in block[1:]]) + b"\n"
    f.write_bytes(gzip.compress(raw, compresslevel=6, mtime=0))
    return list(csv.DictReader(io.StringIO(raw.decode("ascii"))))


def read(p):
    with gzip.open(p, "rt") as fp:
        return list(csv.DictReader(fp))


def main():
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("client", type=Path)
    cli.add_argument("output", type=Path)
    cli.add_argument("--plan", type=Path, default=Path(__file__).with_name("settings.txt"))
    cli.add_argument(
        "--reference", type=Path, help="reference bridge directory for checking inputs and call orders"
    )
    cli.add_argument("--cpus", default=",".join(map(str, range(16))))
    cli.add_argument(
        "--flags",
        default="-O3 -DNDEBUG -march=native -fno-strict-aliasing",
        help="compiler flags to record if the client used different build options",
    )
    args = cli.parse_args()
    cpus = [int(c) for c in args.cpus.split(",")]
    require(
        len(cpus) == 16 and set(cpus) <= os.sched_getaffinity(0), "16 accessible physical cores needed"
    )
    topology = Path("/sys/devices/system/cpu")
    require(
        len({(topology / f"cpu{c}/topology/thread_siblings_list").read_text() for c in cpus}) == 16,
        "sibling CPUs",
    )
    app = args.client.resolve()
    out = args.output.resolve()
    out.mkdir(exist_ok=True, parents=True)
    plan = groups(args.plan)
    env = {k: v for k, v in os.environ.items() if not k.startswith(("PRISM_", "SP_"))}
    env.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    gov = topology / f"cpu{cpus[0]}/cpufreq/scaling_governor"
    file = out / "run.json"
    meta = dict(
        groups=plan,
        sha256=sha(app),
        cpus=cpus,
        warmups=1,
        block_size=0,
        detail=False,
        coefficients=False,
        platform=platform.platform(),
        governor=gov.read_text().strip() if gov.exists() else None,
        compiler=subprocess.check_output(["g++", "--version"], text=True).splitlines()[0],
        arithmetic=subprocess.check_output(
            ["pkg-config", "--modversion", "gmp", "mpfr"], text=True
        ).splitlines(),
        flint=subprocess.check_output(["pkg-config", "--modversion", "flint"], text=True).strip(),
        flags=args.flags,
        thread_limit=1,
        plan_sha256=sha(args.plan),
    )
    require(meta["flint"] == "3.6.0", "expected FLINT 3.6.0")
    if file.exists():
        require(sha(out / "plan.txt") == meta["plan_sha256"], "saved settings changed")
        run = json.loads(file.read_text())
        require(all(run[k] == v for k, v in meta.items()), "build, environment or plan changed")
    else:
        run = dict(meta, started=now())
        save(file, run)
        (out / "plan.txt").write_bytes(args.plan.read_bytes())
    for num, g in enumerate(plan, 1):
        name = g["id"]
        f = out / (name + ".json")
        x = out / (name + ".inputs.csv.gz")
        y = out / (name + ".csv.gz")
        if f.exists():
            rec = json.loads(f.read_text())
            require(
                rec["inputs_sha256"] == sha(x) and rec["measurements_sha256"] == sha(y),
                "saved timings changed",
            )
            continue
        start = now()
        t = time.monotonic()
        print(start, "begin", f"{num}/89", name, flush=True)
        folder = out / (name + ".work")
        folder.mkdir(exist_ok=True)
        # A process handles every sixteenth seed on its assigned physical core.
        jobs = {}
        inputs = []
        timings = []
        threads = 1
        try:
            for j, cpu in enumerate(cpus):
                inp = folder / f"{j}.input"
                times = folder / f"{j}.csv"
                inputs.append(inp)
                timings.append(times)
                cmd = [
                    "taskset",
                    "-c",
                    str(cpu),
                    str(app),
                    g["family"],
                    str(g["d"]),
                    str(g["b"]),
                    str(g["start"]),
                    "2016",
                    "1",
                    ",".join(METHODS),
                    "0",
                    "-",
                    "0",
                    str(j),
                    "16",
                    "1",
                    str(inp),
                ]
                with times.open("w") as fp:
                    jobs[cpu] = subprocess.Popen(cmd, env=env, stdout=fp)
            while True:
                active = [v for v in jobs.values() if v.poll() is None]
                if not active:
                    break
                for v in active:
                    try:
                        threads = max(threads, len(os.listdir(f"/proc/{v.pid}/task")))
                    except FileNotFoundError:
                        pass
                time.sleep(0.05)
            require(all(v.returncode == 0 for v in jobs.values()), ("worker failed", name))
        finally:
            for proc in jobs.values():
                if proc.poll() is None:
                    proc.terminate()
                    proc.wait()
        require(threads == 1, "multiple threads in one factorization")
        elapsed = time.monotonic() - t
        source = collect(x, inputs, 126)
        results = collect(y, timings, 378)
        seeds = {r["seed"] for r in source}
        require(seeds == set(map(str, range(g["start"], g["start"] + 2016))), name)
        require(len({(r["seed"], r["method"]) for r in results}) == 6048, name)
        if args.reference:
            ref = args.reference
            require(
                sorted(source, key=lambda z: z["seed"])
                == sorted(read(ref / x.name), key=lambda z: z["seed"]),
                "input mismatch " + name,
            )

            def order(table):
                return {(z["seed"], z["core"], z["pos"]): z["method"] for z in table}

            require(order(results) == order(read(ref / y.name)), "order mismatch " + name)
        end = now()
        save(
            f,
            dict(
                started=start,
                n=g["n"],
                ended=end,
                elapsed=round(elapsed, 4),
                blocks=[
                    dict(
                        start=g["start"],
                        n=g["n"],
                        started=start,
                        ended=end,
                        warmups=1,
                        elapsed=round(elapsed, 4),
                    )
                ],
                max_observed_threads=threads,
                verified=len(results),
                measurements_sha256=sha(y),
                inputs_sha256=sha(x),
            ),
        )
        for shard in inputs + timings:
            shard.unlink()
        folder.rmdir()
        print(end, "complete", f"{num}/89", name, f"{elapsed:.2f}s", flush=True)
    if "ended" not in run:
        run["ended"] = now()
        save(file, run)
    print("Verified 538272 calls on 179424 inputs.", flush=True)


if __name__ == "__main__":
    main()
