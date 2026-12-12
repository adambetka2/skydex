#!/usr/bin/env python
"""Run 01_search.py over all sets of the given datasets with at most NWORK single-threaded workers.
A worker is started only while the 1-minute load average is below LOAD_MAX.

Usage: 02_run_all.py lmc m13 s1092 [--nwork 6] [--ninj-lmc 3000] [--ninj-m13 3000]
"""
import os, sys, time, subprocess, argparse

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
PY = os.path.join(ROOT, ".venv", "bin", "python")
LOAD_MAX = 27.0          # project ceiling of 2026-12-12 (32 cores): start a worker only while the 1-minute load is below 27
TAG = os.environ.get("FLARE_TAG", "")
SEARCH = os.path.join(ROOT, "work", "flare", "search" + ("_" + TAG if TAG else ""))
LOGS = os.path.join(ROOT, "work", "flare", "logs" + ("_" + TAG if TAG else ""))
DATES = {"lmc": (1, 0), "m13": (1, 0), "s1092": (0,)}


def load1():
    with open("/proc/loadavg") as f:
        return float(f.read().split()[0])


def active():
    """Sets being processed now by any 01_search.py worker of this user (also workers started by an earlier runner)."""
    o = subprocess.run(["ps", "-u", str(os.getuid()), "-o", "args="], capture_output=True, text=True).stdout
    act = set()
    for ln in o.split("\n"):
        if "code/flare/01_search.py" in ln:
            w = ln.split(); k = [i for i, x in enumerate(w) if x.endswith("01_search.py")]
            if k and len(w) > k[0] + 3: act.add((w[k[0] + 1], w[k[0] + 2], int(w[k[0] + 3])))
    return act


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ds", nargs="+")
    ap.add_argument("--nwork", type=int, default=10)
    ap.add_argument("--ninj", type=int, default=3000)
    a = ap.parse_args()
    jobs = []
    for ds in a.ds:
        for date in DATES[ds]:
            for i in range(1, 19):
                det = f"wfi{i:02d}"
                if not os.path.exists(os.path.join(SEARCH, ds, f"{det}_d{date}.done")):
                    jobs.append((ds, det, date))
    jobs.sort(key=lambda j: j[1] != "wfi01")          # detector wfi01 first (control-only threshold check)
    print(len(jobs), "sets to run", flush=True)
    env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", NUMEXPR_NUM_THREADS="1")
    running = []
    os.makedirs(LOGS, exist_ok=True)
    done = lambda j: os.path.exists(os.path.join(SEARCH, j[0], f"{j[1]}_d{j[2]}.done"))
    while jobs or running:
        running = [(p, j) for p, j in running if p.poll() is None]
        act = active()
        jobs = [j for j in jobs if not done(j)]
        todo = [j for j in jobs if j not in act]
        if todo and len(act) < a.nwork:
            if load1() < LOAD_MAX:
                ds, det, date = todo[0]; jobs.remove(todo[0])
                log = open(os.path.join(LOGS, f"{ds}_{det}_d{date}.log"), "w")
                p = subprocess.Popen(["nice", "-n", "19", "ionice", "-c3", PY, os.path.join(ROOT, "code", "flare", "01_search.py"), ds, det, str(date),
                                      "--ninj", str(a.ninj)], stdout=log, stderr=subprocess.STDOUT, env=env)
                running.append((p, (ds, det, date)))
                print(time.strftime("%H:%M:%S"), "started", ds, det, date, "pid", p.pid, "load", load1(), flush=True)
                time.sleep(20)          # let the load average register the new worker before the next test
                continue
            else:
                print(time.strftime("%H:%M:%S"), "load", load1(), "waiting", flush=True)
        time.sleep(30)
    print("ALL SETS DONE", flush=True)


if __name__ == "__main__":
    main()
