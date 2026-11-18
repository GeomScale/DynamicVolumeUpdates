#!/usr/bin/env python3
"""Run relvol jobs, one per pinned core (laptop P-cores 0,2,4,6 by default), appending CSV lines to OUT.

Usage: run_jobs.py OUT JOBFILE [--cores 0,2,4,6] [--timeout SEC] [--stderr DIR]   (run from experiments/; binary
../build/relvol or $RELVOL_BIN)
JOBFILE: one job per line: '<case file> <method> key=value ...'. Jobs whose exact command already has a line in
OUT.done are skipped (resumable). Failures/timeouts are logged to OUT.log. --stderr DIR keeps the full stderr of every
finished job in DIR/<line number>.err (stage timings with verbose=1).
"""
import argparse
import os
import queue
import subprocess
import threading
import time

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("RELVOL_BIN", os.path.join(HERE, "..", "build", "relvol"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("out")
    ap.add_argument("jobs")
    ap.add_argument("--cores", default="0,2,4,6")
    ap.add_argument("--timeout", type=float, default=3600)
    ap.add_argument("--stderr", default="")
    a = ap.parse_args()
    done = set()
    if os.path.exists(a.out + ".done"):
        done = set(open(a.out + ".done").read().splitlines())
    jobs = [l.strip() for l in open(a.jobs) if l.strip() and not l.startswith("#")]
    q = queue.Queue()
    for ln, j in enumerate(jobs, 1):
        if j not in done:
            q.put((ln, j))
    lock = threading.Lock()
    total = q.qsize()
    t0 = time.time()
    count = [0]

    def worker(core):
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
        while True:
            try:
                ln, j = q.get_nowait()
            except queue.Empty:
                return
            cmd = ["taskset", "-c", core, BIN] + j.split()
            try:
                p = subprocess.run(cmd, capture_output=True, text=True, timeout=a.timeout, env=env)
                ok = p.returncode == 0 and p.stdout.strip()
                if a.stderr:
                    os.makedirs(a.stderr, exist_ok=True)
                    with open(os.path.join(a.stderr, f"{ln}.err"), "w") as f:
                        f.write(j + "\n" + p.stderr)
                with lock:
                    if ok:
                        with open(a.out, "a") as f:
                            f.write(p.stdout.strip().splitlines()[-1] + "\n")
                    with open(a.out + ".log", "a") as f:
                        if not ok:
                            f.write(f"FAIL rc={p.returncode} {j}\n{p.stderr[-2000:]}\n")
                    with open(a.out + ".done", "a") as f:
                        f.write(j + "\n")
            except subprocess.TimeoutExpired as e:
                if a.stderr:   # stderr up to the kill (bytes from TimeoutExpired even with text=True)
                    err = e.stderr.decode(errors="replace") if isinstance(e.stderr, bytes) else (e.stderr or "")
                    os.makedirs(a.stderr, exist_ok=True)
                    with open(os.path.join(a.stderr, f"{ln}.err"), "w") as f:
                        f.write(j + "\nTIMEOUT\n" + err)
                with lock:
                    with open(a.out + ".log", "a") as f:
                        f.write(f"TIMEOUT {a.timeout}s {j}\n")
                    with open(a.out + ".done", "a") as f:
                        f.write(j + "\n")
            with lock:
                count[0] += 1
                if count[0] % 20 == 0 or count[0] == total:
                    print(f"{count[0]}/{total} jobs, {time.time() - t0:.0f} s", flush=True)

    ts = [threading.Thread(target=worker, args=(c,)) for c in a.cores.split(",")]
    for t in ts:
        t.start()
    for t in ts:
        t.join()


if __name__ == "__main__":
    main()
