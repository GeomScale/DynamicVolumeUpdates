#!/usr/bin/env python3
"""Run relvol jobs, one per pinned core (laptop P-cores 0,2,4,6 by default), appending CSV lines to OUT.

Usage: run_jobs.py OUT JOBFILE [--cores 0,2,4,6] [--timeout SEC] [--stderr DIR]   (run from experiments/; binary
../build/relvol or $RELVOL_BIN)
JOBFILE: one job per line: '<case file> <method> key=value ...'. Jobs whose exact command already has a line in
OUT.done are skipped (resumable). Failures/timeouts are logged to OUT.log. --stderr DIR keeps the full stderr of every
finished job in DIR/<line number>.err (stage timings with verbose=1).
A job line may start with '@bin=PATH' (binary for this job, relative to experiments/) and/or '@timeout=SEC' (cap for
this job); the rest is passed to relvol. --wait-free: before each job a worker waits until no other relvol process is
pinned to its core for three checks a minute apart (other runners start their next job within a second, so a core
free for two minutes is not theirs any more); use it to share the PC with batches already running. A second
--wait-free runner with fewer, shorter checks (e.g. --free-checks 2 --free-interval 20) takes freed cores first: it
starts within a minute, before the first runner's third check, which then sees the core taken and starts over.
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
    ap.add_argument("--wait-free", action="store_true")
    ap.add_argument("--free-checks", type=int, default=3, help="--wait-free: consecutive free checks needed (3)")
    ap.add_argument("--free-interval", type=float, default=60, help="--wait-free: seconds between checks (60)")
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

    def core_taken(core):
        for pid in os.listdir("/proc"):
            if not pid.isdigit():
                continue
            try:
                with open(f"/proc/{pid}/cmdline", "rb") as f:
                    argv = f.read().split(b"\0")
                if not argv or not os.path.basename(argv[0]).startswith(b"relvol"):
                    continue
                if os.sched_getaffinity(int(pid)) == {int(core)}:
                    return True
            except (OSError, ProcessLookupError):
                continue
        return False

    def wait_free(core):
        free = 0
        while free < a.free_checks:
            free = 0 if core_taken(core) else free + 1
            if free < a.free_checks:
                time.sleep(a.free_interval)

    def worker(core):
        env = dict(os.environ, OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1")
        while True:
            if a.wait_free:
                if q.empty():
                    return
                wait_free(core)
            try:
                ln, j = q.get_nowait()
            except queue.Empty:
                return
            toks, binary, tmax = j.split(), BIN, a.timeout
            while toks and toks[0].startswith("@"):
                k, v = toks.pop(0)[1:].split("=", 1)
                if k == "bin":
                    binary = v if os.path.isabs(v) else os.path.join(HERE, v)
                elif k == "timeout":
                    tmax = float(v)
            cmd = ["taskset", "-c", core, binary] + toks
            try:
                p = subprocess.run(cmd, capture_output=True, text=True, timeout=tmax, env=env)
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
                        f.write(f"TIMEOUT {tmax}s {j}\n")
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
