#!/usr/bin/env python3
"""Show the job queue on this machine: every live run_jobs.py runner (output, job file, done / running / waiting) and
every running relvol process with its core and elapsed time. Run from experiments/ (or anywhere: paths are resolved
from each runner's working directory)."""
import os
import subprocess


def runners():
    out = []
    for pid in os.listdir("/proc"):
        if not pid.isdigit():
            continue
        try:
            argv = open(f"/proc/{pid}/cmdline", "rb").read().split(b"\0")
            argv = [x.decode() for x in argv if x]
            cwd = os.readlink(f"/proc/{pid}/cwd")
        except OSError:
            continue
        if len(argv) >= 4 and argv[0].startswith("python") and argv[1].endswith("run_jobs.py"):
            out.append((int(pid), cwd, argv[2:]))
    return out


def main():
    ps = subprocess.run(["ps", "-eo", "pid,ppid,psr,etime,args"], capture_output=True, text=True).stdout.splitlines()[1:]
    procs = [l.split(None, 4) for l in ps]
    for pid, cwd, args in sorted(runners()):
        res, jobf = os.path.join(cwd, args[0]), os.path.join(cwd, args[1])
        opts = " ".join(args[2:])
        jobs = [l.strip() for l in open(jobf) if l.strip() and not l.startswith("#")]
        done = set(open(res + ".done").read().splitlines()) if os.path.exists(res + ".done") else set()
        kids = [p for p in procs if p[1] == str(pid)]
        running = []
        for k in kids:   # run_jobs -> taskset -> relvol (taskset execs relvol: same pid)
            running.append((k[2], k[3], k[4]))
        ndone = sum(j in done for j in jobs)
        print(f"== runner {pid}: {os.path.basename(res)} ({os.path.basename(jobf)}) {opts}")
        print(f"   {len(jobs)} jobs: {ndone} done, {len(running)} running, {len(jobs) - ndone - len(running)} waiting")
        def bare(j):   # the job without its @bin=/@timeout= prefix, as relvol sees it
            return " ".join(t for t in j.split() if not t.startswith("@"))
        run_cmds = set()
        for core, et, a in sorted(running, key=lambda r: int(r[0])):
            binary, _, rest = a.partition(" ")
            run_cmds.add(rest.strip())
            print(f"   core {core:>2}  {et:>11}  {os.path.basename(os.path.dirname(binary))}: {rest.strip()[:105]}")
        waiting = [j for j in jobs if j not in done and bare(j) not in run_cmds]
        for j in waiting[:12]:
            print(f"   waiting   {bare(j)[:120]}")
        if len(waiting) > 12:
            print(f"   ... and {len(waiting) - 12} more")


if __name__ == "__main__":
    main()
