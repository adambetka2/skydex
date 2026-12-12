"""Gated job queue: at most 2 concurrent workers; a new worker is started
only while the 1-minute load is < 26 (re-read before every launch).
Usage: run_queue.py jobs.txt log.txt [done_marker_prefix]
Each jobs.txt line is a shell command; a job whose output file marker
(line prefix before '|' if present as 'cmd ||| marker') exists is skipped.
Format: command<TAB>output_file_that_must_exist_when_done
"""
import os, subprocess, sys, time

def load1():
    with open("/proc/loadavg") as f:
        return float(f.read().split()[0])

def main():
    jobs_path, log_path = sys.argv[1], sys.argv[2]
    maxpar = 2
    jobs = []
    with open(jobs_path) as f:
        for line in f:
            line = line.rstrip("\n")
            if not line or line.startswith("#"):
                continue
            parts = line.split("\t")
            jobs.append((parts[0], parts[1] if len(parts) > 1 else ""))
    running = {}  # pid -> (cmd, marker, outfile_log)
    done = failed = 0
    idx = 0
    while idx < len(jobs) or running:
        # reap
        for pid in list(running):
            rc = running[pid]["proc"].poll()
            if rc is not None:
                ent = running.pop(pid)
                cmd, marker, lg = ent["cmd"], ent["marker"], ent["lg"]
                try: lg.close()
                except Exception: pass
                ok = (rc == 0) and (not marker or os.path.exists(marker))
                with open(log_path, "a") as f:
                    f.write(f"{'DONE' if ok else 'FAIL'} rc={rc} {cmd}\n")
                done += int(ok); failed += int(not ok)
                print(f"{'DONE' if ok else 'FAIL'} {cmd}", flush=True)
        # launch while slots free and gate open
        while idx < len(jobs) and len(running) < maxpar:
            cmd, marker = jobs[idx]
            if marker and os.path.exists(marker):
                with open(log_path, "a") as f:
                    f.write(f"SKIP {cmd}\n")
                idx += 1; done += 1
                continue
            if load1() >= 26.0:
                break
            lg = open(log_path + ".worker", "a")
            p = subprocess.Popen(["nice", "-n", "19", "ionice", "-c3", "bash", "-c",
                                  "export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1; " + cmd],
                                 stdout=lg, stderr=subprocess.STDOUT)
            running[p.pid] = dict(proc=p, cmd=cmd, marker=marker, lg=lg)
            idx += 1
            print(f"START pid={p.pid} load={load1():.1f} {cmd}", flush=True)
        if running or idx < len(jobs):
            time.sleep(15)
    print(f"ALL DONE ok={done} fail={failed}", flush=True)

if __name__ == "__main__":
    main()
