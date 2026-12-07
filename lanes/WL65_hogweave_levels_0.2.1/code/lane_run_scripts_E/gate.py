"""Memory gate for ONE python step (lane NLR HOGweave EDF, 2026-12-07).
    python -B -X utf8 gate.py <min free MB> <max wait min> <log prefix> <workdir> <script> [args ...]
Waits until at least <min free MB> of physical memory are available (polled every 20 s, at most <max wait min> minutes), then runs
ONE python process (same interpreter, -B -X utf8) in <workdir>, stdout / stderr to <log prefix>.stdout.txt / .stderr.txt, and records
the peak working set. Starts nothing when the memory never frees (exit 3). It never stops another process.
0.2.1: also waits while a WSL virtual machine is busy (another lane runs WSL steps); the pid of the started process is recorded."""
import json, os, subprocess, sys, time
import psutil
mn, mw, log, wd = float(sys.argv[1]), float(sys.argv[2]), sys.argv[3], sys.argv[4]; cmd = sys.argv[5:]
t0 = time.time()
def wsl_busy():
    """is a WSL virtual machine working right now? (vmmem / vmmemWSL cpu share; when it cannot be read: wsl.exe present and the machine above 85 % cpu)"""
    vm = [p for p in psutil.process_iter(["name"]) if (p.info["name"] or "").lower().startswith("vmmem")]
    wsl = [p for p in psutil.process_iter(["name"]) if (p.info["name"] or "").lower() == "wsl.exe"]
    if not vm and not wsl:
        return False, "no wsl.exe / vmmem process"
    try:
        for p in vm:
            p.cpu_percent(None)
        time.sleep(2); c = sum(p.cpu_percent(None) for p in vm) / (psutil.cpu_count() or 1)
        if vm:
            return c > 10, f"vmmem at {c:.0f} % of the machine"
    except Exception:
        pass
    c = psutil.cpu_percent(2)
    return c > 85, f"vmmem not readable; machine at {c:.0f} % cpu"


WAITWSL = os.environ.get("GATE_WAIT_WSL", "1") == "1"
while True:
    free = psutil.virtual_memory().available / 2**20
    busy, why = wsl_busy() if WAITWSL else (False, "not checked")
    if free >= mn and not busy:
        break
    if time.time() - t0 > mw * 60:
        print(f"GATE: NOT STARTED: {free:.0f} MB free (needs {mn:.0f} MB); WSL: {why}; after {mw:g} min", flush=True); sys.exit(3)
    time.sleep(20)
print(time.strftime("%H:%M:%S"), f"GATE: start with {free:.0f} MB free; WSL: {why} (waited {time.time() - t0:.0f} s): {' '.join(cmd)[:300]}", flush=True)
os.makedirs(os.path.dirname(log), exist_ok=True); t1 = time.time(); peak = 0
with open(log + ".stdout.txt", "w", encoding="utf-8") as so, open(log + ".stderr.txt", "w", encoding="utf-8") as se:
    p = subprocess.Popen([sys.executable, "-B", "-X", "utf8"] + cmd, cwd=wd, stdout=so, stderr=se)
    while p.poll() is None:
        try:
            pr = psutil.Process(p.pid); m = pr.memory_info().rss + sum(c.memory_info().rss for c in pr.children(recursive=True)); peak = max(peak, m)
        except Exception:
            pass
        time.sleep(2)
info = dict(cmd=cmd, pid=p.pid, wsl_state_at_start=why, exit=p.returncode, seconds=round(time.time() - t1, 1), free_MB_before=round(free), peak_working_set_MB=round(peak / 2**20), started=time.strftime("%Y-%m-%d %H:%M:%S", time.localtime(t1)))
json.dump(info, open(log + ".gate.json", "w"), indent=1)
print(time.strftime("%H:%M:%S"), f"GATE: exit {p.returncode} after {info['seconds']} s; peak {info['peak_working_set_MB']} MB", flush=True)
sys.exit(p.returncode)
