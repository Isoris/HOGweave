"""Lane L90 helper: list (default) or stop (--stop PATTERN) python processes started by THIS lane (command line holds a script of the
lane folder or of its mirror). Never touches a process of another lane."""
import sys, os, psutil
MINE = ("L90_locus_maps_and_hogweave_more_families", "MIRROR_gfc073", "l90_locus_maps", "l14_20_stage2.py run-local --family MYG")
me = os.getpid(); stop = sys.argv[2] if len(sys.argv) > 2 and sys.argv[1] == "--stop" else None
for p in psutil.process_iter(["pid", "name", "cmdline", "memory_info", "cwd"]):
    try:
        if p.pid == me or "python" not in (p.info["name"] or "").lower() and "iqtree" not in (p.info["name"] or "").lower():
            continue
        c = " ".join(p.info["cmdline"] or []); cwd = p.info.get("cwd") or ""
        if not any(k in c or k in cwd for k in MINE):
            continue
        print(p.pid, p.info["name"], round(p.info["memory_info"].rss / 1e6), "MB |", c[-110:])
        if stop and stop in c:
            p.kill(); print("   stopped (own process)")
    except (psutil.NoSuchProcess, psutil.AccessDenied):
        pass
print("free GB", round(psutil.virtual_memory().available / 1e9, 2))
