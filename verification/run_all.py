"""Run every verification script; logs in logs/, summary in logs/SUMMARY.txt; nonzero exit on failure."""
import os, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
SCRIPTS = ["check_level11.py", "check_quaternion.py", "check_fluctuations.py"]
os.makedirs(os.path.join(HERE, "logs"), exist_ok=True)
bad, summary = 0, []
for s in SCRIPTS:
    t = time.time()
    r = subprocess.run([sys.executable, s], cwd=HERE, capture_output=True, text=True)
    out = r.stdout + r.stderr
    open(os.path.join(HERE, "logs", s.replace(".py", ".log")), "w").write(out)
    last = [l for l in out.splitlines() if l.startswith("--")]
    line = f"{s:24s} {last[-1] if last else 'CRASHED'}  ({time.time() - t:.1f} s)"
    print(line, flush=True); summary.append(line)
    bad += r.returncode != 0
open(os.path.join(HERE, "logs", "SUMMARY.txt"), "w").write("\n".join(summary) + "\n")
sys.exit(1 if bad else 0)
