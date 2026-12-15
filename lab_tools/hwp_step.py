"""Step the pump HWP and read idler/signal/C from the GUI log (A=7 signal, B=1 idler). Usage: hwp_step.py <delta> [n]"""
import sys, time
sys.path.insert(0, r"C:\Users\ReschLab\Single-Photon-Imaging")
import xps_waveplate as xw
LOG = r"C:\Users\ReschLab\photon-counter\logs\%s_counts.csv" % time.strftime("%Y-%m-%d")

def rates(wait=2.5):
    time.sleep(wait); rows = open(LOG).read().strip().splitlines()[-4:]
    v = [[float(x) for x in r.split(",")[4:7]] for r in rows]
    return [sum(c) / len(c) for c in zip(*v)]

delta = float(sys.argv[1]); n = int(sys.argv[2]) if len(sys.argv) > 2 else 1
wp = xw.Waveplate(); p = wp.position()
s, b, c = rates(0); print(f"{p:8.2f} deg  idler {b/1e3:6.0f} k  signal {s/1e3:6.0f} k  C {c/1e3:5.1f} k", flush=True)
for _ in range(n):
    p = wp.move_to(p + delta); s, b, c = rates()
    print(f"{p:8.2f} deg  idler {b/1e3:6.0f} k  signal {s/1e3:6.0f} k  C {c/1e3:5.1f} k", flush=True)
    if b > 1.1e6:
        break
wp.close()
