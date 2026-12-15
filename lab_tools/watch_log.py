"""Follow the GUI's counts log; every 10 s print a 10-s average, only when something moved > 8 %."""
import os, sys, time

path = r"C:\Users\ReschLab\photon-counter\logs\%s_counts.csv" % time.strftime("%Y-%m-%d")
f = open(path); f.seek(0, os.SEEK_END); buf, last, t_emit = [], None, time.time()
while True:
    line = f.readline()
    if line:
        p = line.strip().split(",")
        try:
            if p[2] == p[3]:
                continue                                                # A = B while the boxes were being changed
            buf.append([float(p[i]) for i in (4, 5, 6, 8, 9)])        # A/s, B/s, C/s, C/B %, C/A %
        except (ValueError, IndexError):
            pass
        continue
    time.sleep(0.3)
    if time.time() - t_emit < 10 or not buf:
        continue
    t_emit = time.time(); n = len(buf); m = [sum(r[i] if r[i] == r[i] else 0.0 for r in buf) / n for i in range(5)]; buf = []  # nan -> 0
    if last and abs(m[2] - last[2]) <= max(0.15 * last[2], 500):     # report on coincidence changes only
        continue
    last = m
    print(f"{time.strftime('%H:%M:%S')}  C/idler {m[3]:.2f} %  signal {m[0] / 1e3:.0f} k  idler {m[1] / 1e3:.0f} k"
          f"  C {m[2] / 1e3:.1f} k  C/signal {m[4]:.2f} %", flush=True)
