"""Free vs camera-locked fringe phase: python cam_compare.py FREE.npz LOCKED.npz  -> ..._compare.png"""
import os, sys
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.signal import welch

FREE, LOCK = sys.argv[1], sys.argv[2]
OUT = os.path.splitext(LOCK)[0] + "_compare.png"
COL = {"free": "#1f77b4", "locked": "#d62728"}


def load(p):
    d = np.load(p); t, ph = d["t"], np.unwrap(d["phase"]); dt = np.median(np.diff(t))
    return dict(d=d, t=t, ph=ph - ph[0], dt=dt)


def kept(r, w):
    z = np.exp(1j * r["ph"]); n = min(max(1, int(round(w / r["dt"]))), len(z)); m = len(z) // n
    return np.median(np.abs(z[:m * n].reshape(m, n).mean(1)))


R = {"free": load(FREE), "locked": load(LOCK)}
fig = plt.figure(figsize=(14, 10)); gs = fig.add_gridspec(3, 2, hspace=0.42, wspace=0.22)
a = fig.add_subplot(gs[0, :])
for k, r in R.items():
    a.plot(r["t"] / 60, r["ph"], lw=0.5, color=COL[k], label=f"{k}: sd {r['ph'].std():.3f} rad, peak-to-peak {np.ptp(r['ph']):.2f} rad")
a.set_xlabel("time (min)"); a.set_ylabel("fringe phase (rad)"); a.grid(alpha=0.3); a.legend(fontsize=9, frameon=False)
a.set_title("Fringe phase from the camera, every frame (2 pi rad = one whole fringe)", loc="left", fontsize=11)

d = R["locked"]["d"]
if "slide" in d.files:
    a = fig.add_subplot(gs[1, :]); s = d["slide"]; S = float(d["S"])
    a.plot(s[:, 0] / 60, -S * (s[:, 1] - float(d["a_ref"])), color="0.3", lw=1)
    a.set_xlabel("time (min)"); a.set_ylabel("rad"); a.grid(alpha=0.3)
    nmov = int(np.sum(np.abs(np.diff(s[:, 1])) > 0))
    a.set_title(f"Locked run: drift the P.Pos1 slide took out ({nmov} corrections, calibration {S:.1f} rad/deg). "
                "This is what the fringes would have done without the lock.", loc="left", fontsize=10)

a = fig.add_subplot(gs[2, 0])
for k, r in R.items():
    W = np.array([x for x in [0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 60, 120, 300, 600, 1200, 1800] if x <= r["t"][-1] * 1.001])
    a.semilogx(W, [kept(r, w) for w in W], "o-", color=COL[k], label=k)
a.set_xlabel("exposure length (s)"); a.set_ylabel("fraction of fringe contrast kept"); a.grid(alpha=0.3, which="both")
a.set_title("Contrast kept vs exposure length", fontsize=11); a.legend(frameon=False)

a = fig.add_subplot(gs[2, 1])
for k, r in R.items():
    tu = np.arange(r["t"][0], r["t"][-1], r["dt"]); pu = np.interp(tu, r["t"], r["ph"])
    f, P = welch(pu - pu.mean(), fs=1 / r["dt"], nperseg=2 ** int(np.log2(len(pu) / 8)))
    a.loglog(f[1:], np.sqrt(P[1:]), color=COL[k], lw=1, label=k)
a.set_xlabel("frequency (Hz)"); a.set_ylabel("phase noise (rad / sqrt Hz)"); a.grid(alpha=0.3, which="both")
a.set_title("Phase noise spectrum", fontsize=11); a.legend(frameon=False)
fig.suptitle("HeNe fringes on the camera: free-running vs locked with P.Pos1", fontsize=13, weight="bold")
fig.savefig(OUT, dpi=100, bbox_inches="tight"); print(OUT)
for k, r in R.items():
    print(k, f"sd {r['ph'].std():.3f}, p-p {np.ptp(r['ph']):.2f}", {w: round(float(kept(r, w)), 4) for w in [1, 10, 60, 600, 1800]})
