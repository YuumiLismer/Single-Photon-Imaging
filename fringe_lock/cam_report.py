"""Figures from a fringe_cam.py run: does the fringe jitter wash out a long exposure?  python cam_report.py RUN.npz"""
import os, sys
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.ndimage import uniform_filter
from scipy.signal import welch
from matplotlib.backends.backend_pdf import PdfPages

SRC = sys.argv[1]; BASE = os.path.splitext(SRC)[0]
d = np.load(SRC); t, ph, vis, tot = d["t"], np.unwrap(d["phase"]), d["vis"], d["total"]
fy, fx, dark, fps, exp = float(d["fy"]), float(d["fx"]), float(d["dark"]), float(d["fps"]), float(d["exp_real"])
per = 1 / np.hypot(fy, fx); dur = t[-1]
dt = np.median(np.diff(t))
pages = []


def tlabel(s):
    return f"{s * 1e3:.1f} ms" if s < 0.1 else f"{s:.3g} s" if s < 60 else f"{s / 60:.3g} min"


def fold(img, nb=32):
    """fringe profile over one period: image / local mean (box = 2 periods), binned by fringe coordinate"""
    im = img.astype(float) - dark; env = uniform_filter(im, int(2 * per))
    y, x = np.mgrid[:im.shape[0], :im.shape[1]]; u = (fy * y + fx * x) % 1
    m = env > 0.3 * env.max(); r = im[m] / env[m]
    b = np.minimum((u[m] * nb).astype(int), nb - 1)
    prof = np.bincount(b, r, nb) / np.maximum(np.bincount(b, None, nb), 1)
    return (np.arange(nb) + 0.5) / nb, prof


def fold_vis(img):
    u, p = fold(img); c = np.mean(p * np.exp(-2j * np.pi * u)); return 2 * np.abs(c) / np.mean(p)


def kept(w):
    z = np.exp(1j * ph); n = min(max(1, int(round(w / dt))), len(z)); m = len(z) // n
    if m < 1:
        return np.nan, np.nan, np.nan
    k = np.abs(z[:m * n].reshape(m, n).mean(1)); return np.median(k), k.min(), np.percentile(k, 90)


# ---------------------------------------------------------------- 1. images: single frame vs long sums
raw, sums, sum_t = d["raw"], d["sums"], d["sum_t"]
npix = raw[0].size; per_frame = np.mean(tot) + dark * npix                    # raw counts per frame (tot is dark-subtracted)
sums = np.array([S / (S.sum() / per_frame) for S in sums])                   # each sum -> average frame, same dark offset
imgs = [("single frame (first of the run)\n" + tlabel(exp / 1e3) + " exposure", raw[0])] + [(f"sum of all frames\nover {tlabel(s)}", S) for s, S in zip(sum_t, sums)]
imgs = imgs[:1] + imgs[2:] if len(imgs) > 6 else imgs                        # drop 0.1 s to keep 6 panels
fig = plt.figure(figsize=(15, 8.2))
gs = fig.add_gridspec(2, len(imgs), height_ratios=[1.15, 1], hspace=0.35)
v1 = fold_vis(raw[0])
for i, (lab, im) in enumerate(imgs):
    a = fig.add_subplot(gs[0, i]); a.imshow(im, cmap="gray"); a.set_xticks([]); a.set_yticks([])
    a.set_title(f"{lab}\nvisibility {fold_vis(im):.3f}", fontsize=9)
a = fig.add_subplot(gs[1, :])
cols = plt.cm.viridis(np.linspace(0, 0.9, len(imgs)))
for (lab, im), c in zip(imgs, cols):
    u, p = fold(im); a.plot(np.r_[u, u + 1], np.r_[p, p], "-", color=c, lw=2, label=lab.replace("\n", " ") + f" (vis {fold_vis(im):.3f})")
a.set_xlabel("position across the fringes (periods)"); a.set_ylabel("brightness / local mean")
a.set_title("Fringe profile, folded over one period. If jitter washed the fringes out, the long sums would be flatter than the single frame.", fontsize=10)
a.legend(fontsize=8, frameon=False, ncol=2)
fig.suptitle(f"HeNe fringes on the camera: one {tlabel(exp / 1e3)} frame vs the sum of every frame for up to {tlabel(dur)}", fontsize=13, weight="bold")
fig.savefig(BASE + "_1_images.png", dpi=100, bbox_inches="tight"); pages.append(fig)

# ---------------------------------------------------------------- 2. phase vs time at three zooms + brightness
fig, ax = plt.subplots(5, 1, figsize=(13, 13.5))
p0 = ph - ph[0]
ax[0].plot(t / 60, p0, lw=0.5, color="#d62728"); ax[0].set_xlabel("time (min)")
ax[0].set_title(f"Fringe phase, every frame ({len(t)} frames at {len(t) / dur:.0f} fps), whole run: sd {p0.std():.3f} rad", loc="left", fontsize=10)
i0 = np.searchsorted(t, dur / 2); j = np.searchsorted(t, t[i0] + 60)
ax[1].plot(t[i0:j] - t[i0], p0[i0:j], lw=0.6, color="#d62728"); ax[1].set_xlabel("time (s)")
ax[1].set_title("one minute", loc="left", fontsize=10)
gi = np.nonzero(np.diff(t) > 2 * dt)[0]                                 # one gap-free camera read (~1 s) near the middle
k = np.searchsorted(gi, i0); i0, j = (gi[k] + 1, gi[k + 1] + 1) if k + 1 < len(gi) else (i0, np.searchsorted(t, t[i0] + 1.0))
ax[2].plot((t[i0:j] - t[i0]) * 1e3, p0[i0:j], ".-", ms=3, lw=0.6, color="#d62728"); ax[2].set_xlabel("time (ms)")
ff = np.diff(ph).std() / np.sqrt(2)
ax[2].set_title(f"one camera read (~1 s), frame by frame: frame-to-frame jitter {ff:.4f} rad", loc="left", fontsize=10)
for a in ax[:3]:
    a.set_ylabel("phase (rad)"); a.grid(alpha=0.3)
lo, hi = ax[0].get_ylim(); pad = max(0, (2 * np.pi * 0.25 - (hi - lo)) / 2)
b = 100 * (tot / tot.mean() - 1)
ax[3].plot(t / 60, b, lw=0.5, color="0.4"); ax[3].set_xlabel("time (min)"); ax[3].set_ylabel("brightness change (%)"); ax[3].grid(alpha=0.3)
r = np.corrcoef(b, p0)[0, 1]
ax[3].set_title(f"total brightness: sd {b.std():.2f} %. Correlation with the phase: {r:+.2f} (brightness changes are not fringe motion)", loc="left", fontsize=10)
nb = max(1, int(round(1 / dt))); vb = vis[:len(vis) // nb * nb].reshape(-1, nb).mean(1)
ax[4].plot(t[:len(vb) * nb:nb] / 60, vb, lw=0.8, color="#9467bd"); ax[4].set_xlabel("time (min)"); ax[4].set_ylabel("visibility"); ax[4].grid(alpha=0.3)
bb = tot[:len(vb) * nb].reshape(-1, nb).mean(1); rv = np.corrcoef(bb, vb)[0, 1]
ax[4].set_title(f"single-frame fringe visibility (1 s means): {vb.min():.3f} to {vb.max():.3f}; correlation with brightness {rv:+.2f} "
                "(one beam's power/pointing changing the overlap)", loc="left", fontsize=10)
fig.suptitle("How much do the fringes move?  (2 pi rad = one whole fringe)", fontsize=13, weight="bold")
fig.tight_layout(); fig.savefig(BASE + "_2_phase.png", dpi=100); pages.append(fig)

# ---------------------------------------------------------------- 3. contrast kept vs exposure + spectrum
fig, ax = plt.subplots(1, 2, figsize=(14, 5.5))
W = np.unique(np.r_[dt * np.array([1, 2, 5, 10, 20, 50]), [0.5, 1, 2, 5, 10, 30, 60, 120, 300, 600, 900, 1800]])
W = W[W <= dur * 1.001]
K = np.array([kept(w) for w in W])
ax[0].semilogx(W, K[:, 0], "o-", color="#d62728", label="from the per-frame phase (median over all windows)")
ax[0].fill_between(W, K[:, 1], K[:, 2], color="#d62728", alpha=0.15, label="worst window .. 90th percentile")
vf = np.median(vis)
_h, _w = raw[0].shape; _y, _x = np.mgrid[:_h, :_w]; _win = np.outer(np.hanning(_h), np.hanning(_w))
_k = _win * np.exp(-2j * np.pi * (fy * _y + fx * _x))


def demod_vis(img):                                    # same estimator as the per-frame visibility
    im = img - dark; return 2 * np.abs((im * _k).sum()) / (im * _win).sum()


sv = [(s, demod_vis(S) / np.mean(vis[t <= s])) for s, S in zip(sum_t, sums)]
ax[0].semilogx([s for s, _ in sv], [v for _, v in sv], "ks", ms=7, label="from the summed images: visibility(sum) / mean single-frame visibility")
ax[0].set_ylim(min(0.8, np.nanmin(K[:, 1]) - 0.02), 1.005); ax[0].axhline(1, color="0.6", lw=0.8)
ax[0].set_xlabel("exposure length (s)"); ax[0].set_ylabel("fraction of fringe contrast kept")
ax[0].set_title("Contrast kept vs exposure length (1 = no wash-out)", fontsize=11); ax[0].legend(fontsize=8, frameon=False, loc="lower left")
ax[0].grid(alpha=0.3, which="both")
tu = np.arange(t[0], t[-1], dt); pu = np.interp(tu, t, ph)                     # uniform grid (chunk gaps interpolated)
f, P = welch(pu - pu.mean(), fs=1 / dt, nperseg=min(len(pu), 2 ** int(np.log2(len(pu) / 4))))
ax[1].loglog(f[1:], np.sqrt(P[1:]), color="#d62728", lw=1)
ax[1].set_xlabel("frequency (Hz)"); ax[1].set_ylabel("phase noise (rad / sqrt Hz)"); ax[1].grid(alpha=0.3, which="both")
ax[1].set_title("Phase noise spectrum (camera: no photodiode or scope in the chain)", fontsize=11)
fig.tight_layout(); fig.savefig(BASE + "_3_contrast.png", dpi=100); pages.append(fig)

with PdfPages(BASE + "_report.pdf") as pdf:
    for fg in pages:
        pdf.savefig(fg)
print(BASE + "_report.pdf")
print(f"frames {len(t)}, {dur / 60:.1f} min, fps {len(t) / dur:.0f}, exposure {exp:.2f} ms, period {per:.1f} px")
print(f"vis-brightness corr {rv:+.2f}; phase sd {p0.std():.3f}, p-p {np.ptp(p0):.3f}, frame-to-frame {ff:.4f}; brightness sd {b.std():.2f} %, corr {r:+.2f}")
print("kept:", {tlabel(w): round(float(k), 4) for w, k in zip(W, K[:, 0])})
print("sum/single vis:", [(tlabel(s), round(float(v), 4)) for s, v in sv], "single frame vis", round(v1, 3), "median frame demod vis", round(float(vf), 3))
