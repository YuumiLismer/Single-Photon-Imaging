"""Light on vs light off: is the PD flicker electronic? One figure from overnight.jsonl."""
import json, os, sys
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "overnight.jsonl")
OUT = r"C:\Users\ReschLab\Desktop\HOI_freshstaret\data\troubleshoot\2026-12-08_noise_light_on_vs_off.png"
R = [json.loads(l) for l in open(SRC) if l.strip()]
COL = {"mid": "#d62728", "peak": "#2ca02c", "off": "0.35"}
LBL = {"mid": "light on, mid-fringe", "peak": "light on, fringe peak", "off": "light OFF (beam off the PD)"}
TBS = ["1.0", "0.1", "0.01", "0.001"]

fig = plt.figure(figsize=(14, 10))
gs = fig.add_gridspec(3, 3, height_ratios=[1.25, 1, 1], hspace=0.45, wspace=0.28)

# A: raw 15 s scope records, same scale, one cycle with all three
r = next(x for x in R if x["offrec"])
A = r["fit"]["A"]
ax = fig.add_subplot(gs[0, :])
for i, k in enumerate(["mid", "peak", "off"]):
    s = r["spectra"][k]["1.0"]; v = np.array(s["raw"]); t = np.arange(len(v)) * s["dt"] * 2
    ax.plot(t, v - v.mean() - 1.8 * i, color=COL[k], lw=0.7)
    ax.text(16.3, -1.8 * i, f"{LBL[k]}\nsd {v.std():.2f} mV", color=COL[k], va="center", fontsize=9)
ax.axhspan(-A, A, color="#d62728", alpha=0.12)
ax.text(16.3, 0.62, f"shaded: full fringe swing +-{A:.2f} mV", color="#d62728", fontsize=8.5)
ax.set_xlim(0, 21.5); ax.set_ylim(-4.6, 1.0); ax.set_yticks([]); ax.set_xlabel("time (s)")
ax.set_title("A. Raw scope records (mean removed, traces offset). The flicker is just as big with NO light on the photodiode.",
             loc="left", fontsize=11)

# B: per-sample sd at each timebase, light on vs off
ax = fig.add_subplot(gs[1, 0])
for j, k in enumerate(["mid", "peak", "off"]):
    sds = np.array([[x["spectra"][k][tb]["sd"] for tb in TBS] for x in R if k in x["spectra"]])
    xs = np.arange(4) + (j - 1) * 0.22
    ax.scatter(np.repeat(xs[None], len(sds), 0).ravel(), sds.ravel(), s=8, color=COL[k], alpha=0.35)
    ax.plot(xs, np.median(sds, 0), "_", ms=18, mew=2.5, color=COL[k], label=LBL[k])
ax.set_xticks(range(4)); ax.set_xticklabels(["1 s/div\n(15 s)", "0.1 s/div\n(1.5 s)", "10 ms/div\n(0.15 s)", "1 ms/div\n(15 ms)"], fontsize=8)
ax.set_ylabel("sample-to-sample noise (mV)"); ax.set_ylim(0)
ax.set_title("B. Sample noise per scope record,\nall cycles (bar = median)", loc="left", fontsize=10)
ax.legend(fontsize=7.5, frameon=False, loc="lower left")

# C: histograms of raw samples
ax = fig.add_subplot(gs[1, 1])
bins = np.linspace(-1.2, 1.2, 16)
for k in ["mid", "peak", "off"]:
    v = np.concatenate([np.array(x["spectra"][k]["1.0"]["raw"]) - np.mean(x["spectra"][k]["1.0"]["raw"]) for x in R if k in x["spectra"]])
    ax.hist(v, bins, histtype="step", density=True, color=COL[k], lw=1.6, label=f"{k}: sd {v.std():.2f} mV")
ax.set_xlabel("sample - record mean (mV)"); ax.set_yticks([])
ax.set_title("C. Distribution of raw samples\n(all 1 s/div records pooled)", loc="left", fontsize=10)
ax.legend(fontsize=7.5, frameon=False)

# D: noise spectra at 1 ms/div (fast end): on = off
ax = fig.add_subplot(gs[1, 2])
for k in ["mid", "peak", "off"]:
    P = np.array([x["spectra"][k]["0.001"]["psd"] for x in R if k in x["spectra"]]); f = np.array(R[0]["spectra"][k]["0.001"]["f"])
    ax.loglog(f[1:], np.sqrt(np.median(P, 0))[1:], color=COL[k], lw=1.2, label=k)
ax.set_xlabel("frequency (Hz)"); ax.set_ylabel("mV/sqrt(Hz)")
ax.set_title("D. Noise spectrum, 100 Hz - 60 kHz\n(median over cycles)", loc="left", fontsize=10)
ax.legend(fontsize=7.5, frameon=False)

# E: averaging test on the ~6/s readings: electronic noise averages away, real light changes do not
ax = fig.add_subplot(gs[2, :2])
def block_sd(rec, ns):
    v = np.array(rec, float)[:, 1]; v = v[np.isfinite(v)]
    return [np.std([v[i:i + n].mean() for i in range(0, len(v) - n + 1, n)]) if len(v) >= 4 * n else np.nan for n in ns]
ns = np.unique(np.round(np.logspace(0, np.log10(90), 14)).astype(int))
dts = {k: np.median([np.median(np.diff(np.array(x[k])[:, 0])) for x in R if x.get(k)]) for k in ("peak", "dip", "offrec")}
curves = {k: np.array([block_sd(x[k], ns) for x in R if x.get(k)]) for k in ("peak", "dip", "offrec")}
sty = {"peak": ("#2ca02c", "light on, fringe peak"), "dip": ("#1f77b4", "light on, fringe dip"), "offrec": ("0.35", "light OFF")}
for k, (c, lab) in sty.items():
    med = np.nanmedian(curves[k], 0); ax.loglog(ns * dts[k], med, "o-", color=c, ms=4, label=lab)
off0 = np.nanmedian(curves["offrec"], 0)[0]
ax.loglog(ns * dts["offrec"], off0 / np.sqrt(ns), "k:", lw=1, label="pure electronic noise: falls as 1/sqrt(N)")
ax.set_xlabel("averaging time (s)"); ax.set_ylabel("sd of averaged readings (mV)")
ax.set_title("E. Readings (each = mean of a 15 ms record), averaged longer. Light OFF: tiny and falls as 1/sqrt(N) = electronic.\n"
             "Light ON: ~8x bigger and barely averages down = real, slow light-level wander (~6% of the signal), about equal at peak and dip.",
             loc="left", fontsize=10)
ax.legend(fontsize=8, frameon=False)

# F: verdict text
ax = fig.add_subplot(gs[2, 2]); ax.axis("off")
sd_on = np.median([x["spectra"]["mid"]["0.001"]["sd"] for x in R]); sd_off = np.median([x["spectra"]["off"]["0.001"]["sd"] for x in R if "off" in x["spectra"]])
pk, of = np.nanmedian(curves["peak"], 0)[0], np.nanmedian(curves["offrec"], 0)[0]
txt = (f"WHAT THIS SHOWS\n\n"
       f"1. The flicker you see on the scope\n   (us - ms, {sd_on:.2f} vs {sd_off:.2f} mV per sample)\n"
       f"   is the same with light on and off\n   -> ELECTRONIC. It averages away (A-D).\n\n"
       f"2. After averaging, a slower real\n   light-level wander remains ({pk:.3f} vs\n"
       f"   {of:.3f} mV off, ~6% of the light), over\n   ~0.1 s to minutes (E). It is about the\n"
       f"   same at fringe peak and dip, so it is\n   brightness, not fringe motion.\n\n"
       f"Data: {len(R)} cycles, night of 7-8 Dec, 1x slit.\n'Off' = stage T moved off the beam.")
ax.text(0, 1, txt, va="top", fontsize=9.5, family="DejaVu Sans")

fig.suptitle("Is the photodiode flicker real light or electronics?  Light ON vs light OFF, same detector and scope settings",
             fontsize=13, weight="bold", y=0.985)
fig.savefig(OUT, dpi=110, bbox_inches="tight"); print(OUT)
for k in curves: print(k, dts[k], np.round(np.nanmedian(curves[k], 0), 4))
