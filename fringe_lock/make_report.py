"""PDF report from overnight.jsonl (+ findings.txt for the summary page)."""
import json, os, sys, textwrap, datetime as dt
import numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = sys.argv[1] if len(sys.argv) > 1 else os.path.join(HERE, "overnight.jsonl")
PDF = sys.argv[2] if len(sys.argv) > 2 else r"C:\Users\ReschLab\Desktop\HOI_freshstaret\data\troubleshoot\2026-12-08_overnight_report.pdf"
FIG_DIR = os.path.splitext(PDF)[0] + "_figs"; os.makedirs(FIG_DIR, exist_ok=True)
SETUP_PNG = r"C:\Users\ReschLab\Desktop\HOI_freshstaret\data\troubleshoot\2026-12-07_setup_numbered.png"
C_FREE, C_LOCK = "#1f77b4", "#d62728"
WINDOWS = [1, 3, 10, 30, 60, 180, 300, 900]
recs = [json.loads(l) for l in open(SRC) if l.strip()]
clock = lambda t: dt.datetime.fromtimestamp(t)
hrs = lambda t: (t - recs[0]["t_start"]) / 3600


def phase(v, f):
    return np.arcsin(np.clip((np.asarray(v, float) - f["c"]) / f["A"], -1, 1))


def kept(t, ph, w):
    ok = np.isfinite(ph); t, ph = t[ok], ph[ok]
    if w >= t[-1] - t[0]:                                # window as long as the segment: the whole segment
        return float(np.abs(np.mean(np.exp(1j * ph))))
    k = [np.abs(np.mean(np.exp(1j * ph[(t >= a) & (t < a + w)]))) for a in np.arange(t[0], t[-1] - w + 1e-9, w)
         if ((t >= a) & (t < a + w)).sum() > 2]
    return float(np.mean(k)) if k else np.nan


def det_sigma(v, f):
    """phase-equivalent white (reading-to-reading) noise: sd of successive differences / sqrt 2 / A"""
    v = np.asarray(v, float); d = np.diff(v[np.isfinite(v)])
    return float(np.std(d) / np.sqrt(2) / f["A"])


def running_mean(t, y, w):
    c = np.cumsum(np.r_[0, y]); out = np.empty_like(y)
    lo = np.searchsorted(t, t - w / 2); hi = np.searchsorted(t, t + w / 2, side="right")
    out[:] = (c[hi] - c[lo]) / np.maximum(hi - lo, 1); return out


def seg_metrics(trace, f):
    a = np.array(trace, float); t, v = a[:, 0], a[:, 1]; ok = np.isfinite(v); t, v = t[ok], v[ok]
    ph = phase(v, f); fast = ph - running_mean(t, ph, 10)
    mins = [ph[(t >= s) & (t < s + 60)].mean() for s in np.arange(0, t[-1] - 59, 60)]
    sd = det_sigma(v, f)
    return dict(fast=float(np.sqrt(np.mean(fast ** 2))), slow=float(np.std(mins)), det=sd,
                kept={w: kept(t, ph, w) for w in WINDOWS}, at_limit=float(np.mean(np.abs(ph) > 1.45)),
                mean_ph=float(np.mean(ph)))


# ---------------------------------------------------------------- per-cycle numbers
rows = []
for r in recs:
    f = r["fit"]; row = dict(h=hrs(r["t_scan"]), L=f["L"] * 1e3, c=f["c"], A=f["A"], vis=f["A"] / max(f["c"] - r["off"], 1e-9),
                             mid=r["mid"], rms=f["rms"])
    row["free"] = seg_metrics(r["free"], f) if r.get("free") else None
    row["lock"] = seg_metrics(r["lock"], f) if r.get("lock") else None
    if r.get("peak") and r.get("dip"):                   # intensity (+ detector) noise as an equivalent phase
        hp = []
        for tag in ("peak", "dip"):
            a = np.array(r[tag], float); a = a[np.isfinite(a[:, 1])]
            hp.append(a[:, 1] - running_mean(a[:, 0], a[:, 1], 10))
        row["int_fast"] = float(np.sqrt(np.mean(np.concatenate(hp) ** 2)) / f["A"])
        row["int_slow"] = float(np.std([np.mean(np.array(r["peak"], float)[:, 1][i:i + 360]) for i in range(0, len(r["peak"]) - 359, 360)])) / f["A"]             if len(r["peak"]) >= 720 else np.nan
    rows.append(row)
H = np.array([q["h"] for q in rows])
# fringe position -> phase (slide at its reference for every scan); median period, since T ~ 22 periods from 0
L_MED = np.median([q["L"] for q in rows]) / 1e3
ph_scan = np.unwrap(np.array([2 * np.pi * q["mid"] / L_MED for q in rows]))
ph_scan -= ph_scan[0]
# phase removed by the lock: -(slide angle - reference) x calibration, unwrapped through the 2 pi resets
import re
m = re.search(r"reference (-?[\d.]+) deg", open(os.path.join(HERE, "overnight.log")).read()) if os.path.exists(os.path.join(HERE, "overnight.log")) else None
A_REF = float(m.group(1)) if m else None
lock_t, lock_ph = [], []
for r in recs:
    if r.get("corr"):
        a = np.array(r["corr"], float); ref = A_REF if A_REF is not None else a[0, 1]
        lock_t.append(hrs(r["t_lock"] + np.r_[0, a[:, 0]])); lock_ph.append(np.unwrap(np.r_[0, -r["S"] * (a[:, 1] - ref)]))

pages = []


def save(fig, name):
    fig.savefig(os.path.join(FIG_DIR, name + ".png"), dpi=110); pages.append(fig)


# ---------------------------------------------------------------- page: summary text
findings = open(os.path.join(HERE, "findings.txt")).read() if os.path.exists(os.path.join(HERE, "findings.txt")) else "(findings not written yet)"
fig = plt.figure(figsize=(8.5, 11)); fig.text(0.07, 0.95, "Overnight interferometer characterisation", fontsize=18, weight="bold")
fig.text(0.07, 0.925, f"{clock(recs[0]['t_start']):%Y-%m-%d %H:%M} to {clock(recs[-1]['t_end']):%Y-%m-%d %H:%M}, {len(recs)} cycles, "
         "HeNe fringes on the 1x-paper slit + DET10A (stage T), lock on P.Pos1", fontsize=9, color="0.3")
y = 0.89
for para in findings.strip().split("\n"):
    for line in (textwrap.wrap(para, 98) or [""]):
        if y < 0.05:                                     # continue on a new page
            pages.append(fig); fig = plt.figure(figsize=(8.5, 11)); y = 0.95
        fig.text(0.07, y, line, fontsize=9.5, family="DejaVu Sans", va="top"); y -= 0.0165
pages.append(fig)

# ---------------------------------------------------------------- page: method
fig = plt.figure(figsize=(11, 8.5))
if os.path.exists(SETUP_PNG):
    ax = fig.add_axes([0.02, 0.3, 0.6, 0.65]); ax.imshow(plt.imread(SETUP_PNG)); ax.axis("off")
txt = ("What ran, each ~36 min cycle (all unattended, only stage T and P.Pos1 moved):\n\n"
       "1. P.Pos1 back to the same reference angle, then a 1.2 mm stage-T scan across the beam (15 um steps) and a fit "
       "(sloped beam profile + sine). The fringe position in T with the slide fixed = the interferometer's own phase drift. "
       "The fit also gives visibility, period and light level.\n\n"
       "2. Noise spectra: whole scope records (2000 points, 20 MHz limit) at mid-fringe, fringe peak and off the beam, "
       "at 1 s, 0.1 s, 10 ms and 1 ms per division (15 divisions), i.e. ~0.07 Hz to ~60 kHz.\n\n"
       "3. Free run: 15 min parked at mid-fringe (steepest point), ~6 readings/s (mean of each 15 ms scope record). "
       "phase = arcsin((V - mean)/A), valid within +-pi/2.\n\n"
       "4. Lock: 15 min, P.Pos1 nudged whenever the 3 s mean phase error exceeds 0.2 rad (gain 0.6, max 0.01 deg/step). "
       "P.Pos1 was calibrated (rad/deg) by a 0.3 deg sweep every 6 cycles.\n\n"
       "'Contrast kept' for an exposure of length w = |<exp(i phase)>| over windows of length w, averaged over the run: "
       "1 = fringes fully kept, 0 = fully washed out. Raw values include the detector's own reading noise (which "
       "is not real phase); the 'detector removed' estimate divides that out.")
ax = fig.add_axes([0.63, 0.05, 0.35, 0.9]); ax.axis("off")
ax.text(0, 1, "\n".join(textwrap.fill(p, 58) if p else "" for p in txt.split("\n")), va="top", fontsize=9)
fig.suptitle("Method", x=0.05, ha="left", fontsize=15, weight="bold")
save(fig, "01_method")

# ---------------------------------------------------------------- page: example scan
r0 = next((r for r in recs if r.get("search")), recs[0])
fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
if r0.get("search"):
    ax[0].plot(r0["search"]["x"], r0["search"]["v"], "b.-", ms=3, lw=0.8)
    ax[0].axvspan(min(r0["fine"]["x"]), max(r0["fine"]["x"]), color="0.9")
ax[0].set_xlabel("stage T (mm)"); ax[0].set_ylabel("PD (mV)"); ax[0].set_title("signal search, 100 um steps (grey: fine scan)")
f = r0["fit"]; xs = np.array(r0["fine"]["x"]); xf = np.linspace(xs.min(), xs.max(), 400)
ax[1].plot(xs, r0["fine"]["v"], "k.", ms=3, label="data")
ax[1].plot(xf, np.polyval(f["bg"], xf - f["x0"]) + f["A"] * np.cos(2 * np.pi * xf / f["L"] + f["phi"]), "r", lw=1.2, label="fit")
ax[1].axvline(r0["mid"], color="0.5", ls=":", label="working point (mid-fringe)")
ax[1].set_xlabel("stage T (mm)"); ax[1].set_ylabel("PD (mV)"); ax[1].legend(frameon=False, fontsize=8)
ax[1].set_title(f"fringe scan: period {f['L'] * 1e3:.0f} um, visibility {rows[recs.index(r0)]['vis']:.2f}")
fig.suptitle("The fringe at the slit (first cycle)", x=0.05, ha="left", fontsize=13, weight="bold"); fig.tight_layout()
save(fig, "02_scan")

# ---------------------------------------------------------------- page: night timeline
fig, ax = plt.subplots(5, 1, figsize=(11, 12), sharex=True)
ax[0].plot(H, ph_scan, "ko-", ms=4)
ax[0].set_ylabel("phase (rad)"); ax[0].set_title("interferometer phase drift through the night (fringe position in the scans, slide at reference)")
for i, (t, p) in enumerate(zip(lock_t, lock_ph)):
    ax[4].step(t, p, where="post", color=C_LOCK, lw=1)
ax[4].set_ylabel("rad"); ax[4].set_title("phase the lock had to remove during each 15-min lock (slide moves x calibration)")
ax = [ax[0], ax[1], ax[2], ax[3], ax[4]]
ax[1].plot(H, [q["c"] for q in rows], "go-", ms=4); ax[1].set_ylabel("mean light at slit (mV)"); ax[1].set_title("light level")
ax[2].plot(H, [q["vis"] for q in rows], "mo-", ms=4); ax[2].set_ylabel("visibility"); ax[2].set_title("fringe visibility")
ax[3].plot(H, [q["L"] for q in rows], "co-", ms=4); ax[3].set_ylabel("period (um)"); ax[3].set_title("fringe period (beam angle)")
ax[4].set_xlabel(f"hours after {clock(recs[0]['t_start']):%H:%M}")
for a in ax:
    a.grid(alpha=0.3)
fig.tight_layout(); save(fig, "03_timeline")

# ---------------------------------------------------------------- page: free vs lock per cycle
fig, ax = plt.subplots(3, 1, figsize=(11, 9), sharex=True)
for key, c in (("free", C_FREE), ("lock", C_LOCK)):
    hh = [q["h"] for q in rows if q[key]]; m = [q[key] for q in rows if q[key]]
    if not m:
        continue
    ax[0].plot(hh, [x["fast"] for x in m], "o-", color=c, ms=4, label=f"{key}: fast (<10 s)")
    ax[0].plot(hh, [x["det"] for x in m], "x:", color=c, ms=5, label=f"{key}: reading-to-reading noise")
    ax[1].plot(hh, [x["slow"] for x in m], "o-", color=c, ms=4, label=f"{key}: slow (sd of 1-min means)")
    for w, ls in ((10, "-"), (60, "--"), (900, ":")):
        ax[2].plot(hh, [x["kept"][w] for x in m], "o" + ls, color=c, ms=3, label=f"{key}: {w if w < 60 else w // 60}{' s' if w < 60 else ' min'}")
ii = [q for q in rows if "int_fast" in q]
if ii:
    ax[0].plot([q["h"] for q in ii], [q["int_fast"] for q in ii], "s-", color="0.4", ms=4, label="same readings at peak/dip (intensity + detector)")
ax[0].set_ylabel("rad"); ax[0].set_title("fast (<10 s) fluctuation at mid-fringe vs the intensity-only reference at peak/dip vs reading noise"); ax[0].legend(frameon=False, fontsize=8, ncol=2)
ax[1].set_ylabel("rad"); ax[1].set_title("slow phase wander"); ax[1].legend(frameon=False, fontsize=8)
ax[2].set_ylabel("contrast kept"); ax[2].set_title("contrast kept in an exposure of 10 s / 1 min / 15 min (raw)"); ax[2].legend(frameon=False, fontsize=8, ncol=2)
ax[2].set_xlabel(f"hours after {clock(recs[0]['t_start']):%H:%M}")
for a in ax:
    a.grid(alpha=0.3)
fig.tight_layout(); save(fig, "04_cycles")

# ---------------------------------------------------------------- page: contrast kept vs exposure length
fig, ax = plt.subplots(1, 2, figsize=(11, 4.8))
for key, c in (("free", C_FREE), ("lock", C_LOCK)):
    m = [q[key] for q in rows if q[key]]
    if not m:
        continue
    K = np.array([[x["kept"][w] for w in WINDOWS] for x in m]); D = np.array([x["det"] for x in m])
    Kc = K / np.exp(-D[:, None] ** 2 / 2)
    for a, KK, ttl in ((ax[0], K, "raw (includes detector noise)"), (ax[1], np.minimum(Kc, 1), "detector reading noise divided out")):
        med = np.nanmedian(KK, 0); a.fill_between(WINDOWS, np.nanmin(KK, 0), np.nanmax(KK, 0), color=c, alpha=0.15)
        a.plot(WINDOWS, med, "o-", color=c, label=f"{key} (median, band = min..max over {len(m)} cycles)"); a.set_title(ttl)
for a in ax:
    a.set_xscale("log"); a.set_xlabel("exposure length (s)"); a.set_ylabel("fringe contrast kept"); a.grid(alpha=0.3, which="both")
    a.legend(frameon=False, fontsize=8); a.set_ylim(top=1.01)
fig.suptitle("How long can an exposure be before phase noise washes the fringes out?", x=0.05, ha="left", fontsize=13, weight="bold")
fig.tight_layout(); save(fig, "05_kept_vs_exposure")

# ---------------------------------------------------------------- page: example traces
ok = [i for i, q in enumerate(rows) if q["free"] and q["lock"]]
if ok:
    best = min(ok, key=lambda i: rows[i]["free"]["slow"]); worst = max(ok, key=lambda i: rows[i]["free"]["slow"])
    fig, ax = plt.subplots(2, 1, figsize=(11, 8))
    for a, i, ttl in ((ax[0], best, "quietest cycle"), (ax[1], worst, "noisiest cycle")):
        r = recs[i]; f = r["fit"]
        for key, c, off in (("free", C_FREE, 0), ("lock", C_LOCK, FREE := (r["t_lock"] - r["t_free"]))):
            d = np.array(r[key], float); ph = phase(d[:, 1], f)
            a.plot((d[:, 0] + off) / 60, ph, color=c, lw=0.4, alpha=0.5)
            a.plot((d[:, 0] + off) / 60, running_mean(d[:, 0], np.nan_to_num(ph), 10), color=c, lw=1.5, label=f"{key} (10 s mean bold)")
        a.axhline(1.5708, color="0.6", ls=":"); a.axhline(-1.5708, color="0.6", ls=":")
        a.set_title(f"{ttl}: {clock(r['t_free']):%H:%M}"); a.set_ylabel("phase (rad)"); a.legend(frameon=False, fontsize=8); a.grid(alpha=0.3)
    ax[1].set_xlabel("minutes from the start of the free run (dotted: +-pi/2, the measurable range)")
    fig.tight_layout(); save(fig, "06_traces")

# ---------------------------------------------------------------- page: spectra
def logbin(F, P, nb=40):
    e = np.logspace(np.log10(F[0]), np.log10(F[-1]), nb + 1); fc, pc, pe = [], [], []
    for a, b in zip(e[:-1], e[1:]):
        k = (F >= a) & (F < b)
        if k.sum():
            fc.append(np.sqrt(a * b)); pc.append(P[..., k].mean(-1)); pe.append(k.sum())
    return np.array(fc), np.array(pc).T, np.array(pe)


TBS = [("1.0", "1 s/div"), ("0.1", "100 ms/div"), ("0.01", "10 ms/div"), ("0.001", "1 ms/div")]
fig, ax = plt.subplots(2, 4, figsize=(15, 7.5))
cols = dict(mid="#d62728", peak="#2ca02c", off="0.4")
A_med = np.median([r["fit"]["A"] for r in recs])
for j, (tb, name) in enumerate(TBS):
    for tag in ("mid", "peak", "off"):
        P = np.array([r["spectra"][tag][tb]["psd"] for r in recs if tag in r.get("spectra", {})])
        if not len(P):
            continue
        F = np.array(next(r["spectra"][tag][tb]["f"] for r in recs if tag in r.get("spectra", {})))
        fc, pc, _ = logbin(F, P)
        ax[0, j].loglog(fc, np.sqrt(np.median(pc, 0)), "o-", ms=2.5, lw=1, color=cols[tag], label=f"{tag} ({len(P)})")
    ax[0, j].set_title(name); ax[0, j].grid(alpha=0.3, which="both")
    Pm = np.array([r["spectra"]["mid"][tb]["psd"] for r in recs if "peak" in r.get("spectra", {})])
    Pp = np.array([r["spectra"]["peak"][tb]["psd"] for r in recs if "peak" in r.get("spectra", {})])
    F = np.array(recs[0]["spectra"]["mid"][tb]["f"])
    fc, pm, _ = logbin(F, Pm); _, pp, _ = logbin(F, Pp)
    d = (pm - pp) / A_med ** 2                                   # per-cycle excess, rad^2/Hz
    mu = d.mean(0); se = d.std(0) / np.sqrt(max(len(d), 1)) if len(d) > 1 else np.abs(mu)
    ax[1, j].errorbar(fc, mu * fc, yerr=se * fc, fmt="o", ms=3, color="k", lw=0.8)
    ax[1, j].axhline(0, color="r", lw=0.6); ax[1, j].set_xscale("log"); ax[1, j].grid(alpha=0.3, which="both")
    ax[1, j].set_xlabel("frequency (Hz)")
ax[0, 0].set_ylabel("PD noise (mV/sqrt Hz)"); ax[0, 0].legend(frameon=False, fontsize=8)
ax[1, 0].set_ylabel("phase noise excess at mid-fringe\nf x (S_mid - S_peak)/A^2 (rad^2 per e-fold)")
fig.suptitle("Noise spectra of the PD signal. Each scope timebase is shown separately: in sample mode the scope's broadband noise "
             "aliases down, so the flat floor differs per timebase.\nTop: mid-fringe (phase-sensitive) vs peak (intensity only) vs off-beam (detector). "
             "Bottom: excess at mid-fringe over the peak in phase units, mean +- s.e. over cycles; 0 = no phase noise detectable.",
             x=0.02, ha="left", fontsize=9.5)
fig.tight_layout(rect=(0, 0, 1, 0.92)); save(fig, "07_spectra")

with PdfPages(PDF) as pdf:
    for fg in pages:
        pdf.savefig(fg)
print(PDF)
# numbers for the summary
for key in ("free", "lock"):
    m = [q[key] for q in rows if q[key]]
    if m:
        print(key, "fast", np.round(np.median([x["fast"] for x in m]), 3), "det", np.round(np.median([x["det"] for x in m]), 3),
              "slow", np.round(np.median([x["slow"] for x in m]), 3),
              "kept", {w: round(float(np.median([x["kept"][w] for x in m])), 3) for w in WINDOWS})
print("int_fast", np.round([q.get("int_fast", np.nan) for q in rows], 3).tolist())
print("scan phase drift (rad):", np.round(ph_scan, 2).tolist())
print("vis", np.round([q["vis"] for q in rows], 2).tolist(), "c", np.round([q["c"] for q in rows], 2).tolist(), "L", np.round([q["L"] for q in rows]).tolist())
