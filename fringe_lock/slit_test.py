"""Slit-width test: does more light through the slit (wider slit) shrink the fast phase fluctuations?
If they are detector noise they shrink with more light; if they are real phase they stay the same (in rad).

usage: slit_test.py <label, e.g. 1x> [free_min=10] [lock_min=10]
One run per slit width; each appends a row to slit_test_summary.csv and redraws slit_test_summary.png.

 1. scope autorange + wide stage-T scan to find the beam, fine scan + sinusoid fit around the brightest part
    -> fringe visibility  V = A / (c - off), with `off` = reading with the slit off the beam
 2. 60 s at fringe peak and dip (phase-insensitive: intensity + detector noise) -> equivalent phase floor
 3. FREE at mid-fringe, nothing moves -> phase(t) = arcsin((v - c) / A)
 4. calibrate P.Pos1, then LOCK at mid-fringe with P.Pos1
Metrics (free and locked): fast = rms of phase minus its 10 s running mean (the quick fluctuations),
slow = rms of 1-min means, contrast kept = |<exp(i phase)>| over 10 s, 1 min and the whole segment."""
import csv, json, os, sys, time
import numpy as np, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, r"C:\Users\ReschLab\Single-Photon-Imaging")
from xps_waveplate import XPS
from scope import Scope
from fringe_fit import scan, fit, mid_point

LABEL = sys.argv[1]
FREE_MIN = float(sys.argv[2]) if len(sys.argv) > 2 else 5
LOCK_MIN = float(sys.argv[3]) if len(sys.argv) > 3 else 5
T_LO, T_HI, T_OFF = 8.0, 17.3, 17.0              # stage-T travel used; beam spans ~8.5-14.5 (Dec 7 scan), T_OFF off the beam
SLIDE, AVG_S, TOL, GAIN, MAXSTEP, RANGE, BL = "P.Pos1", 3.0, 0.2, 0.6, 0.01, 1.5, 0.05
SCALES = [0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0]
DIR = r"C:\Users\ReschLab\Desktop\HOI_freshstaret\data\troubleshoot"
OUT = os.path.join(DIR, time.strftime("%Y-%m-%d_%H%M_slit_test_") + LABEL)
SUMMARY = os.path.join(DIR, "slit_test_summary")
log = lambda s: print(time.strftime("%H:%M:%S ") + s, flush=True)

x = XPS(); x.query("PositionerSGammaParametersSet(T.Pos,0.5,2,0.005,0.05)")
pos = lambda p: float(x.query(f"GroupPositionCurrentGet({p},double *)")[0])
meta = dict(label=LABEL)


def scope_for(vmax_mv):
    """smallest scale that keeps vmax under 6 of the 8 divisions above zero (position -3)"""
    s = next((s for s in SCALES if vmax_mv < 6 * s * 1e3), SCALES[-1])
    return Scope(s, 4), s


def goto_T(p):
    x.query(f"GroupMoveAbsolute(T.Pos,{p - 0.05:.4f})"); x.query(f"GroupMoveAbsolute(T.Pos,{p:.4f})")


def goto(p, ang):                                      # approach from below (backlash)
    if ang < pos(p) + 1e-4:
        x.query(f"GroupMoveAbsolute({p},{ang - BL:.4f})")
    x.query(f"GroupMoveAbsolute({p},{ang:.4f})")


def record(sc, sec):
    t0 = time.time(); r = []
    while time.time() - t0 < sec:
        r.append((time.time() - t0, sc.mv()))
    return np.array(r)


def fit_bg(xs, v, lmin=0.15, lmax=0.8):
    """V = quadratic background (the beam profile through the slit) + A cos(2 pi x / L + phi); best L by least squares.
    c is the background at the scan centre; bg is its polynomial in (x - x0)."""
    ok = np.isfinite(v); xs, v = xs[ok], v[ok]; x0 = xs.mean(); u = xs - x0; best = None
    for L in np.arange(lmin, lmax, 0.002):
        M = np.c_[np.ones_like(u), u, u ** 2, np.cos(2 * np.pi * xs / L), np.sin(2 * np.pi * xs / L)]
        coef = np.linalg.lstsq(M, v, rcond=None)[0]; r = np.sum((M @ coef - v) ** 2)
        if best is None or r < best[0]:
            best = (r, L, coef)
    r, L, (c0, c1, c2, a, b) = best
    return dict(L=L, c=c0, A=np.hypot(a, b), phi=np.arctan2(-b, a), rms=np.sqrt(r / len(v)), x0=x0, bg=[c2, c1, c0])


def phase(v, f):
    return np.arcsin(np.clip((v - f["c"]) / f["A"], -1, 1))


def running_mean(t, y, w):
    return np.array([np.nanmean(y[(t > ti - w / 2) & (t <= ti + w / 2)]) for ti in t])


def kept(t, ph, w):
    """mean over windows of length w of |<exp(i phase)>| (w=None: whole segment)"""
    if w is None:
        return float(np.abs(np.nanmean(np.exp(1j * ph))))
    k = [np.abs(np.nanmean(np.exp(1j * ph[(t >= a) & (t < a + w)]))) for a in np.arange(t[0], t[-1] - w + 1e-9, w)]
    return float(np.mean(k)) if k else np.nan


def metrics(t, ph):
    ok = np.isfinite(ph); t, ph = t[ok], ph[ok]
    fast = ph - running_mean(t, ph, 10)
    mins = [np.mean(ph[(t >= a) & (t < a + 60)]) for a in np.arange(0, t[-1] - 59, 60)]
    return dict(fast_rms=float(np.sqrt(np.mean(fast ** 2))), slow_rms=float(np.std(mins)) if len(mins) > 1 else np.nan,
                drift_range=float(np.ptp(mins)) if mins else np.nan, at_limit=float(np.mean(np.abs(ph) > 1.45)),
                kept_10s=kept(t, ph, 10), kept_1min=kept(t, ph, 60), kept_all=kept(t, ph, None))


# ---- 1. off-beam level, autorange, wide scan, fine scan + fit
sc, s = scope_for(1500); goto_T(T_OFF); sc.mv()
xs, v = scan(x, sc, T_LO, T_HI, 0.1)                 # signal search, 100 um steps
vmax = np.nanmax(v) - np.nanmin(v) if np.isfinite(v).any() else 1500
if vmax < 300:                                        # small signal: 0.5 V/div is too coarse, search again finer
    sc.s.close(); sc, s = scope_for(vmax + 5); xs, v = scan(x, sc, T_LO, T_HI, 0.1)
meta.update(search_x=xs.tolist(), search_v=v.tolist(), search_scale=s)
vmax = np.nanmax(v) if np.isfinite(v).any() else 1500
sc.s.close(); sc, s = scope_for(vmax)
xb = xs[np.nanargmax(v)]; lo, hi = max(T_LO, xb - 0.6), min(T_HI, xb + 0.6)
xs, v = scan(x, sc, lo, hi, 0.015)
if np.isnan(v).mean() > 0.1:                           # clipped: one scale up
    sc.s.close(); s = SCALES[min(SCALES.index(s) + 1, len(SCALES) - 1)]; sc = Scope(s, 4); xs, v = scan(x, sc, lo, hi, 0.015)
f = fit_bg(xs, v)
sc.s.close(); sc_off = Scope(0.002, 4); goto_T(T_OFF); sc_off.mv(); off = float(np.nanmean(record(sc_off, 20)[:, 1])); sc_off.s.close()
mid = mid_point(f, (lo + hi) / 2)
f["c"] = float(np.polyval(f["bg"], mid - f["x0"]))    # local mean at the working point (beam profile under the fringes)
vis = f["A"] / max(f["c"] - off, 1e-9)
meta.update(scan_scale=s, off_mv=off, fit={k: (q if k == "bg" else float(q)) for k, q in f.items()},
            scan_x=xs.tolist(), scan_v=v.tolist(), visibility=vis)
log(f"[{LABEL}] off-beam {off:.2f} mV; fringe {f['L'] * 1e3:.0f} um, mean at mid {f['c']:.2f} mV, "
    f"A {f['A']:.2f} mV, fit rms {f['rms']:.3f} mV -> visibility {vis:.2f}")

# ---- 1b. scope settings for this light level: fringe mean centred (offset), smallest scale that holds the full
#      swing + 30%, 20 MHz limit; then the record length / averaging with the least noise at 0.5 s resolution,
#      measured at the fringe peak (phase-insensitive). The scope makes only ~13 acquisitions/s at 1 ms/div, so
#      averaging N spans N x 77 ms: only settings that respond within ~0.35 s are tried (more would hide the
#      fluctuations being measured).
sc = Scope(s, 4)
need = 1.3 * f["A"] + 3 * f["rms"]                    # mV either side of the mean
vdiv = next((q for q in SCALES if need <= 4 * q * 1e3), SCALES[-1])
while True:                                           # small scales allow only a limited offset: go up until accepted
    info = sc.setup(vdiv, f["c"] / 1e3)
    if abs(info["offset_mv"] - f["c"]) <= 0.02 * abs(f["c"]) + 0.5 or vdiv == SCALES[-1]:
        break
    vdiv = SCALES[SCALES.index(vdiv) + 1]
CANDS = [(0.001, 1), (0.001, 2), (0.001, 4), (0.0025, 1), (0.0025, 2), (0.005, 1)]
goto_T(mid + f["L"] / 4); trials = []
for tb, navg in CANDS:
    sc.setup(vdiv, f["c"] / 1e3, tb, navg); sc.mv()
    d = record(sc, 10); ok = np.isfinite(d[:, 1]); rate = len(d) / 10
    if ok.mean() < 0.95 or rate < 2:
        trials.append((tb, navg, rate, np.nan)); continue
    t_, y_ = d[ok, 0], d[ok, 1]
    bins = [y_[(t_ >= a) & (t_ < a + 0.5)].mean() for a in np.arange(0, 9.5, 0.5) if ((t_ >= a) & (t_ < a + 0.5)).any()]
    tb_ = np.arange(len(bins)); res = bins - np.polyval(np.polyfit(tb_, bins, 1), tb_)
    trials.append((tb, navg, rate, float(np.std(res))))
    log(f"[{LABEL}] scope {vdiv * 1e3:g} mV/div, {tb * 1e3:g} ms/div x {navg}: {rate:.1f} readings/s, noise {trials[-1][3]:.3f} mV")
good = [t_ for t_ in trials if np.isfinite(t_[3])]
TB, NAVG = min(good, key=lambda t_: t_[3])[:2] if good else (0.001, 4)
scope_cfg = sc.setup(vdiv, f["c"] / 1e3, TB, NAVG)
meta.update(scope=scope_cfg, scope_trials=trials)
log(f"[{LABEL}] chosen: {vdiv * 1e3:g} mV/div centred on {scope_cfg['offset_mv']:.1f} mV, {TB * 1e3:g} ms/div x {NAVG}, 20 MHz limit")

# ---- 2. peak and dip: intensity + detector noise, as an equivalent phase
floor = {}
for tag, p in (("peak", mid + f["L"] / 4), ("dip", mid - f["L"] / 4)):
    goto_T(p); sc.mv(); d = record(sc, 30); meta[tag] = d.tolist()
    hp = d[:, 1] - running_mean(d[:, 0], d[:, 1], 10)
    floor[tag] = float(np.nanstd(hp))
    log(f"[{LABEL}] {tag}: mean {np.nanmean(d[:, 1]):.1f} mV, sd {np.nanstd(d[:, 1]):.2f} mV, fast (<10 s) sd {floor[tag]:.2f} mV")
phase_floor = float(np.sqrt((floor["peak"] ** 2 + floor["dip"] ** 2) / 2) / f["A"])
meta["phase_floor"] = phase_floor
log(f"[{LABEL}] intensity/detector noise as phase at mid-fringe: {phase_floor:.3f} rad (fast)")
noise = float(np.sqrt((floor["peak"] ** 2 + floor["dip"] ** 2) / 2))
phase_ok = f["A"] > 3 * noise and vis > 0.08 and lo + 0.05 < mid < hi - 0.05    # judged on measured noise, not fit rms

row = dict(label=LABEL, time=time.strftime("%Y-%m-%d %H:%M"), scale_mV_div=vdiv * 1e3, offset_mV=scope_cfg["offset_mv"],
           ms_div=TB * 1e3, navg=NAVG, mean_mV=f["c"], amp_mV=f["A"],
           off_mV=off, period_um=f["L"] * 1e3, visibility=vis, phase_floor_rad=phase_floor)

if not phase_ok:
    log(f"[{LABEL}] fringe too weak for phase (A {f['A']:.2f} mV vs noise {noise:.3f} mV, visibility {vis:.2f}): only visibility and noise recorded")
else:
    # ---- 3. free
    goto_T(mid); sc.mv(); a0 = pos(SLIDE)
    fr = record(sc, FREE_MIN * 60); meta["free"] = fr.tolist()
    mf = metrics(fr[:, 0], phase(fr[:, 1], f)); meta["free_metrics"] = mf
    log(f"[{LABEL}] FREE {FREE_MIN:g} min: fast {mf['fast_rms']:.3f} rad, slow {mf['slow_rms']:.3f} rad, "
        f"kept 10 s {mf['kept_10s']:.3f} / 1 min {mf['kept_1min']:.3f} / all {mf['kept_all']:.3f}")
    row.update({f"free_{k}": q for k, q in mf.items()})

    # ---- 4. calibrate the slide, then lock
    angs = a0 + np.round(np.arange(0, 0.3001, 0.01), 4); vv = []
    goto(SLIDE, angs[0])
    for a in angs:
        x.query(f"GroupMoveAbsolute({SLIDE},{a:.4f})"); sc.mv(); vv.append(np.nanmean([sc.mv() for _ in range(4)]))
    vv = np.array(vv); best = None
    for k in np.arange(15, 150, 0.5):
        M = np.c_[np.ones_like(angs), np.cos(k * (angs - a0)), np.sin(k * (angs - a0))]
        c, *_ = np.linalg.lstsq(M, vv, rcond=None); r = np.sum((M @ c - vv) ** 2)
        if best is None or r < best[0]:
            best = (r, k, c)
    r, k, (c0, al, be) = best; S = float(k * np.sign(be)); amp = float(np.hypot(al, be))
    goto(SLIDE, a0)
    log(f"[{LABEL}] {SLIDE}: {S:+.1f} rad/deg, swing {amp:.1f} mV (fringe A {f['A']:.1f} mV)")
    meta["cal"] = dict(slope=S, amp=amp, angs=angs.tolist(), v=vv.tolist())
    if amp < 0.5 * f["A"]:
        log(f"[{LABEL}] NO LOCK: the slide sweep does not reproduce the fringe")
    else:
        goto_T(mid); sc.mv(); rows = []; t0 = time.time(); ncorr = 0
        while time.time() - t0 < LOCK_MIN * 60:
            tb = time.time(); buf = []
            while time.time() - tb < AVG_S:
                vr = sc.mv(); buf.append(vr); rows.append((time.time() - t0, vr))
            e = float(np.arcsin(np.clip((np.nanmean(buf) - f["c"]) / f["A"], -1, 1)))
            if abs(e) > TOL:
                a = pos(SLIDE); tgt = a + float(np.clip(-GAIN * e / S, -MAXSTEP, MAXSTEP))
                if abs(tgt - a0) > RANGE:
                    tgt -= np.sign(tgt - a0) * 2 * np.pi / abs(S)
                goto(SLIDE, tgt); ncorr += 1; time.sleep(0.3); sc.mv()
        lk = np.array(rows); meta["lock"] = lk.tolist()
        ml = metrics(lk[:, 0], phase(lk[:, 1], f)); ml.update(corrections=ncorr, slide_travel_deg=float(pos(SLIDE) - a0))
        meta["lock_metrics"] = ml
        log(f"[{LABEL}] LOCK {LOCK_MIN:g} min: fast {ml['fast_rms']:.3f} rad, slow {ml['slow_rms']:.3f} rad, "
            f"kept 10 s {ml['kept_10s']:.3f} / 1 min {ml['kept_1min']:.3f} / all {ml['kept_all']:.3f}, {ncorr} corrections")
        row.update({f"lock_{k}": q for k, q in ml.items()})

goto_T(mid); x.close(); sc.s.close()
json.dump(meta, open(OUT + ".json", "w"))

# ---- per-run figure
fig, ax = plt.subplots(1, 4, figsize=(22, 4.5))
ax[0].plot(meta["search_x"], meta["search_v"], "b.-", ms=3, lw=0.8); ax[0].axvspan(xs[0], xs[-1], color="0.9")
ax[0].set_xlabel("stage T (mm)"); ax[0].set_ylabel("PD (mV)"); ax[0].set_title(f"{LABEL}: signal search, 100 um steps (grey = fine scan)")
ax[1].plot(xs, v, "k.", ms=3); xf = np.linspace(xs[0], xs[-1], 400)
ax[1].plot(xf, np.polyval(f["bg"], xf - f["x0"]) + f["A"] * np.cos(2 * np.pi * xf / f["L"] + f["phi"]), "r", lw=1)
ax[1].axhline(off, color="0.5", ls=":"); ax[1].set_xlabel("stage T (mm)"); ax[1].set_ylabel("mV")
ax[1].set_title(f"{LABEL}: fringe scan, visibility {vis:.2f}")
for key, c in (("free", "b"), ("lock", "r")):
    if key in meta:
        d = np.array(meta[key]); ax[2].plot(d[:, 0] / 60, phase(d[:, 1], f), c, lw=0.4, label=key)
ax[2].set_xlabel("time (min)"); ax[2].set_ylabel("phase (rad)"); ax[2].set_title("phase at mid-fringe"); ax[2].legend()
for tag, c in (("peak", "g"), ("dip", "m")):
    d = np.array(meta[tag]); ax[3].plot(d[:, 0], (d[:, 1] - np.nanmean(d[:, 1])) / f["A"], c, lw=0.6, label=tag)
ax[3].set_xlabel("time (s)"); ax[3].set_ylabel("(V - mean) / A"); ax[3].set_title("peak and dip noise (in units of the fringe amplitude)")
ax[3].legend(); plt.tight_layout(); plt.savefig(OUT + ".png", dpi=100)

# ---- summary over all widths
new = not os.path.exists(SUMMARY + ".csv")
rows_all = list(csv.DictReader(open(SUMMARY + ".csv"))) if not new else []
rows_all.append({k: str(q) for k, q in row.items()})
keys = list(dict.fromkeys(k for r_ in rows_all for k in r_))
with open(SUMMARY + ".csv", "w", newline="") as fh:
    w = csv.DictWriter(fh, keys); w.writeheader(); w.writerows(rows_all)
num = lambda r_, k: float(r_[k]) if r_.get(k) not in (None, "", "nan") else np.nan
lab = [r_["label"] for r_ in rows_all]; xi = np.arange(len(lab))
fig, ax = plt.subplots(1, 3, figsize=(17, 4.5))
ax[0].plot(xi, [num(r_, "mean_mV") - num(r_, "off_mV") for r_ in rows_all], "ko-"); ax[0].set_ylabel("light through slit (mV)")
b = ax[0].twinx(); b.plot(xi, [num(r_, "visibility") for r_ in rows_all], "rs-"); b.set_ylabel("fringe visibility", color="r")
ax[0].set_title("light and fringe visibility")
for k, c, m in (("free_fast_rms", "b", "o"), ("lock_fast_rms", "r", "o"), ("free_slow_rms", "b", "s"),
                ("lock_slow_rms", "r", "s"), ("phase_floor_rad", "k", "x")):
    ax[1].plot(xi, [num(r_, k) for r_ in rows_all], c + m + ("-" if "fast" in k else "--"), label=k.replace("_rms", "").replace("_rad", ""))
ax[1].set_ylabel("rad"); ax[1].set_title("phase fluctuations (fast < 10 s, slow = 1-min means)"); ax[1].legend(fontsize=8)
for k, c, m in (("free_kept_1min", "b", "o-"), ("lock_kept_1min", "r", "o-"), ("free_kept_all", "b", "s--"), ("lock_kept_all", "r", "s--")):
    ax[2].plot(xi, [num(r_, k) for r_ in rows_all], c + m, label=k.replace("_kept", ""))
ax[2].set_ylabel("contrast kept"); ax[2].set_title("fringe contrast kept in an exposure"); ax[2].legend(fontsize=8)
for a_ in ax:
    a_.set_xticks(xi); a_.set_xticklabels(lab); a_.set_xlabel("slit width (sheets of paper)")
plt.tight_layout(); plt.savefig(SUMMARY + ".png", dpi=100)
log(f"saved {OUT} and {SUMMARY}.png")
