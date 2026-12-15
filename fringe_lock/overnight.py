"""Unattended overnight characterisation of the 2-path HeNe fringe at the slit + DET10A (stage T), 1x paper slit.

Repeats ~36 min cycles until END_H hours have passed:
  1. P.Pos1 back to its reference angle; fine T scan + fit around the last fringe position (full signal search if lost)
     -> fringe position (the interferometer's absolute phase drift with the slide fixed), visibility, period, light level
  2. noise spectra: full scope waveforms at mid-fringe and at the fringe peak (off-beam every 4th cycle),
     timebases 1 s, 0.1 s, 10 ms, 1 ms /div  ->  PSDs from ~0.07 Hz to ~60 kHz
  3. FREE_MIN minutes free-running at mid-fringe
  4. LOCK_MIN minutes locked with P.Pos1 (slide angle logged at each correction = the drift the lock removes)
Each cycle is appended to overnight.jsonl. Moves only stage T and P.Pos1. Never homes anything.
"""
import json, os, sys, time, traceback
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); sys.path.insert(0, r"C:\Users\ReschLab\Single-Photon-Imaging")
from xps_waveplate import XPS
from scope import Scope
from fringe_fit import scan, mid_point

END_H = float(sys.argv[1]) if len(sys.argv) > 1 else 11.0
FREE_MIN, LOCK_MIN = (float(sys.argv[2]), float(sys.argv[3])) if len(sys.argv) > 3 else (15, 15)
T_LO, T_HI, T_OFF = 8.0, 17.3, 17.0
SLIDE, AVG_S, TOL, GAIN, MAXSTEP, RANGE, BL = "P.Pos1", 3.0, 0.2, 0.6, 0.01, 1.5, 0.05
SCALES = [0.002, 0.005, 0.01, 0.02, 0.05, 0.1, 0.2, 0.5, 1.0, 2.0]
SPEC_TB = [(1.0, 1), (0.1, 2), (0.01, 2), (0.001, 2)]          # (s/div, records); TBS2000 shows 15 div
OUT = os.path.join(HERE, "overnight.jsonl")
log = lambda s: print(time.strftime("%m-%d %H:%M:%S ") + s, flush=True)
T0 = time.time()


class Lab:
    def __init__(self):
        self.x = None; self.sc = None

    def xq(self, cmd, tries=3):
        for k in range(tries):
            try:
                if self.x is None:
                    self.x = XPS(); self.x.query("PositionerSGammaParametersSet(T.Pos,0.5,2,0.005,0.05)")
                return self.x.query(cmd)
            except Exception as e:
                log(f"XPS error on {cmd}: {e}; reconnecting")
                try:
                    self.x.close()
                except Exception:
                    pass
                self.x = None; time.sleep(5 * (k + 1))
        raise RuntimeError(f"XPS failed: {cmd}")

    def pos(self, p):
        return float(self.xq(f"GroupPositionCurrentGet({p},double *)")[0])

    def goto(self, p, ang):                                     # approach from below (backlash)
        if ang < self.pos(p) + 1e-4:
            self.xq(f"GroupMoveAbsolute({p},{ang - BL:.4f})")
        self.xq(f"GroupMoveAbsolute({p},{ang:.4f})")

    def goto_T(self, p):
        self.xq(f"GroupMoveAbsolute(T.Pos,{p - 0.05:.4f})"); self.xq(f"GroupMoveAbsolute(T.Pos,{p:.4f})")

    def scope(self, vdiv, navg=4):
        try:
            self.sc.s.close()
        except Exception:
            pass
        self.sc = Scope(vdiv, navg); return self.sc


def fit_bg(xs, v, lmin=0.3, lmax=0.7):
    """quadratic background + A cos(2 pi x / L + phi); c = background at the scan centre"""
    ok = np.isfinite(v); xs, v = xs[ok], v[ok]; x0 = xs.mean(); u = xs - x0; best = None
    for L in np.arange(lmin, lmax, 0.002):
        M = np.c_[np.ones_like(u), u, u ** 2, np.cos(2 * np.pi * xs / L), np.sin(2 * np.pi * xs / L)]
        coef = np.linalg.lstsq(M, v, rcond=None)[0]; r = np.sum((M @ coef - v) ** 2)
        if best is None or r < best[0]:
            best = (r, L, coef)
    r, L, (c0, c1, c2, a, b) = best
    return dict(L=float(L), c=float(c0), A=float(np.hypot(a, b)), phi=float(np.arctan2(-b, a)),
                rms=float(np.sqrt(r / len(v))), x0=float(x0), bg=[float(c2), float(c1), float(c0)])


def record(sc, sec):
    t0 = time.time(); r = []
    while time.time() - t0 < sec:
        r.append((time.time() - t0, sc.mv()))
    return np.array(r)


def scale_for(vmax_mv, div=6):
    return next((s for s in SCALES if vmax_mv < div * s * 1e3), SCALES[-1])


def find_fringe(lab, centre):
    """fine scan +-0.6 mm around centre (full signal search first if centre is None); returns fit, mid, scan data"""
    search = None
    if centre is None:
        sc = lab.scope(0.5); xs, v = scan(lab.x, sc, T_LO, T_HI, 0.1)
        rng = np.nanmax(v) - np.nanmin(v)
        if rng < 300:
            sc = lab.scope(scale_for(rng + 5)); xs, v = scan(lab.x, sc, T_LO, T_HI, 0.1)
        search = dict(x=xs.tolist(), v=v.tolist())
        centre = float(xs[np.nanargmax(v)])
    lab.xq("GroupStatusGet(T,int *)")                         # make sure the link is up before using lab.x directly
    s = scale_for(3.0); sc = lab.scope(s)
    for _ in range(4):                                        # pick the scale on the fly: up if clipped
        lo, hi = max(T_LO, centre - 0.6), min(T_HI, centre + 0.6)
        xs, v = scan(lab.x, sc, lo, hi, 0.015)
        if np.isnan(v).mean() <= 0.02 or s == SCALES[-1]:
            break
        s = SCALES[SCALES.index(s) + 1]; sc = lab.scope(s)
    f = fit_bg(xs, v)
    return f, s, dict(x=xs.tolist(), v=v.tolist()), search, lo, hi


def waveform(sc, tb):
    sc.w(f"HORIZONTAL:SCALE {tb}"); sc.w("ACQUIRE:STATE RUN")
    if tb >= 0.1:                                             # roll mode: wait for a full record, then stop
        time.sleep(15 * tb * 1.15 + 1); sc.w("ACQUIRE:STATE STOP"); time.sleep(0.3)
    else:
        time.sleep(0.3); n0 = int(sc.q("ACQUIRE:NUMACQ?")); t0 = time.time()
        while int(sc.q("ACQUIRE:NUMACQ?")) < n0 + 2 and time.time() - t0 < 30 * tb + 3:
            time.sleep(0.05)
        sc.w("ACQUIRE:STATE STOP"); time.sleep(0.1)
    y = np.array(sc.q("CURVE?").split(","), float)
    m, o, z, dx = (float(sc.q(f"WFMOUTPRE:{k}?")) for k in ("YMULT", "YOFF", "YZERO", "XINCR"))
    sc.w("ACQUIRE:STATE RUN")
    return dx, ((y - o) * m + z) * 1e3, int((np.abs(y) >= 120).sum())


def psd(v, dt, nseg=4):
    """one-sided PSD (mV^2/Hz), Hann-windowed Welch with nseg 50%-overlapping segments"""
    n = len(v) // (nseg // 2 + 1) * 2 if nseg > 1 else len(v); n = min(n, len(v))
    w = np.hanning(n); step = n // 2; P = []
    for i in range(0, len(v) - n + 1, step):
        s = v[i:i + n] - v[i:i + n].mean()
        P.append(np.abs(np.fft.rfft(s * w)) ** 2 * 2 * dt / np.sum(w ** 2))
    return np.fft.rfftfreq(n, dt)[1:], np.mean(P, axis=0)[1:]


def spectra(lab, vdiv, offset_mv):
    sc = lab.sc
    sc.w("ACQUIRE:MODE SAMPLE"); sc.w("ACQUIRE:STOPAFTER RUNSTOP"); sc.w(f"CH1:SCALE {vdiv}"); sc.w("CH1:POSITION 0")
    sc.w(f"CH1:OFFSET {offset_mv / 1e3}"); sc.w("CH1:BANDWIDTH TWENTY"); sc.w("DATA:START 1"); sc.w("DATA:STOP 2000")
    out = {}
    for tb, n in SPEC_TB:
        F, Ps, sds, clip, raw = None, [], [], 0, None
        for k in range(n):
            dx, v, c = waveform(sc, tb); clip += c
            F, P = psd(v, dx); Ps.append(P); sds.append(float(v.std()))
            if raw is None and tb == 1.0:
                raw = v[::2].round(4).tolist()
        out[str(tb)] = dict(f=F.tolist(), psd=np.mean(Ps, axis=0).tolist(), sd=float(np.mean(sds)), clipped=clip,
                            mean=float(np.mean(v)), dt=dx, raw=raw)
    return out


def phase(v, c, A):
    return np.arcsin(np.clip((np.asarray(v) - c) / A, -1, 1))


def calibrate(lab, sc, a0):
    angs = a0 + np.round(np.arange(0, 0.3001, 0.01), 4); vv = []
    lab.goto(SLIDE, angs[0])
    for a in angs:
        lab.xq(f"GroupMoveAbsolute({SLIDE},{a:.4f})"); sc.mv(); vv.append(np.nanmean([sc.mv() for _ in range(4)]))
    vv = np.array(vv); best = None
    for k in np.arange(15, 150, 0.5):
        M = np.c_[np.ones_like(angs), np.cos(k * (angs - a0)), np.sin(k * (angs - a0))]
        c, *_ = np.linalg.lstsq(M, vv, rcond=None); r = np.sum((M @ c - vv) ** 2)
        if best is None or r < best[0]:
            best = (r, k, c)
    r, k, (c0, al, be) = best
    lab.goto(SLIDE, a0)
    return float(k * np.sign(be)), float(np.hypot(al, be)), dict(angs=angs.tolist(), v=vv.tolist())


def cycle(lab, n, st):
    rec = dict(cycle=n, t_start=time.time())
    lab.goto(SLIDE, st["a_ref"])
    f, s, fine, search, lo, hi = find_fringe(lab, st.get("centre"))     # scan stays centred on the beam
    if search:
        st["centre"] = float(np.array(search["x"])[np.nanargmax(search["v"])])
    if f["A"] < 3 * f["rms"]:
        log(f"cycle {n}: fringe weak (A {f['A']:.3f}, rms {f['rms']:.3f}); full signal search")
        f, s, fine, search, lo, hi = find_fringe(lab, None)
        st["centre"] = float(np.array(search["x"])[np.nanargmax(search["v"])])
    mid = float(mid_point(f, (lo + hi) / 2))                  # rising zero crossing nearest the scan centre
    f["c"] = float(np.polyval(f["bg"], mid - f["x0"]))
    st["mid"] = mid
    rec.update(fit=f, scale=s, fine=fine, search=search, mid=mid, t_scan=time.time())
    log(f"cycle {n}: fringe L {f['L'] * 1e3:.0f} um, mean {f['c']:.2f} mV, A {f['A']:.3f} mV, rms {f['rms']:.3f}, "
        f"vis {f['A'] / max(f['c'] - st['off'], 1e-9):.2f}, mid T {mid:.4f}")

    # ---- spectra
    vdiv = scale_for(abs(1.3 * f["A"]) + 1.0, div=4)
    sp = {}
    for tag, p in (("mid", mid), ("peak", mid + f["L"] / 4)) + ((("off", T_OFF),) if n % 4 == 0 else ()):
        lab.goto_T(p); sp[tag] = spectra(lab, vdiv, f["c"] if tag != "off" else st["off"])
    rec["spectra"] = sp; rec["spec_vdiv"] = vdiv

    # ---- intensity reference: same readings at the fringe peak and dip (phase barely registers there), off-beam
    sc = lab.sc; sc.setup(vdiv, f["c"] / 1e3, 0.001, 1)
    for tag, p, sec in (("peak", mid + f["L"] / 4, 120), ("dip", mid - f["L"] / 4, 120)) + ((("offrec", T_OFF, 60),) if n % 4 == 0 else ()):
        if tag == "offrec":
            sc.setup(vdiv, st["off"] / 1e3, 0.001, 1)
        lab.goto_T(p); sc.mv(); rec[tag] = record(sc, sec).round(4).tolist()
    log(f"cycle {n}: peak {np.nanmean(np.array(rec['peak'])[:, 1]):.3f} mV, dip {np.nanmean(np.array(rec['dip'])[:, 1]):.3f} mV")

    # ---- free
    sc.setup(vdiv, f["c"] / 1e3, 0.001, 1); lab.goto_T(mid); sc.mv()
    rec["t_free"] = time.time(); fr = record(sc, FREE_MIN * 60); rec["free"] = fr.round(4).tolist()
    ph = phase(fr[:, 1], f["c"], f["A"])
    log(f"cycle {n}: free {FREE_MIN} min, phase sd {np.nanstd(ph):.3f} rad, |<e^i phi>| {abs(np.nanmean(np.exp(1j * ph))):.3f}")

    # ---- lock
    a0 = st["a_ref"]
    if "S" not in st or n % 6 == 0:
        S, amp, cal = calibrate(lab, sc, a0); rec["cal"] = dict(S=S, amp=amp, **cal)
        log(f"cycle {n}: {SLIDE} {S:+.1f} rad/deg, swing {amp:.3f} mV (fringe A {f['A']:.3f})")
        if amp > 0.5 * f["A"]:
            st["S"] = S
    S = st.get("S")
    if S is None:
        log(f"cycle {n}: no slide calibration, skipping the lock"); return rec
    lab.goto(SLIDE, a0); lab.goto_T(mid); sc.mv(); rows, corr = [], []; t0 = time.time(); rec["t_lock"] = t0
    while time.time() - t0 < LOCK_MIN * 60:
        tb = time.time(); buf = []
        while time.time() - tb < AVG_S:
            vr = sc.mv(); buf.append(vr); rows.append((time.time() - t0, vr))
        e = float(phase(np.nanmean(buf), f["c"], f["A"]))
        if abs(e) > TOL:
            a = lab.pos(SLIDE); tgt = a + float(np.clip(-GAIN * e / S, -MAXSTEP, MAXSTEP))
            if abs(tgt - a0) > RANGE:
                tgt -= np.sign(tgt - a0) * 2 * np.pi / abs(S)
            lab.goto(SLIDE, tgt); corr.append((time.time() - t0, tgt, e)); time.sleep(0.3); sc.mv()
    rec["lock"] = np.array(rows).round(4).tolist(); rec["corr"] = corr; rec["S"] = S
    ph = phase(np.array(rows)[:, 1], f["c"], f["A"])
    log(f"cycle {n}: lock {LOCK_MIN} min, {len(corr)} corrections, phase sd {np.nanstd(ph):.3f} rad, "
        f"|<e^i phi>| {abs(np.nanmean(np.exp(1j * ph))):.3f}, slide moved {lab.pos(SLIDE) - a0:+.4f} deg")
    lab.goto(SLIDE, a0)
    return rec


def main():
    lab = Lab()
    st = dict(a_ref=lab.pos(SLIDE))
    log(f"start: {SLIDE} reference {st['a_ref']:.4f} deg, T {lab.pos('T.Pos'):.3f}; run {END_H} h")
    sc = lab.scope(0.002); lab.goto_T(T_OFF); sc.mv(); st["off"] = float(np.nanmean(record(sc, 15)[:, 1]))
    log(f"off-beam level {st['off']:.3f} mV")
    n, fails = 0, 0
    while time.time() - T0 < END_H * 3600 - 20 * 60:           # leave room for the last cycle
        try:
            rec = cycle(lab, n, st); rec["off"] = st["off"]; rec["t_end"] = time.time()
            with open(OUT, "a") as fh:
                fh.write(json.dumps(rec) + "\n")
            n += 1; fails = 0
        except Exception:
            fails += 1; log(f"cycle {n} FAILED ({fails}):\n" + traceback.format_exc())
            try:
                lab.x.close()
            except Exception:
                pass
            lab.x = None; time.sleep(min(60 * fails, 600))
    try:
        lab.goto(SLIDE, st["a_ref"]); lab.goto_T(st.get("mid", 9.8))
    except Exception:
        pass
    log(f"DONE: {n} cycles")


if __name__ == "__main__":
    main()
