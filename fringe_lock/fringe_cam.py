"""HeNe fringes on the Coherent LaserCam-HR (Lumenera lucamapi): do fast fluctuations wash the fringes out?

  python fringe_cam.py probe                 camera info + one frame + fringe check (PNG)
  python fringe_cam.py run MIN [EXP_MS]      MIN minutes at max frame rate, exposure EXP_MS (default 5 ms, capped at 85% of the frame time)

Per frame: fringe phase and visibility by demodulating at the fringe spatial frequency (independent of brightness).
Cumulative sum images = simulated long exposures. BeamView must be closed (only one program can hold the camera).
run/probe move nothing but the camera settings; lock moves P.Pos1 only.
"""
import ctypes as C, os, sys, time, json
import numpy as np

DLL = r"C:\Program Files (x86)\Coherent\BeamViewUSB\Drivers\LU\amd64\lucamapi.dll"
OUTDIR = r"C:\Users\ReschLab\Desktop\HOI_freshstaret\data\troubleshoot"
PROP_EXPOSURE, PROP_GAIN = 20, 40
START_STREAMING, STOP_STREAMING = 1, 0
SUM_MARKS = [0.1, 1, 10, 60, 600, 1800]          # s: cumulative-sum snapshots (simulated exposures)


class Fmt(C.Structure):
    _fields_ = [("xOffset", C.c_ulong), ("yOffset", C.c_ulong), ("width", C.c_ulong), ("height", C.c_ulong),
                ("pixelFormat", C.c_ulong), ("binX", C.c_ushort), ("flagsX", C.c_ushort),
                ("binY", C.c_ushort), ("flagsY", C.c_ushort)]


class Cam:
    def __init__(self):
        d = self.d = C.WinDLL(DLL)
        d.LucamCameraOpen.restype = C.c_void_p; d.LucamCameraOpen.argtypes = [C.c_ulong]
        for fn in ("LucamCameraClose", "LucamGetFormat", "LucamSetFormat", "LucamGetProperty", "LucamSetProperty",
                   "LucamPropertyRange", "LucamStreamVideoControl", "LucamTakeVideo"):
            getattr(d, fn).restype = C.c_int
        d.LucamCameraClose.argtypes = [C.c_void_p]
        d.LucamGetFormat.argtypes = [C.c_void_p, C.POINTER(Fmt), C.POINTER(C.c_float)]
        d.LucamSetFormat.argtypes = [C.c_void_p, C.POINTER(Fmt), C.c_float]
        d.LucamGetProperty.argtypes = [C.c_void_p, C.c_ulong, C.POINTER(C.c_float), C.POINTER(C.c_long)]
        d.LucamSetProperty.argtypes = [C.c_void_p, C.c_ulong, C.c_float, C.c_long]
        d.LucamPropertyRange.argtypes = [C.c_void_p, C.c_ulong] + [C.POINTER(C.c_float)] * 3 + [C.POINTER(C.c_long)]
        d.LucamStreamVideoControl.argtypes = [C.c_void_p, C.c_ulong, C.c_void_p]
        d.LucamTakeVideo.argtypes = [C.c_void_p, C.c_long, C.c_void_p]
        d.LucamEnumAvailableFrameRates.restype = C.c_ulong
        d.LucamEnumAvailableFrameRates.argtypes = [C.c_void_p, C.c_ulong, C.POINTER(C.c_float)]
        d.LucamGetLastError.restype = C.c_ulong
        if d.LucamNumCameras() < 1:
            raise RuntimeError("no Lumenera camera found")
        self.h = d.LucamCameraOpen(1)
        if not self.h:
            raise RuntimeError(f"cannot open camera (error {d.LucamGetLastError()}) - is BeamView still open?")
        self.streaming = False

    def ok(self, r, what):
        if not r:
            raise RuntimeError(f"{what} failed, lucam error {self.d.LucamGetLastError()}")

    def fmt(self):
        f, fps = Fmt(), C.c_float(); self.ok(self.d.LucamGetFormat(self.h, C.byref(f), C.byref(fps)), "GetFormat")
        return f, fps.value

    def rates(self):
        n = self.d.LucamEnumAvailableFrameRates(self.h, 0, None); a = (C.c_float * max(n, 1))()
        self.d.LucamEnumAvailableFrameRates(self.h, n, a); return sorted(a[:n])

    def set_fmt(self, f, fps):
        self.stop(); self.ok(self.d.LucamSetFormat(self.h, C.byref(f), C.c_float(fps)), "SetFormat")

    def prop(self, p):
        v, fl = C.c_float(), C.c_long(); self.ok(self.d.LucamGetProperty(self.h, p, C.byref(v), C.byref(fl)), "GetProperty")
        return v.value

    def set_prop(self, p, v):
        self.ok(self.d.LucamSetProperty(self.h, p, C.c_float(v), 0), f"SetProperty {p}")

    def prange(self, p):
        a, b, c, fl = C.c_float(), C.c_float(), C.c_float(), C.c_long()
        self.ok(self.d.LucamPropertyRange(self.h, p, C.byref(a), C.byref(b), C.byref(c), C.byref(fl)), "PropertyRange")
        return a.value, b.value, c.value

    def start(self):
        if not self.streaming:
            self.ok(self.d.LucamStreamVideoControl(self.h, START_STREAMING, None), "start stream"); self.streaming = True

    def stop(self):
        if self.streaming:
            self.d.LucamStreamVideoControl(self.h, STOP_STREAMING, None); self.streaming = False

    def grab(self, n):
        f, _ = self.fmt(); w, h = f.width // max(f.binX, 1), f.height // max(f.binY, 1)
        bpp = 1 if f.pixelFormat == 0 else 2
        buf = (C.c_ubyte * (n * w * h * bpp))(); self.start()
        self.ok(self.d.LucamTakeVideo(self.h, n, buf), "TakeVideo")
        a = np.frombuffer(buf, np.uint8 if bpp == 1 else np.uint16)
        return a.reshape(n, h, w)

    def close(self):
        self.stop(); self.d.LucamCameraClose(self.h)


# ------------------------------------------------------------------ fringe analysis
def carrier(img):
    """fringe spatial frequency (cycles/pixel, fy, fx) from the FFT peak of the mean-removed, windowed image"""
    im = img.astype(float); h, w = im.shape
    win = np.outer(np.hanning(h), np.hanning(w)); F = np.abs(np.fft.fft2((im - im.mean()) * win))
    fy, fx = np.fft.fftfreq(h), np.fft.fftfreq(w); FY, FX = np.meshgrid(fy, fx, indexing="ij")
    F[np.hypot(FY * h, FX * w) < 3] = 0                                   # remove DC / beam envelope
    F[FY < 0] = 0; F[(FY == 0) & (FX < 0)] = 0                            # one half-plane
    iy, ix = np.unravel_index(np.argmax(F), F.shape)

    def refine(a, i, n):                                                  # parabolic peak interpolation
        l, c, r = a[(i - 1) % n], a[i], a[(i + 1) % n]; d = 0.5 * (l - r) / (l - 2 * c + r) if (l - 2 * c + r) else 0
        return d
    return fy[iy] + refine(F[:, ix], iy, h) / h, fx[ix] + refine(F[iy, :], ix, w) / w


class Demod:
    def __init__(self, shape, fy, fx, dark=0.0):
        self.dark = dark; h, w = shape; y, x = np.mgrid[:h, :w]
        self.win = np.outer(np.hanning(h), np.hanning(w))
        self.k = (self.win * np.exp(-2j * np.pi * (fy * y + fx * x))).ravel()
        self.wv = self.win.ravel()

    def __call__(self, frames):
        a = frames.reshape(len(frames), -1).astype(float) - self.dark
        c = a @ self.k; dc = a @ self.wv
        return np.angle(c), 2 * np.abs(c) / dc, a.sum(1)                  # phase, visibility, total counts


def roi_around_beam(img, size):
    im = img.astype(float) - np.percentile(img, 5); im[im < 0] = 0
    ys, xs = np.nonzero(im > 0.3 * im.max()); cy, cx = int(np.median(ys)), int(np.median(xs))
    return cy, cx


# ------------------------------------------------------------------ camera-based lock on the P.Pos1 phase slide
class SlideLock:
    """P.Pos1 only. Calibrates rad/deg with the camera, then nudges the slide to hold the fringe phase."""
    SLIDE, TOL, GAIN, MAXSTEP, RANGE, BL = "P.Pos1", 0.05, 0.3, 0.005, 1.5, 0.05

    def __init__(self, a_ref, every=0.0):
        sys.path.insert(0, "C:/Users/ReschLab/Single-Photon-Imaging")
        from xps_waveplate import XPS
        self.XPS, self.x, self.a_ref = XPS, None, a_ref
        self.log = []                                                         # (t, commanded angle, error rad)
        self.every, self.buf, self.t_last = every, [], 0.0                   # every > 0: average that many s, then one correction

    def q(self, cmd):
        for k in range(3):
            try:
                if self.x is None:
                    self.x = self.XPS()
                return self.x.query(cmd)
            except Exception as e:
                print(f"XPS error on {cmd}: {e}; reconnecting", flush=True); self.x = None; time.sleep(3 * (k + 1))
        raise RuntimeError("XPS failed: " + cmd)

    def pos(self):
        return float(self.q(f"GroupPositionCurrentGet({self.SLIDE},double *)")[0])

    def move(self, a, from_below=False):
        if from_below and a < self.pos() + 1e-4:
            self.q(f"GroupMoveAbsolute({self.SLIDE},{a - self.BL:.5f})")
        self.q(f"GroupMoveAbsolute({self.SLIDE},{a:.5f})"); self.a = a

    @staticmethod
    def cmean(ph):
        return float(np.angle(np.mean(np.exp(1j * ph))))

    def calibrate(self, cam, D, n):
        angs = self.a_ref + 0.01 * np.arange(16); P = []
        self.move(angs[0], from_below=True)
        for a in angs:
            self.move(a); time.sleep(0.2); P.append(self.cmean(D(cam.grab(n))[0]))
        P = np.unwrap(P); S, c = np.polyfit(angs - self.a_ref, P, 1); r = P - (S * (angs - self.a_ref) + c)
        self.cal = dict(angs=angs, phase=P, S=S, rms=float(r.std()))
        print(f"slide calibration: {S:.1f} rad/deg, fit rms {r.std():.3f} rad over {np.ptp(P):.2f} rad", flush=True)
        if abs(S) < 10 or r.std() > 0.1 * np.ptp(P):
            raise RuntimeError("slide calibration failed")
        self.S = S; self.move(self.a_ref, from_below=True); time.sleep(0.3)
        self.target = self.cmean(D(cam.grab(n))[0])

    def step(self, t, ph):
        if self.every:
            self.buf.append(ph)
            if t - self.t_last < self.every:
                return
            ph = np.concatenate(self.buf); self.buf, self.t_last = [], t
            gain, maxstep = 0.8, 0.03                                         # one well-averaged correction: nearly all of it
        else:
            gain, maxstep = self.GAIN, self.MAXSTEP
        e = float(np.angle(np.mean(np.exp(1j * (ph - self.target)))))
        if abs(e) > self.TOL:
            a = self.a + float(np.clip(-gain * e / self.S, -maxstep, maxstep))
            if abs(a - self.a_ref) > self.RANGE:
                a -= np.sign(a - self.a_ref) * 2 * np.pi / abs(self.S)
            self.move(a, from_below=True)                                     # always finish moving up (backlash)
        self.log.append((t, self.a, e))

    def close(self):
        self.move(self.a_ref, from_below=True)
        try:
            self.x.close()
        except Exception:
            pass


# ------------------------------------------------------------------ modes
def probe():
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    cam = Cam()
    try:
        f, fps = cam.fmt()
        print(f"format: {f.width}x{f.height} offset ({f.xOffset},{f.yOffset}) pixfmt {f.pixelFormat} bin {f.binX}x{f.binY}, {fps:.1f} fps")
        print("frame rates:", cam.rates())
        for name, p in (("exposure ms", PROP_EXPOSURE), ("gain", PROP_GAIN)):
            print(f"{name}: now {cam.prop(p):.4g}, range {cam.prange(p)}")
        t = time.perf_counter(); fr = cam.grab(10); dt = (time.perf_counter() - t) / 10
        im = fr.mean(0); print(f"10 frames, {1 / dt:.1f} fps actual; max pixel {fr.max()} (dtype {fr.dtype}), mean {im.mean():.1f}")
        fy, fx = carrier(im); per = 1 / np.hypot(fy, fx)
        ph, vis, tot = Demod(im.shape, fy, fx)(fr)
        print(f"fringe period {per:.1f} px, angle {np.degrees(np.arctan2(fy, fx)):.0f} deg; visibility {np.median(vis):.3f}; "
              f"phase over 10 frames sd {np.std(np.unwrap(ph)):.3f} rad")
        fig, ax = plt.subplots(1, 2, figsize=(12, 5))
        ax[0].imshow(fr[0], cmap="gray"); ax[0].set_title(f"single frame (max {fr[0].max()})")
        ax[1].plot(im.mean(1)); ax[1].set_title(f"row-mean profile; fringe period {per:.1f} px"); ax[1].set_xlabel("row")
        out = os.path.join(OUTDIR, time.strftime("%Y-%m-%d_%H%M_cam_probe.png")); fig.tight_layout(); fig.savefig(out, dpi=90); print(out)
    finally:
        cam.close()


def run(minutes, exp_ms, roi=256, lock=None):
    cam = Cam(); stamp = time.strftime("%Y-%m-%d_%H%M"); base = os.path.join(OUTDIR, f"{stamp}_cam_fringes" + ("_locked" if lock else ""))
    try:
        cam.set_prop(PROP_GAIN, cam.prange(PROP_GAIN)[0]); cam.set_prop(PROP_EXPOSURE, 30)
        full, _ = cam.fmt(); ref = cam.grab(5).mean(0); cy, cx = roi_around_beam(ref, roi)
        dark = float(np.percentile(ref, 5))                                  # sensor offset (beam covers < 95 %)
        f = Fmt(); C.memmove(C.byref(f), C.byref(full), C.sizeof(Fmt))         # ROI around the beam, 16-px aligned
        s = min(roi, full.width, full.height)
        f.width = f.height = s
        f.xOffset = int(np.clip((cx - s // 2) // 16 * 16, 0, full.width - s)); f.yOffset = int(np.clip((cy - s // 2) // 16 * 16, 0, full.height - s))
        try:
            cam.set_fmt(f, 14.0); cam.set_fmt(f, cam.rates()[-1])           # available rates depend on the ROI
        except RuntimeError as e:
            print("ROI not accepted, using full frame:", e); cam.set_fmt(full, cam.rates()[-1])
        cam.set_prop(PROP_EXPOSURE, min(exp_ms, 0.85e3 / cam.fmt()[1]))
        g_lo, g_hi, _ = cam.prange(PROP_GAIN); g = g_lo
        for _ in range(8):                                                   # gain: brightest 0.1 % of pixels ~ 200
            top = np.percentile(cam.grab(3)[-1], 99.9) - dark
            g = float(np.clip(g * (200 - dark) / max(top, 1), g_lo, g_hi)); cam.set_prop(PROP_GAIN, g)
            if abs(top - (200 - dark)) < 15 or g in (g_lo, g_hi):
                break
        print(f"gain {cam.prop(PROP_GAIN):.2f}, dark offset {dark:.1f}", flush=True)
        first = cam.grab(50); sat = (first >= (255 if first.dtype == np.uint8 else 4095)).mean()
        fy, fx = carrier(first.mean(0)); D = Demod(first.shape[1:], fy, fx, dark)
        t0 = time.perf_counter(); _ = cam.grab(50); fps = 50 / (time.perf_counter() - t0)
        exp_ms = cam.prop(PROP_EXPOSURE)
        print(f"ROI {first.shape[2]}x{first.shape[1]} at ({f.xOffset},{f.yOffset}), {fps:.0f} fps, exposure {cam.prop(PROP_EXPOSURE):.3g} ms, "
              f"max pixel {first.max()}, saturated {sat:.1e}, fringe period {1 / np.hypot(fy, fx):.1f} px", flush=True)
        chunk = max(10, int(fps)); T, PH, V, TOT = [], [], [], []
        if lock:
            lock.calibrate(cam, D, chunk)
        csum = np.zeros(first.shape[1:]); sums, marks = {}, list(SUM_MARKS); raw = first[:20].copy()
        t_start = time.perf_counter(); t_end = t_start + minutes * 60; last_print = t_start
        while time.perf_counter() < t_end:
            ta = time.perf_counter(); fr = cam.grab(chunk); tb = time.perf_counter()
            ph, v, tot = D(fr); T.append(np.linspace(ta, tb, chunk, endpoint=False) - t_start); PH.append(ph); V.append(v); TOT.append(tot)
            csum += fr.sum(0); el = tb - t_start
            if lock:
                lock.step(el, ph)
            while marks and el >= marks[0]:
                sums[marks.pop(0)] = csum.copy()
            if tb - last_print > 60:
                p = np.unwrap(np.concatenate(PH)); last_print = tb
                print(f"{el / 60:5.1f} min: {sum(map(len, PH))} frames, phase now {p[-1] - p[0]:+.2f} rad, vis {np.median(v):.3f}, "
                      f"max pixel {fr.max()}", flush=True)
        sums[round(time.perf_counter() - t_start)] = csum.copy()
        T, PH, V, TOT = map(np.concatenate, (T, PH, V, TOT))
        np.savez_compressed(base + ".npz", dark=dark, gain=cam.prop(PROP_GAIN), exp_real=cam.prop(PROP_EXPOSURE), t=T, phase=PH, vis=V, total=TOT, raw=raw, fy=fy, fx=fx, fps=fps, exp_ms=exp_ms,
                            sum_t=np.array(list(sums)), sums=np.array(list(sums.values())),
                            **(dict(slide=np.array(lock.log), S=lock.S, a_ref=lock.a_ref, cal_angs=lock.cal['angs'], cal_phase=lock.cal['phase']) if lock else {}))
        print(f"saved {base}.npz: {len(T)} frames over {T[-1] / 60:.1f} min ({len(T) / T[-1]:.0f} fps average)")
    finally:
        cam.close()
        if lock:
            try:
                lock.close()
            except Exception as e:
                print('could not return P.Pos1 to its reference:', e)
    return base + ".npz"


if __name__ == "__main__":
    if sys.argv[1] == "probe":
        probe()
    elif sys.argv[1] == "lock":                                              # lock MIN A_REF [EXP_MS]
        print(run(float(sys.argv[2]), float(sys.argv[4]) if len(sys.argv) > 4 else 5.0, lock=SlideLock(float(sys.argv[3]), float(os.environ.get("LOCK_EVERY", 0)))))
    else:
        print(run(float(sys.argv[2]), float(sys.argv[3]) if len(sys.argv) > 3 else 5.0))
