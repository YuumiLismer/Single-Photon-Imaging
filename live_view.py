"""
live_view.py -- live full-frame view from the PI-MAX4 for aligning the camera / imaging optics with
the room lights on. Internal trigger, emICCD gain 1, short gates; the exposure starts at the minimum
and only grows when you ask.

    python live_view.py                    # gate 3 ns, 1 accumulation to start
    python live_view.py --gate 50 --acc 10

Keys (click the window first):
    +  / -     gate width x2 / /2  (3 ns .. 10 us)
    ]  / [     accumulations x2 / /2  (each readout sums this many gates; capped at ~0.5 s per readout)
    c          contrast: auto (1st-99.9th percentile of the visible area) <-> frozen
    z          zoom onto the bright region (e.g. the beam circles); press again to re-centre on it
    t          follow the beams on/off: re-centre whenever they drift near the edge of the view (--follow starts it on)
    f          full frame (stops following)
    (the toolbar magnifier also zooms; contrast follows whatever area is visible)
    s          save the current frame (.npy + .png) to a live_view experiment folder
    q          quit (camera goes to gain 1, intensifier off, closed)

Light safety: if more than 25 pixels saturate (a focused spot counts), the exposure is halved; if that happens
at the shortest gate and 1 accumulation, the intensifier is switched off and the program stops.
Close the notebook's camera first (only one program can hold the camera).
"""

import argparse
import pathlib
import sys
import time

import numpy as np
import matplotlib
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import hoi_troubleshoot as ht

SAT_ADU = 60_000
TRIGGER_HZ = 10_000                       # internal gate rate: accumulations / 10 kHz = gate time per readout
MAX_ACC = TRIGGER_HZ // 2                 # <= ~0.5 s of gates per readout


def find_beams(img, b=8):
    """(x0, x1, y0, y1) box around the beams on a b x b median-binned image (ignores hot pixels), or None."""
    sm = img[:img.shape[0] // b * b, :img.shape[1] // b * b]
    sm = np.median(sm.reshape(sm.shape[0] // b, b, sm.shape[1] // b, b).swapaxes(1, 2).reshape(
        sm.shape[0] // b, sm.shape[1] // b, b * b), axis=2)
    bg = np.median(sm)
    noise = 1.4826 * np.median(np.abs(sm - bg))
    peak = sm.max()
    ys, xs = np.nonzero(sm > bg + 0.15 * (peak - bg))
    if peak - bg <= 10 * max(noise, 1) or not len(xs):
        return None
    return xs.min() * b, (xs.max() + 1) * b, ys.min() * b, (ys.max() + 1) * b


def show_box(ax, box, min_half=40):
    x0, x1, y0, y1 = box
    half = max(0.65 * max(x1 - x0, y1 - y0), min_half)
    cx, cy = (x0 + x1) / 2, (y0 + y1) / 2
    ax.set_xlim(cx - half, cx + half); ax.set_ylim(cy + half, cy - half)


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--gate", type=float, default=3.0, help="starting gate width (ns)")
    p.add_argument("--acc", type=int, default=1, help="starting accumulations per readout")
    p.add_argument("--gain", type=int, default=1, help="emICCD gain (default 1 for lights-on)")
    p.add_argument("--zoom", action="store_true", help="zoom onto the bright region on the first frame")
    p.add_argument("--follow", action="store_true", help="keep the beams in view: re-centre when they drift out")
    p.add_argument("--dump", help="also write the latest frame to this .npy every ~2 s (for another program to read)")
    p.add_argument("--view", type=float, nargs=4, metavar=("X0", "X1", "Y0", "Y1"),
                   help="start zoomed on this box (px)")
    p.add_argument("--spot", type=float, nargs=2, default=(501, 454), help="mark this pixel (old signal spot)")
    a = p.parse_args(argv)
    import camera_control as cc

    st = dict(gate=float(np.clip(a.gate, 3, 10_000)), acc=int(np.clip(a.acc, 1, MAX_ACC)),
              auto=True, dirty=True, quit=False, save=False, zoom=a.zoom, full=False, follow=a.follow)
    cam, limits = ht.open_camera()
    w_min = max(3.0, float(limits["width_min_ns"]))
    base = {**ht.DEFAULT_SETTINGS, "label": "live_view", "gain": a.gain, "trigger_source": "Internal",
            "internal_trigger_hz": TRIGGER_HZ, "gate_delay_ns": 100.0, "photon_mode": "Disabled"}

    def apply():
        try:
            cam.stop_acquisition()
        except Exception:
            pass
        st["gate"] = float(np.clip(st["gate"], w_min, 10_000))
        st["acc"] = int(np.clip(st["acc"], 1, MAX_ACC))
        ht.configure(cam, {**base, "gate_width_ns": st["gate"], "accumulations": st["acc"]}, verbose=False)
        cam.start_acquisition()
        st["dirty"] = False

    def on_key(ev):
        k = ev.key
        if k in ("+", "="):
            st["gate"] *= 2; st["dirty"] = True
        elif k in ("-", "_"):
            st["gate"] /= 2; st["dirty"] = True
        elif k == "]":
            st["acc"] *= 2; st["dirty"] = True
        elif k == "[":
            st["acc"] //= 2; st["dirty"] = True
        elif k == "c":
            st["auto"] = not st["auto"]
        elif k == "s":
            st["save"] = True
        elif k == "z":
            st["zoom"] = True
        elif k == "f":
            st["full"] = True; st["follow"] = False
        elif k == "t":
            st["follow"] = not st["follow"]
            print("follow", "on" if st["follow"] else "off", flush=True)
        elif k in ("q", "escape"):
            st["quit"] = True

    plt.ion()
    fig, ax = plt.subplots(figsize=(9.5, 9))
    fig.canvas.mpl_connect("key_press_event", on_key)
    fig.canvas.mpl_connect("close_event", lambda ev: st.update(quit=True))
    from matplotlib.widgets import Button
    fig.subplots_adjust(bottom=0.12)
    b_full = Button(fig.add_axes([0.25, 0.015, 0.22, 0.045]), "Full view (f)")
    b_full.on_clicked(lambda ev: st.update(full=True, follow=False))
    b_zoom = Button(fig.add_axes([0.53, 0.015, 0.22, 0.045]), "Zoom to beams (z)")
    b_zoom.on_clicked(lambda ev: st.update(zoom=True))
    im = ax.imshow(np.zeros((1024, 1024)), cmap="gray", origin="upper", interpolation="nearest")
    ax.plot(*a.spot, "+", color="cyan", ms=18, mew=1.5)
    if a.view:
        show_box(ax, a.view)
    ax.set_xlabel("x (px)   keys: +/- gate, ]/[ acc, z zoom to beam, t follow, f full, c contrast, s save, q quit")
    ax.set_ylabel("y (px)")
    save_dir = None
    t_dump = 0.0
    n, t_last = 0, time.time()
    try:
        while not st["quit"]:
            if st["dirty"]:
                apply()
            if not cc.poll_frame(cam, 0.2):
                plt.pause(0.01)
                continue
            frames = cam.read_multiple_images()
            if not frames:
                continue
            img = np.asarray(frames[-1], dtype=float)
            n += 1
            n_sat = int(np.count_nonzero(img >= SAT_ADU))
            sat = n_sat / img.size
            if n_sat > 25:                                      # too bright (even a small focused spot): back off first
                if st["gate"] <= w_min * 1.01 and st["acc"] <= 1:
                    print(f"SATURATING ({100 * sat:.2f}% of pixels) at the shortest exposure: "
                          "intensifier off, stopping. Dim the lights or cap the lens.")
                    break
                if st["acc"] > 1:
                    st["acc"] //= 2
                else:
                    st["gate"] /= 2
                st["dirty"] = True
                print(f"saturation {100 * sat:.2f}%: exposure reduced", flush=True)
            if st["zoom"]:
                box = find_beams(img)
                if box:
                    show_box(ax, box)
                    print(f"zoom: beams in x {box[0]}-{box[1]}, y {box[2]}-{box[3]}", flush=True)
                else:
                    print("zoom: no bright region found", flush=True)
                st["zoom"] = False
            elif st["follow"] and n % 3 == 0:                  # pan (same zoom) when the beams' centre is far off-centre
                box = find_beams(img)
                (xa, xb), (yb, ya) = ax.get_xlim(), ax.get_ylim()
                half = (xb - xa) / 2
                if box and box[1] - box[0] < 3 * half and box[3] - box[2] < 3 * half:   # ignore whole-chip light
                    bx, by = (box[0] + box[1]) / 2, (box[2] + box[3]) / 2
                    if abs(bx - (xa + xb) / 2) > 0.3 * half or abs(by - (ya + yb) / 2) > 0.3 * half:
                        ax.set_xlim(bx - half, bx + half); ax.set_ylim(by + half, by - half)
                        print(f"follow: beams moved to x {bx:.0f}, y {by:.0f}", flush=True)
            if st["full"]:
                ax.set_xlim(-0.5, img.shape[1] - 0.5); ax.set_ylim(img.shape[0] - 0.5, -0.5); st["full"] = False
            if st["auto"]:
                (xa, xb), (yb, ya) = ax.get_xlim(), ax.get_ylim()
                view = img[max(int(ya), 0):max(int(np.ceil(yb)), 1), max(int(xa), 0):max(int(np.ceil(xb)), 1)]
                lo, hi = np.percentile(view if view.size > 100 else img, [1, 99.9])
                im.set_clim(lo, max(hi, lo + 1))
            im.set_data(img)
            now = time.time()
            fps, t_last = 1 / max(now - t_last, 1e-3), now
            ax.set_title(f"LIVE  gain {a.gain}  gate {ht.fmt_ns(st['gate'])} x {st['acc']} acc  |  "
                         f"median {np.median(img):.0f}  max {img.max():.0f} ADU  sat {100 * sat:.3f}%  |  "
                         f"{fps:.1f} fps  contrast {'auto' if st['auto'] else 'frozen'}", fontsize=9)
            if a.dump and now - t_dump > 2:
                tmp = a.dump + ".tmp.npy"
                try:
                    np.save(tmp, img)
                    pathlib.Path(tmp).replace(a.dump)
                    t_dump = now
                except OSError:                                # the reader has it open (Windows): try next frame
                    pass
            if st["save"]:
                if save_dir is None:
                    save_dir = ht.new_experiment("live_view") / "figures"
                    save_dir.mkdir(parents=True, exist_ok=True)
                stem = save_dir / f"live_{time.strftime('%H%M%S')}"
                np.save(stem.with_suffix(".npy"), img)
                fig.savefig(stem.with_suffix(".png"), dpi=110)
                print("saved", stem.with_suffix(".png"), flush=True)
                st["save"] = False
            plt.pause(0.01)
    finally:
        try:
            cam.stop_acquisition()
        except Exception:
            pass
        ht.shutdown(cam)
        plt.close("all")


if __name__ == "__main__":
    main()
