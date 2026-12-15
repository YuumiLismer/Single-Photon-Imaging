"""One quick stage-T scan, sinusoid fit, park at mid-fringe (rising side, nearest the scan centre)."""
import sys, time
import numpy as np
sys.path.insert(0, r"C:\Users\ReschLab\Single-Photon-Imaging")


def scan(x, sc, lo=11.9, hi=12.7, step=0.02):
    xs = np.round(np.arange(lo, hi + step / 2, step), 4); v = []
    x.query(f"GroupMoveAbsolute(T.Pos,{lo})")
    for p in xs:
        x.query(f"GroupMoveAbsolute(T.Pos,{p})"); sc.mv(); v.append(sc.mv())
    return xs, np.array(v)


def fit(xs, v, lmin=0.15, lmax=0.8):
    """V = c + A cos(2 pi x / L + phi); best L in lmin..lmax mm by least squares"""
    ok = np.isfinite(v); xs, v = xs[ok], v[ok]; best = None
    for L in np.arange(lmin, lmax, 0.002):
        M = np.c_[np.ones_like(xs), np.cos(2 * np.pi * xs / L), np.sin(2 * np.pi * xs / L)]
        coef, res, *_ = np.linalg.lstsq(M, v, rcond=None)
        r = np.sum((M @ coef - v) ** 2)
        if best is None or r < best[0]:
            best = (r, L, coef)
    r, L, (c, a, b) = best
    A, phi = np.hypot(a, b), np.arctan2(-b, a)            # a cos + b sin = A cos(theta + phi)
    return dict(L=L, c=c, A=A, phi=phi, rms=np.sqrt(r / len(v)))


def mid_point(f, centre):
    """x where 2 pi x/L + phi = -pi/2 (mod 2 pi): rising through the mean, nearest the centre"""
    k = 2 * np.pi / f["L"]
    x0 = (-np.pi / 2 - f["phi"]) / k
    return x0 + f["L"] * np.round((centre - x0) / f["L"])
