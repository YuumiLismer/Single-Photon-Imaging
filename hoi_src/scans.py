"""
Delay-scan / blob-scoring helpers for finding the correct external-trigger gate delay
(the "halving ladder" method, Cameron thesis Sec 3.4, p.102-103: start with a wide gate,
scan delay until a 2D Gaussian appears, halve the gate, re-scan narrower, repeat down to
the 3 ns coincidence window).

Ported from the hardware-validated `Documents/tristan_HOI/tristan_singlephotonCalibration.py`
(delay scan #1/#2 + plot_delay_scan + blob score), not re-derived -- see
pimax4-camera-gotchas project memory for the debugging history behind these choices
(especially: summed total intensity is a poor delay-scan metric on its own, dominated by
the electronic pedestal -- the blob score below is what actually finds a localized spot).
"""

import numpy as np
import matplotlib.pyplot as plt

import camera_control as cc


def remove_column_banding(img):
    """Subtract each column's own median from itself, removing vertical column-to-column
    striping -- a common CCD/EMCCD readout artifact (e.g. from multiple parallel output
    amplifiers reading alternating columns) that is completely independent of gate delay.

    2026-09-22: added after a live delay scan converged, over 6 rounds, on a "signal"
    that turned out to be exactly this striping -- blob_score (below) can't tell a bright
    COLUMN standing out from a locally-smoothed background apart from a real bright SPOT,
    since both look like localized contrast to that metric. The scan's final answer
    (~166 ns) was also well outside the ~95 ns physical delay ceiling established for this
    rig in an earlier session (see pimax4-camera-gotchas item 12), which was the tell that
    something had gone wrong. Column-correcting before scoring removes this specific false
    signal without touching genuine spatial structure (a real blob isn't column-aligned).
    """
    img = np.asarray(img, dtype=np.float64)
    col_medians = np.median(img, axis=0, keepdims=True)
    return img - col_medians


def blob_score(img, box=None, column_correct=True):
    """How much does `img` look like a localized bright blob standing out from a smooth
    background, vs. just uniformly bright/vignetted (or column-banded)? Subtracts a
    box-blurred local baseline (cancels vignetting) via a cumulative-sum box filter, then
    reports the brightest residual pixel in units of the residual's own noise (std). A
    flat, vignette-only, or column-banded image scores low; a real localized spot scores
    high.

    `box` defaults to 3/4 of the image's smaller dimension if not given. `column_correct`
    (default True) removes vertical column-to-column striping first (see
    remove_column_banding) -- turn off only if you specifically want the raw,
    uncorrected score for comparison.
    """
    img = np.asarray(img, dtype=np.float64)
    if column_correct:
        img = remove_column_banding(img)
    h, w = img.shape
    if box is None:
        box = 3 * min(h, w) // 4
    box = max(int(box), 3)

    pad = box // 2
    padded = np.pad(img, pad, mode="edge")
    csum = np.cumsum(np.cumsum(padded, axis=0), axis=1)
    csum = np.pad(csum, ((1, 0), (1, 0)), mode="constant")
    total = (csum[box:box + h, box:box + w] - csum[0:h, box:box + w]
             - csum[box:box + h, 0:w] + csum[0:h, 0:w])
    smooth = total / (box * box)
    residual = img - smooth
    sigma = residual.std()
    return float(residual.max() / sigma) if sigma > 0 else 0.0


def run_delay_scan(cam, delays_ns, gate_width_ns, acquire_s_per_point, gate_limits=None):
    """Sweep the Repetitive Gate delay at a fixed width, acquiring `acquire_s_per_point`
    seconds at each point. Returns (images, counts) where images[i] is the summed frame
    (or None if that point failed) and counts[i] is (n_frames, total_summed_intensity).

    Does NOT change any other camera setting -- set gain/threshold/trigger/ROI etc.
    before calling this. Tolerates the occasional buffer-sequence hiccup (see
    camera_control.acquire_sum) but does not change threshold or ROI mid-scan.
    """
    images, counts = [], []
    for delay_ns in delays_ns:
        d = int(delay_ns)
        cc.set_repetitive_gate(cam, delay_ns=d, width_ns=int(gate_width_ns), clip_to=gate_limits)
        cc.safe_commit_parameters(cam)
        accum, n_frames = cc.acquire_sum(cam, acquire_s_per_point)
        total = float(accum.sum()) if accum is not None else 0.0
        score = blob_score(accum) if accum is not None else 0.0
        images.append(accum)
        counts.append((n_frames, total))
        # blob_score is the metric that actually matters (a localized bright spot
        # standing out from local background) -- print it live, not just summed
        # intensity, which is dominated by the constant pedestal/dark background and
        # barely moves even when a real gated signal turns on or off (see
        # pimax4-camera-gotchas item 4). Kept "sum" in the line for reference only.
        print(f"delay={delay_ns:8.1f} ns: {n_frames:4d} frame(s), "
              f"blob_score = {score:7.1f}   (sum = {total:.0f})")
    return images, counts


def plot_delay_scan(delays_ns, images, counts, title_suffix=""):
    """Grid of per-delay images + blob score, plus the secondary total-intensity curve.
    Returns the list of (delay_ns, score) for successful points, ranked highest score
    first -- score is the primary signal (a real hit is a localized spot, not just a
    brighter overall frame); total intensity is a secondary/backup check only (it's
    dominated by the electronic pedestal, see pimax4-camera-gotchas item 4).
    """
    n = len(delays_ns)
    ncols = int(np.ceil(np.sqrt(n)))
    nrows = int(np.ceil(n / ncols))

    fig, axes = plt.subplots(nrows, ncols, figsize=(2.6 * ncols, 2.6 * nrows))
    axes = np.atleast_1d(axes).ravel()

    valid_imgs = [im for im in images if im is not None]
    vmin = min((im.min() for im in valid_imgs), default=0)
    all_vals = np.concatenate([im.ravel() for im in valid_imgs]) if valid_imgs else np.array([0.0])
    vmax = float(np.percentile(all_vals, 99.5))

    scores = []
    for i in range(len(axes)):
        ax = axes[i]
        ax.axis("off")
        if i >= n:
            continue
        delay_ns, img, (n_frames, total) = delays_ns[i], images[i], counts[i]
        if img is None or n_frames == 0:
            ax.text(0.5, 0.5, "failed", ha="center", va="center", fontsize=8)
            continue
        score = blob_score(img)
        scores.append((delay_ns, score))
        ax.imshow(img, cmap="hot", vmin=vmin, vmax=vmax)
        ax.set_title(f"{delay_ns} ns  score={score:.1f}\n{n_frames}f, sum={total:.0f}", fontsize=7)

    fig.suptitle(f"Look for a Gaussian blob, not just a bright panel overall {title_suffix}")
    plt.tight_layout()
    plt.show()

    scores_sorted = sorted(scores, key=lambda t: -t[1])
    if scores_sorted:
        print("Ranked by blob score (higher = more likely a real localized spot):")
        for delay_ns, score in scores_sorted[:8]:
            print(f"  {delay_ns:8.1f} ns:  score = {score:.1f}")
    else:
        print("No successful acquisitions to score.")

    totals = [t for _, t in counts]
    plt.figure(figsize=(7, 3))
    plt.plot(delays_ns, totals, "o-")
    plt.xlabel("Gate delay (ns)")
    plt.ylabel("Summed intensity (all frames) -- secondary check only")
    plt.title(f"Secondary check: total intensity vs delay {title_suffix}")
    plt.grid(alpha=0.3)
    plt.show()

    return scores_sorted


def run_halving_ladder(cam, gate_limits, delay_min_ns, delay_max_ns, delay_step_ns,
                        acquire_s_per_point, n_rounds, initial_gate_width_ns=100,
                        half_range_factor=1.5, min_gate_width_ns=3):
    """Run up to `n_rounds` of Cameron's halving-ladder delay scan back to back, with NO
    plotting in between -- call plot_all_rounds() on the result afterward to review
    everything at once. Each round after the first is automatically centered on the
    PREVIOUS round's top blob_score delay, with the gate width halved (floored at
    `min_gate_width_ns`, the final 3ns coincidence window) and the scan range narrowed to
    +/- half_range_factor * gate_width around that center.

    2026-09-22: this trusts blob_score to pick each round's center with no human look at
    the image in between -- faster, but a false peak (hot pixel, noise fluctuation) could
    get chased deeper each round undetected. Every round's raw images are kept in the
    returned list specifically so you can look back with plot_all_rounds() and judge by
    eye whether the automated choice actually looks like a real blob before trusting it,
    rather than being forced to accept it round by round as it happens.

    Returns a list of round dicts: {round, gate_width_ns, delays_ns, images, counts, scores}.
    Stops early (fewer than n_rounds) if a round gets zero successful points, or once
    min_gate_width_ns is reached.
    """
    rounds = []
    gate_width_ns = initial_gate_width_ns
    delays_ns = list(np.arange(delay_min_ns, delay_max_ns + delay_step_ns / 2, delay_step_ns))
    center = None

    for i in range(n_rounds):
        if center is not None:
            half_range = max(gate_width_ns * half_range_factor, delay_step_ns)
            delays_ns = list(np.arange(center - half_range, center + half_range + delay_step_ns / 2, delay_step_ns))
            delays_ns = [d for d in delays_ns if d >= gate_limits["delay_min_ns"]]

        print(f"\n=== Round {i + 1}/{n_rounds}: gate={gate_width_ns}ns, {len(delays_ns)} points ===")
        images, counts = run_delay_scan(cam, delays_ns, gate_width_ns, acquire_s_per_point, gate_limits)
        scores = sorted(
            ((d, blob_score(im)) for d, im in zip(delays_ns, images) if im is not None),
            key=lambda t: -t[1],
        )
        rounds.append({
            "round": i + 1, "gate_width_ns": gate_width_ns,
            "delays_ns": delays_ns, "images": images, "counts": counts, "scores": scores,
        })

        if not scores:
            print("No successful points this round -- stopping ladder early.")
            break
        center = scores[0][0]
        if gate_width_ns <= min_gate_width_ns:
            print(f"Reached minimum gate width ({min_gate_width_ns}ns) -- stopping ladder.")
            break
        gate_width_ns = max(gate_width_ns // 2, min_gate_width_ns)

    return rounds


def plot_all_rounds(rounds):
    """Plot every round from run_halving_ladder() one at a time, all at once, instead of
    pausing after each round while it was running. Returns nothing -- look at the plots
    and the printed ranked scores for each round to judge whether to trust the ladder's
    automated choices or override by hand from an earlier round's raw images."""
    for r in rounds:
        print(f"\n--- Round {r['round']}: gate={r['gate_width_ns']}ns, "
              f"{len(r['delays_ns'])} points ---")
        plot_delay_scan(r["delays_ns"], r["images"], r["counts"],
                         title_suffix=f"(round {r['round']}, gate={r['gate_width_ns']}ns)")
