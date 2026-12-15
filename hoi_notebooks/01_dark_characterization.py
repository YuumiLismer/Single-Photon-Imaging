# %% [markdown]
# # Stage 2: safety gain ramp / dark characterization
#
# Goal: characterize dark counts, read noise, and hot pixels at increasing gain steps
# BEFORE approaching the final target of 9000 (see config/target_parameters.json).
# emICCD gain amplifies dark current along with everything else -- jumping straight to
# 9000 with no baseline risks misreading a flooded dark frame as "the intensifier is
# broken" (see pimax4-camera-gotchas memory item 1/5) and stresses the intensifier for
# no reason.
#
# **Before running this: physically block all light from reaching the sensor** (lens
# cap on, or close whatever shutter/iris is in the beam path). This measures DARK counts
# -- if the beam or room light can reach the camera, every step will look "hot" and the
# ramp is meaningless. This is `.py` with `# %%` cells (not `.ipynb`) on purpose -- see
# pimax4-camera-gotchas memory item 12a on notebooks bloating from embedded plot images;
# run it in VS Code's Python Interactive window (persistent kernel, same as a notebook).
#
# This script does NOT run unattended -- watch the printed saturation warnings as it
# runs and stop it (Interrupt) if a step floods unexpectedly at a gain far below 9000.

# %%
import sys, pathlib
REPO_ROOT = pathlib.Path(r"C:\Users\ReschLab\Desktop\HOI_freshstaret")
sys.path.insert(0, str(REPO_ROOT / "src"))

import time
import numpy as np
import matplotlib.pyplot as plt
import camera_control as cc
from run_logger import log_run

cam = cc.connect_camera()
print(cam.get_device_info())

# %%
# Cooling must already be Locked -- dark current is strongly temperature-dependent, and
# a not-yet-cold sensor will look far noisier than it will once settled (gotcha #1).
status = cam.get_attribute_value("Sensor Temperature Status")
temp = cam.get_attribute_value("Sensor Temperature Reading")
print(f"Sensor: {temp:.1f} C, status={status!r}")
if str(status) != "Locked":
    print("NOT LOCKED -- waiting for cooling before proceeding (up to 30 min)...")
    cc.wait_for_cooling(cam)
else:
    print("Already locked, proceeding.")

# %%
# Baseline configuration for the ramp: internal trigger (no external herald needed for
# a dark measurement), Photon Detection Mode = Disabled so we see raw ADU counts (not
# thresholded photon events) -- we want the actual noise floor shape, not a pre-tuned
# threshold's pass/fail count. Gate width and trigger frequency are similar to the
# internal-trigger sanity check that was already confirmed working
# (Documents/tristan_HOI/tristan_singlephotonCalibration.py, "Internal-trigger sanity
# check" cell) -- reused here rather than guessed.
GATE_WIDTH_NS = 1000
TRIGGER_HZ = 1000.0
ACCUMULATIONS = 1000
ACQUIRE_S_PER_STEP = 10
SATURATION_ADU = 60000          # near the 16-bit ceiling (65535) -- bail out of a step early if hit
HOT_PIXEL_SIGMA = 5             # a pixel is "hot" if it's this many std devs above the frame mean

# Safety ramp: start near the gain floor, step up toward the 9000 target. Not linear --
# finer steps near the top, where dark-current growth accelerates.
GAIN_STEPS = [1, 10, 50, 100, 300, 600, 1000, 2000, 3500, 5000, 7000, 9000]

BASE_SETTINGS = {
    "Trigger Source": "Internal",
    "Trigger Frequency": TRIGGER_HZ,
    "Gating Mode": "Repetitive",
    "Enable Intensifier": True,
    "Photon Detection Mode": "Disabled",
    "Accumulations": ACCUMULATIONS,
    "Readout Control Mode": "Frame Transfer",
}

print("Applying base configuration...")
for name, value in BASE_SETTINGS.items():
    if isinstance(value, str):
        ok, applied = cc.set_enum_attr(cam, name, value)
        print(f"[{'OK' if ok else 'FAIL'}] {name} -> {applied}")
    else:
        cc.safe_set_attribute_value(cam, name, value)
        print(f"[OK] {name} -> {value}")

gate_limits = cc.get_repetitive_gate_constraint(cam)
cc.set_repetitive_gate(cam, delay_ns=int(gate_limits["delay_min_ns"]), width_ns=GATE_WIDTH_NS, clip_to=gate_limits)
cc.safe_commit_parameters(cam)
print("Base configuration applied.")

# %%
def analyze_dark_frame(img, hot_sigma=HOT_PIXEL_SIGMA):
    """Summary stats for one accumulated dark frame."""
    mean = float(img.mean())
    std = float(img.std())
    hot_mask = img > (mean + hot_sigma * std)
    return {
        "mean": mean,
        "std": std,
        "max": float(img.max()),
        "hot_pixel_frac": float(hot_mask.sum()) / img.size,
        "saturated_frac": float((img > SATURATION_ADU).sum()) / img.size,
    }


results = []  # (gain, stats_dict, n_frames)

print(f"Ramping gain: {GAIN_STEPS}")
print('_' * 80)

for gain in GAIN_STEPS:
    cc.safe_set_attribute_value(cam, "emICCD Gain", gain)
    cc.safe_commit_parameters(cam)

    accum, n_frames = cc.acquire_sum(cam, ACQUIRE_S_PER_STEP)
    if accum is None or n_frames == 0:
        print(f"gain={gain:5d}: NO FRAMES -- check internal trigger is actually running")
        results.append((gain, None, 0))
        continue

    per_frame = accum / n_frames  # average out accumulation count so gains are comparable
    stats = analyze_dark_frame(per_frame)
    results.append((gain, stats, n_frames))

    log_run(
        stage="dark_characterization",
        params={"emICCD_gain": gain, "gate_width_ns": GATE_WIDTH_NS,
                "accumulations": ACCUMULATIONS, "trigger_hz": TRIGGER_HZ},
        result={**stats, "n_frames": n_frames},
        notes="Stage 2 safety ramp point.",
    )

    flag = ""
    if stats["saturated_frac"] > 0.02:
        flag = "  *** >2% pixels saturated -- consider stopping the ramp here ***"
    print(f"gain={gain:5d}: {n_frames} frame(s), mean={stats['mean']:8.1f}, "
          f"std={stats['std']:7.1f}, max={stats['max']:8.1f}, "
          f"hot_frac={stats['hot_pixel_frac']*100:.2f}%, sat_frac={stats['saturated_frac']*100:.2f}%{flag}")
    if flag:
        print("Stopping ramp early -- inspect the plot below before deciding whether to continue by hand.")
        break

# %%
valid = [(g, s, n) for g, s, n in results if s is not None]
gains = [g for g, s, n in valid]
means = [s["mean"] for g, s, n in valid]
stds = [s["std"] for g, s, n in valid]
hot_fracs = [s["hot_pixel_frac"] * 100 for g, s, n in valid]

fig, axes = plt.subplots(1, 2, figsize=(11, 4))
axes[0].plot(gains, means, "o-", label="mean")
axes[0].plot(gains, stds, "s-", label="std")
axes[0].set_xlabel("emICCD Gain")
axes[0].set_ylabel("Dark level (ADU, per accumulated frame)")
axes[0].set_yscale("log")
axes[0].legend()
axes[0].set_title("Dark level vs gain")
axes[0].grid(alpha=0.3, which="both")

axes[1].plot(gains, hot_fracs, "o-", color="firebrick")
axes[1].set_xlabel("emICCD Gain")
axes[1].set_ylabel("Hot pixel fraction (%)")
axes[1].set_title(f"Pixels > mean + {HOT_PIXEL_SIGMA} sigma")
axes[1].grid(alpha=0.3)

plt.tight_layout()
plt.show()

print("\nRead this before touching the real acquisition:")
print("- Dark mean/std should rise roughly with gain but stay well below saturation")
print("  until close to 9000. A jump far earlier means either stray light is reaching")
print("  the sensor (check the lens cap / beam block) or the intensifier is behaving")
print("  unexpectedly at that gain -- do not proceed past that gain until understood.")
print("- Hot-pixel fraction climbing steeply flags specific pixels to mask out later")
print("  (see pimax4-camera-gotchas item 1) rather than trusting every pixel equally.")

# %%
# Reset to a safe idle state before closing.
cc.safe_set_attribute_value(cam, "emICCD Gain", 1)
cc.safe_commit_parameters(cam)
cam.close()
print("Gain reset to 1, camera closed.")
