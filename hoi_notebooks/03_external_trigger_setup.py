# %% [markdown]
# # Stage 4: external (herald) trigger setup and gate-timing verification
#
# Goal (staged plan): wire the idler herald into the camera's external trigger, confirm
# it's actually being recognized (0.5 V threshold), and find the correct gate delay
# using Cameron thesis Sec 3.4's "halving ladder": start with a wide gate (e.g. 100 ns),
# scan delay until a 2D Gaussian blob appears (pins the delay to within the gate width),
# halve the gate width, re-scan a narrower window around the best point, repeat down to
# the final 3 ns coincidence window.
#
# **Physical prerequisite, before running anything below**: the idler herald (APD)
# output must be physically connected to the camera's "Trigger In" BNC on the rear panel.
# pimax4-camera-gotchas item 3b records an entire earlier session's "flat scan, no
# photons" result that turned out to be this cable simply not plugged in -- check it
# before spending time on threshold/delay tuning.
#
# This is iterative and needs you watching each round's plot -- it is NOT meant to run
# top-to-bottom unattended past the first "is anything triggering at all" check.

# %%
import sys, pathlib
REPO_ROOT = pathlib.Path(r"C:\Users\ReschLab\Desktop\HOI_freshstaret")
sys.path.insert(0, str(REPO_ROOT / "src"))

import json
import numpy as np
import camera_control as cc
import scans
from run_logger import log_run

cam = cc.connect_camera()
print(cam.get_device_info())

status = cam.get_attribute_value("Sensor Temperature Status")
print("Cooling status:", status)
if str(status) != "Locked":
    print("NOT LOCKED -- waiting...")
    cc.wait_for_cooling(cam)

params = json.load(open(REPO_ROOT / "config" / "target_parameters.json"))
trig = params["trigger"]
print("Target trigger config:", trig)

# %%
# 2026-09-22: fixed ROI, same as notebooks/02_internal_trigger_check.py -- this script
# never set an ROI at all before, so it was silently using whatever was left over from
# whichever script last touched the camera. Edit CENTER_X/CENTER_Y/ROI_SIZE directly if
# these need to change; no auto-centroid here either (see 02's history for why).
CENTER_X = 704
CENTER_Y = 320
ROI_SIZE = 500

wdet, hdet = cam.get_detector_size()
half = ROI_SIZE // 2
roi_x0 = int(np.clip(CENTER_X - half, 0, wdet - ROI_SIZE))
roi_y0 = int(np.clip(CENTER_Y - half, 0, hdet - ROI_SIZE))
roi_x1, roi_y1 = roi_x0 + ROI_SIZE, roi_y0 + ROI_SIZE
cam.set_roi(roi_x0, roi_x1, roi_y0, roi_y1)
print(f"ROI: {cam.get_roi()} ({ROI_SIZE}x{ROI_SIZE} centered on ({CENTER_X}, {CENTER_Y}))")

# %%
# Configure external triggering with the confirmed-correct threshold (Xu p.33: 0.5V;
# the factory default 1.5V, or anything above ~1V, is too high and the herald pulse is
# never recognized -- see pimax4-camera-gotchas item 8).
EXTERNAL_SETTINGS = {
    "Trigger Source": "External",
    "Trigger Determination": trig["trigger_determination"],
    "Trigger Response": trig["trigger_response"],
    "Trigger Termination": trig["trigger_termination"],
    "Gating Mode": "Repetitive",
    "Enable Intensifier": True,
    "Readout Control Mode": "Frame Transfer",
}
for name, value in EXTERNAL_SETTINGS.items():
    ok, applied = cc.set_enum_attr(cam, name, value)
    print(f"[{'OK' if ok else 'FAIL'}] {name} -> {applied}")

cc.safe_set_attribute_value(cam, "Trigger Threshold", trig["trigger_threshold_v"])
print(f"[OK] Trigger Threshold -> {trig['trigger_threshold_v']} V")
cc.safe_commit_parameters(cam)
print("\nReadback:")
for name in EXTERNAL_SETTINGS:
    print(f"  {name} = {cam.get_attribute_value(name)!r}")
print(f"  Trigger Threshold = {cam.get_attribute_value('Trigger Threshold')!r}")

# %% [markdown]
# ## Step 1: is anything triggering at all?
#
# Wide-open gate (timing doesn't matter yet), moderate gain, short window. The only
# question here is "nonzero frames at a rate consistent with ~15 kHz idler singles" vs
# "camera is deaf" -- NOT delay/timing accuracy yet. Per pimax4-camera-gotchas item 2,
# the FRAME rate is readout-limited (~4.4 Hz) and can't measure the true trigger rate --
# use a real counter/time-tagger on the idler line for that. This step just confirms
# "clearly nonzero and plausible" vs "3 frames in 200s" (the old under-triggering symptom).

# %%
CHECK_GAIN = 500
CHECK_GATE_WIDTH_NS = 100000   # 100 us -- wide, timing doesn't matter for this check
CHECK_ACCUMULATIONS = 200
CHECK_ACQUIRE_S = 300   # 2026-09-22: bumped 10x (was 30) for a lot more frames, same as
                        # notebooks/02_internal_trigger_check.py -- more frames here also
                        # means more chances for real triggering to show up if it's at all
                        # intermittent, not just more statistics.

cc.safe_set_attribute_value(cam, "emICCD Gain", CHECK_GAIN)
cc.safe_set_attribute_value(cam, "Accumulations", CHECK_ACCUMULATIONS)
cc.set_enum_attr(cam, "Photon Detection Mode", "Disabled")  # raw ADU for this check
gate_limits = cc.get_repetitive_gate_constraint(cam)
cc.set_repetitive_gate(cam, delay_ns=int(gate_limits["delay_min_ns"]), width_ns=CHECK_GATE_WIDTH_NS, clip_to=gate_limits)
cc.safe_commit_parameters(cam)

max_possible_frames = int(CHECK_ACQUIRE_S / 0.23)   # ~4.4 Hz readout ceiling, gotcha #2
print(f"Acquiring for {CHECK_ACQUIRE_S}s -- up to ~{max_possible_frames} frames at the "
      f"readout-limited ceiling (fewer if real triggering is slower than that). "
      "This will take a few minutes; let it run.")

accum, n_frames = cc.acquire_sum(cam, CHECK_ACQUIRE_S)
print(f"{n_frames} frame(s) in {CHECK_ACQUIRE_S}s "
      f"({n_frames / CHECK_ACQUIRE_S:.3f} frames/s, each = {CHECK_ACCUMULATIONS} accumulated triggers)")

if n_frames == 0:
    print("\nZERO frames -- the camera is not seeing external triggers at all. Check, in order:")
    print("  1. Is the herald APD output physically connected to the camera's Trigger In BNC?")
    print("     (pimax4-camera-gotchas item 3b -- this was missed for an entire session before.)")
    print("  2. Is the herald actually producing pulses right now (scope the BNC directly)?")
    print("  3. Trigger Determination is 'Rising Edge' -- a NIM-style negative pulse needs 'Falling Edge'.")
    print("  4. Trigger Threshold (0.5V) vs the actual measured pulse amplitude on a scope.")
else:
    implied_min_rate_hz = (n_frames * CHECK_ACCUMULATIONS) / CHECK_ACQUIRE_S
    print(f"\nNonzero triggering confirmed. Implied trigger rate is AT LEAST "
          f"~{implied_min_rate_hz:.0f} Hz (a lower bound only -- readout time between "
          "frames means real triggers arriving during readout aren't counted here).")
    print("Compare against the ~15 kHz idler singles target on your actual counter/tagger.")

log_run(
    stage="external_trigger_check",
    params={"gain": CHECK_GAIN, "accumulations": CHECK_ACCUMULATIONS, "gate_width_ns": CHECK_GATE_WIDTH_NS},
    result={"n_frames": n_frames, "acquire_s": CHECK_ACQUIRE_S},
    notes="Stage 4 step 1: confirm nonzero external triggering before timing/delay work.",
)

# %% [markdown]
# ## Step 2: halving-ladder delay scan, ALL rounds back to back
#
# Only proceed here once Step 1 shows real triggering. Runs every round automatically
# (each centered on the previous round's top blob_score delay, gate halved each time
# down to the final 3 ns) with NO plotting in between -- run the next cell afterward to
# review everything at once.
#
# **2026-09-22: changed from one manual cell per round to a fully automated run.** This
# trusts blob_score to pick each round's center with no human look at the image first --
# faster, but a false peak (hot pixel, noise) could get chased deeper each round
# undetected. Every round's raw images/scores are kept (returned in `ladder_rounds`)
# specifically so you can look back with the next cell and judge by eye whether the
# automated choice actually looks like a real blob before trusting the final delay.
#
# Starting window is the hardware gate-delay floor up to ~150 ns -- generous margin past
# the ~144 ns fiber delay this project's target config uses (30 m fiber, see
# config/target_parameters.json). If your physical fiber length differs, adjust
# DELAY_MAX_NS accordingly.

# %%
SCAN_GAIN = 1000          # LOWER than 9000 for scanning -- gotcha #5: high gain floods
                          # the sensor at a wide scan gate, masking any real delay dependence
DELAY_STEP_NS = 10
ACQUIRE_S_PER_POINT = 60  # 2026-09-22: bumped 3x (was 20) for more frames per delay point --
                          # not 10x like the other cells since this multiplies by every
                          # point in every round (13 points x 60s = ~13 min for round 1 alone)
N_ROUNDS = 6              # gate widths used: 100 -> 50 -> 25 -> 12 -> 6 -> 3 ns (the final
                          # coincidence window) -- 5 rounds would stop at 6ns, one short

gate_limits = cc.get_repetitive_gate_constraint(cam)
DELAY_MIN_NS = gate_limits["delay_min_ns"]
DELAY_MAX_NS = 150

cc.safe_set_attribute_value(cam, "emICCD Gain", SCAN_GAIN)
cc.safe_set_attribute_value(cam, "Accumulations", 500)
cc.safe_commit_parameters(cam)

ladder_rounds = scans.run_halving_ladder(
    cam, gate_limits, delay_min_ns=DELAY_MIN_NS, delay_max_ns=DELAY_MAX_NS,
    delay_step_ns=DELAY_STEP_NS, acquire_s_per_point=ACQUIRE_S_PER_POINT,
    n_rounds=N_ROUNDS, initial_gate_width_ns=100,
)

for r in ladder_rounds:
    log_run(
        stage="delay_scan_round",
        params={"round": r["round"], "delays_ns": r["delays_ns"],
                "gate_width_ns": r["gate_width_ns"], "gain": SCAN_GAIN},
        result={"scores": r["scores"]},
        notes=f"Stage 4 halving-ladder round {r['round']}, gate={r['gate_width_ns']}ns.",
    )
print(f"\nAll {len(ladder_rounds)} round(s) done and logged. Run the next cell to review the plots.")

# %% [markdown]
# ## Step 3: review every round's plots at once
#
# Look at each grid BY EYE -- a real hit looks like a round blob standing out from
# smooth background, not just a slightly brighter panel or a single hot pixel. If the
# later rounds don't look convincing, the ladder may have chased a false peak from an
# earlier round -- check `ladder_rounds[i]["images"]`/`["scores"]` for that round
# directly rather than trusting the last round's answer blindly.

# %%
scans.plot_all_rounds(ladder_rounds)

# %%
# Once satisfied a clean blob is confirmed at the final (smallest) gate width, reset gain and close.
cc.safe_set_attribute_value(cam, "emICCD Gain", 1)
cc.safe_commit_parameters(cam)
cam.close()
print("Gain reset to 1, camera closed.")
