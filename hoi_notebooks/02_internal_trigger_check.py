# %% [markdown]
# # Stage 3: internal-trigger sanity check, fixed ROI
#
# Goal (per the staged plan): confirm the camera actually sees light end-to-end
# (sensor + intensifier + gating + readout all work) using an ordinary internal trigger
# -- no APD, no herald, no fiber delay involved.
#
# **2026-09-22: ROI center fixed by hand at (704, 320)** instead of auto-detected from a
# full-frame centroid -- the auto-centroid kept landing suspiciously close to the sensor's
# geometric center (512, 512) across five separate runs, which looked more like broad/
# uniform illumination than a real localized beam. Skipping that step; if (704, 320) is
# wrong, edit CENTER_X/CENTER_Y below directly rather than re-adding auto-detection.

# %%
import sys, pathlib
REPO_ROOT = pathlib.Path(r"C:\Users\ReschLab\Desktop\HOI_freshstaret")
sys.path.insert(0, str(REPO_ROOT / "src"))

import numpy as np
import matplotlib.pyplot as plt
import camera_control as cc
from run_logger import log_run

cam = cc.connect_camera()
print(cam.get_device_info())

status = cam.get_attribute_value("Sensor Temperature Status")
print("Cooling status:", status)
if str(status) != "Locked":
    print("NOT LOCKED -- waiting...")
    cc.wait_for_cooling(cam)

# %%
TEST_GAIN = 9000
TRIGGER_HZ = 1000.0
GATE_WIDTH_NS = 100000   # 100 us -- wide open, timing doesn't matter with internal trigger
ACCUMULATIONS = 5000
ACQUIRE_S = 300          # 2026-09-22: bumped 10x (was 30) for a lot more frames -- each
                         # frame needs >= ACCUMULATIONS/TRIGGER_HZ = 5s of triggering plus
                         # ~0.2s readout, so 30s only ever gave ~5-6 frames. 300s should
                         # give roughly 55-60. Raise TRIGGER_HZ instead/also if you want
                         # more frames without waiting longer (shrinks the 5s-per-frame
                         # floor), but that's untested at higher rates on this camera.
SATURATION_ADU = 60000

CENTER_X = 704
CENTER_Y = 320
ROI_SIZE = 500

wdet, hdet = cam.get_detector_size()
half = ROI_SIZE // 2
x0 = int(np.clip(CENTER_X - half, 0, wdet - ROI_SIZE))
y0 = int(np.clip(CENTER_Y - half, 0, hdet - ROI_SIZE))
x1, y1 = x0 + ROI_SIZE, y0 + ROI_SIZE

cam.set_roi(x0, x1, y0, y1)
print(f"ROI: {cam.get_roi()} ({ROI_SIZE}x{ROI_SIZE} centered on ({CENTER_X}, {CENTER_Y}))")

SETTINGS = {
    "Trigger Source": "Internal",
    "Trigger Frequency": TRIGGER_HZ,
    "Gating Mode": "Repetitive",
    "Enable Intensifier": True,
    "Photon Detection Mode": "Disabled",   # raw ADU -- we want to SEE the beam, not count photons yet
    "Accumulations": ACCUMULATIONS,
    "Readout Control Mode": "Frame Transfer",
    "emICCD Gain": TEST_GAIN,
}
print("Applying configuration...")
for name, value in SETTINGS.items():
    if isinstance(value, str):
        ok, applied = cc.set_enum_attr(cam, name, value)
        print(f"[{'OK' if ok else 'FAIL'}] {name} -> {applied}")
    else:
        cc.safe_set_attribute_value(cam, name, value)
        print(f"[OK] {name} -> {value}")

gate_limits = cc.get_repetitive_gate_constraint(cam)
cc.set_repetitive_gate(cam, delay_ns=int(gate_limits["delay_min_ns"]), width_ns=GATE_WIDTH_NS, clip_to=gate_limits)
cc.safe_commit_parameters(cam)
print("Applied. Make sure the single-photon source is actually reaching the sensor now.")

# %%
est_frame_time_s = ACCUMULATIONS / TRIGGER_HZ + 0.2   # +readout overhead, see gotcha #2
est_n_frames = int(ACQUIRE_S / est_frame_time_s)
print(f"Acquiring for {ACQUIRE_S}s -- expect roughly {est_n_frames} frames "
      f"(~{est_frame_time_s:.1f}s each). This will take a few minutes; let it run.")

accum, n_frames = cc.acquire_sum(cam, ACQUIRE_S)
if accum is None or n_frames == 0:
    raise RuntimeError("No frames captured at all -- internal triggering isn't engaging. "
                        "Check Trigger Source/Frequency and Enable Intensifier above.")

sat_frac = float((accum / n_frames > SATURATION_ADU).sum()) / accum.size
print(f"{n_frames} frame(s), sum={accum.sum():.0f}, mean/frame={accum.mean()/n_frames:.1f}, "
      f"saturated_frac={sat_frac*100:.2f}%")
if sat_frac > 0.02:
    print("WARNING: >2% saturated -- lower TEST_GAIN or dim the light source and re-run this cell.")

plt.figure(figsize=(5, 5))
plt.imshow(accum, cmap="hot")
plt.colorbar(label="summed counts")
plt.title(f"{ROI_SIZE}x{ROI_SIZE} ROI @ ({CENTER_X},{CENTER_Y}) -- {n_frames} frames")
plt.show()

edge_frac = (accum[0, :].sum() + accum[-1, :].sum() +
             accum[:, 0].sum() + accum[:, -1].sum()) / accum.sum()
print(f"Fraction of counts on the ROI's outer edge: {edge_frac*100:.2f}%")

log_run(
    stage="internal_trigger_check_fixed_roi",
    params={"emICCD_gain": TEST_GAIN, "gate_width_ns": GATE_WIDTH_NS,
            "accumulations": ACCUMULATIONS, "roi": [x0, x1, y0, y1]},
    result={"n_frames": n_frames, "sum": float(accum.sum()),
            "saturated_frac": sat_frac, "edge_frac": float(edge_frac)},
    notes=f"Stage 3: fixed ROI centered on ({CENTER_X},{CENTER_Y}), no auto-centroid.",
)

# %%
cc.safe_set_attribute_value(cam, "emICCD Gain", 1)
cc.safe_commit_parameters(cam)
cam.close()
print("Gain reset to 1, camera closed.")
