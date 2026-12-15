"""
PI-MAX4 emICCD camera control helpers, via pylablib's PICam wrapper.

This module consolidates the hardware-specific fixes found while debugging the camera in
Documents/tristan_HOI/tristan_singlephotonCalibration.py (2026-09). pylablib 1.4.4 has real
gaps for this camera -- most importantly, it cannot set/get "Pulse"-type parameters
(Repetitive Gate) through its normal attribute interface at all, and it has two separate
timing-race bugs around start/stop of acquisition. Every function here exists because of a
specific confirmed hardware bug; see the project memory (pimax4-camera-gotchas) for the
full debugging history of each one.

Typical use:

    from camera_control import connect_camera, safe_set_attribute_value, safe_commit_parameters
    from camera_control import set_repetitive_gate, get_repetitive_gate_constraint

    cam = connect_camera()
    gate_limits = get_repetitive_gate_constraint(cam)
    safe_set_attribute_value(cam, "emICCD Gain", 1000)
    set_repetitive_gate(cam, delay_ns=60, width_ns=100, clip_to=gate_limits)
    safe_commit_parameters(cam)
"""

import time
import types
import ctypes

import numpy as np
from pylablib.devices import PrincetonInstruments as PI
from pylablib.devices.PrincetonInstruments.picam_lib import PicamLibError, wlib
from pylablib.devices.PrincetonInstruments import picam_defs
from pylablib.devices.interface.camera import ICamera

def _raw_lib():
    """The raw ctypes-bound PICam library, for the calls pylablib has no wrapper for
    (Pulse-type parameters). wlib.lib is only populated once pylablib has opened/enumerated
    a camera at least once (lazy init inside pylablib), so this must be looked up at call
    time -- grabbing it at module-import time raises AttributeError."""
    return wlib.lib


# --------------------------------------------------------------------------------------
# Connection
# --------------------------------------------------------------------------------------

def list_cameras():
    """Enumerate PICam-visible cameras. Returns pylablib's TCameraInfo list (may be empty)."""
    return PI.list_cameras()


def connect_camera(serial_number=None, patch=True):
    """Open the PI-MAX4 and return the pylablib camera object, with the known pylablib
    bugs patched in (see `patch_stop_acquisition`). Raises RuntimeError with a diagnostic
    message (not just the raw pylablib exception) if nothing could be opened.

    `serial_number=None` opens the first/only enumerated camera, which is normally
    sufficient -- there is only one camera on this setup.
    """
    cams = list_cameras()
    try:
        cam = PI.PicamCamera(serial_number) if serial_number else PI.PicamCamera()
    except Exception as e:
        if any(s in str(e).lower() for s in ("alreadyopened", "already opened")):
            raise RuntimeError(
                "Camera is already held open by another process (a stray kernel/terminal "
                "still connected). Close it and retry."
            ) from e
        if not cams:
            raise RuntimeError(
                "PI.list_cameras() found zero PICam devices. This is GigE Vision, which "
                "usually only allows one controlling connection -- check for another "
                "Jupyter kernel/process still holding it, then check the physical "
                "network connection and camera power."
            ) from e
        raise RuntimeError(f"Failed to open camera: {e}") from e

    if patch:
        patch_stop_acquisition(cam)
    return cam


def patch_stop_acquisition(cam):
    """Work around a pylablib race condition in stop_acquisition().

    picam.py's stop_acquisition() polls Picam_WaitForAcquisitionUpdate and only forgives
    PicamError_TimeOutOccurred (32) -- it does NOT forgive PicamError_AcquisitionNotInProgress
    (27), which fires when the hardware's acquisition already stopped in the gap between
    pylablib's acquisition_in_progress() check and the wait call (e.g. right after a scan
    loop's own `finally: cam.stop_acquisition()`, then something like cam.set_roi() calls
    stop_acquisition() again internally and loses the race). "Acquisition not in progress"
    when trying to stop it IS success, so this patches the instance to swallow that code,
    the same way pylablib already swallows the timeout code. Mutates `cam` in place.
    """
    acq_not_in_progress = picam_defs.PicamError.PicamError_AcquisitionNotInProgress
    orig_stop_acquisition = type(cam).stop_acquisition

    def _patched(self):
        try:
            orig_stop_acquisition(self)
        except PicamLibError as e:
            if e.code != acq_not_in_progress:
                raise
            ICamera.stop_acquisition(self)

    cam.stop_acquisition = types.MethodType(_patched, cam)
    return cam


def poll_frame(cam, timeout):
    """Wait up to `timeout` s for a new frame; True if one arrived, False on timeout.

    cam.wait_for_frame() raises cam.TimeoutError rather than returning a falsy value --
    every acquisition loop should use this instead of calling it directly.
    """
    try:
        cam.wait_for_frame(timeout=timeout)
        return True
    except cam.TimeoutError:
        return False


# --------------------------------------------------------------------------------------
# Safe attribute/parameter setting (retry around PICam's driver-settling race)
# --------------------------------------------------------------------------------------

def _nudge_stop_acquisition(cam):
    """Re-issue stop_acquisition(), swallowing everything -- used as a periodic 'nudge'
    inside the retry loops below, not as the primary error handling path."""
    try:
        cam.stop_acquisition()
    except Exception:
        pass


def safe_commit_parameters(cam, max_retries=100, retry_delay=0.1, nudge_every=10):
    """cam._commit_parameters(), retrying only on PicamError_AcquisitionInProgress (20).

    That error can fire if a parameter commit lands right after stop_acquisition()
    returns for a previous scan point -- pylablib's stop call waits for
    Picam_IsAcquisitionRunning() to go False, but the driver can take a little longer to
    fully disarm internally. Retry-with-short-sleep self-corrects without slowing down a
    scan when the race doesn't happen, and never swallows any other error.

    2026-09-21: the original 20x0.05s (1s) budget was NOT always enough -- confirmed on
    hardware to fail after a 10s/1000-accumulation acquisition. Widened to 100x0.1s (10s).
    Later the SAME day, confirmed on hardware that 10s of plain waiting sometimes isn't
    enough either -- the driver can end up genuinely wedged rather than just slow, most
    likely because the original stop_acquisition() command was dropped somewhere over
    the GigE link rather than merely slow to take effect. Waiting longer can't fix a
    command that was never received, so every `nudge_every`th attempt now re-issues
    stop_acquisition() itself (swallowing whatever it raises) before sleeping, instead of
    only ever waiting. This still returns immediately once the driver catches up, and
    still raises (now a clearer RuntimeError) if it truly never does.
    """
    acq_in_progress = picam_defs.PicamError.PicamError_AcquisitionInProgress
    for attempt in range(max_retries):
        try:
            cam._commit_parameters()
            return
        except PicamLibError as e:
            if e.code != acq_in_progress:
                raise
            if attempt == max_retries - 1:
                raise RuntimeError(
                    f"cam._commit_parameters() still raised AcquisitionInProgress after "
                    f"{max_retries} retries (including periodic stop_acquisition() nudges) "
                    f"over {max_retries * retry_delay:.1f}s -- the driver is genuinely "
                    "wedged, not just slow. Restart the kernel to reset the PICam "
                    "connection; if that recurs quickly, power-cycle the camera."
                ) from e
            if attempt > 0 and attempt % nudge_every == 0:
                _nudge_stop_acquisition(cam)
            time.sleep(retry_delay)


def safe_set_attribute_value(cam, name, value, max_retries=100, retry_delay=0.1, nudge_every=10):
    """cam.set_attribute_value(name, value), retrying only on PicamError_AcquisitionInProgress.

    Same race (and periodic stop_acquisition() nudge -- see safe_commit_parameters'
    docstring for the 2026-09-21 history) as safe_commit_parameters, but this one comes
    directly out of the set call itself (e.g. Picam_SetParameterFloatingPointValue), not
    just out of the commit.
    """
    acq_in_progress = picam_defs.PicamError.PicamError_AcquisitionInProgress
    for attempt in range(max_retries):
        try:
            cam.set_attribute_value(name, value)
            return
        except PicamLibError as e:
            if e.code != acq_in_progress:
                raise
            if attempt == max_retries - 1:
                raise RuntimeError(
                    f"cam.set_attribute_value({name!r}, {value!r}) still raised "
                    f"AcquisitionInProgress after {max_retries} retries (including "
                    f"periodic stop_acquisition() nudges) over {max_retries * retry_delay:.1f}s "
                    "-- the driver is genuinely wedged, not just slow. Restart the kernel "
                    "to reset the PICam connection; if that recurs quickly, power-cycle "
                    "the camera."
                ) from e
            if attempt > 0 and attempt % nudge_every == 0:
                _nudge_stop_acquisition(cam)
            time.sleep(retry_delay)


def set_enum_attr(cam, name, label):
    """Set an enum-type PICam attribute given a human-readable label.

    Some pylablib/PICam versions accept the label string directly; others want the
    integer enum index. Tries the plain label first, then looks for a label<->index
    mapping on the attribute object and retries with the index. Returns (ok, applied_value).
    """
    try:
        cam.set_attribute_value(name, label)
        return True, label
    except Exception:
        pass

    attr = cam.get_all_attributes().get(name)
    for mapping_name in ("values", "labels", "ilabels", "options"):
        mapping = getattr(attr, mapping_name, None)
        if isinstance(mapping, dict):
            candidates = [mapping.get(label), {v: k for k, v in mapping.items()}.get(label)]
            for idx in candidates:
                if idx is None:
                    continue
                try:
                    cam.set_attribute_value(name, idx)
                    return True, idx
                except Exception:
                    continue
    return False, None


def find_attrs(cam, keyword):
    """Case-insensitive substring search over attribute names; prints and returns matches."""
    names = [n for n in cam.get_all_attributes() if keyword.lower() in n.lower()]
    for n in names:
        try:
            print(f"  {n!r} = {cam.get_attribute_value(n)!r}")
        except Exception as e:
            print(f"  {n!r} <unreadable: {e}>")
    return names


# --------------------------------------------------------------------------------------
# Repetitive Gate (Pulse-type parameter -- pylablib has NO branch for this type at all;
# every get/set here has to go through the raw PICam DLL call, not pylablib's attribute API)
# --------------------------------------------------------------------------------------

def get_repetitive_gate_constraint(cam):
    """Query the camera's hardware min/max/increment for Repetitive Gate delay and width,
    in ns, via the raw Picam_GetParameterPulseConstraint call. Returns a dict with keys
    delay_min_ns/delay_max_ns/delay_increment_ns/width_min_ns/width_max_ns/
    width_increment_ns/minimum_duration_ns/maximum_duration_ns.
    """
    pid = picam_defs.PicamParameter.PicamParameter_RepetitiveGate
    category = picam_defs.PicamConstraintCategory.PicamConstraintCategory_Required
    constraint_ptr = ctypes.POINTER(picam_defs.PicamPulseConstraint)()
    raw = _raw_lib()
    result = raw.Picam_GetParameterPulseConstraint(cam.handle, pid, category, ctypes.byref(constraint_ptr))
    if result != 0:
        raise RuntimeError(f"Picam_GetParameterPulseConstraint failed with PICam error code {result}")
    try:
        c = constraint_ptr.contents
        return {
            "delay_min_ns": c.delay_constraint.minimum,
            "delay_max_ns": c.delay_constraint.maximum,
            "delay_increment_ns": c.delay_constraint.increment,
            "width_min_ns": c.width_constraint.minimum,
            "width_max_ns": c.width_constraint.maximum,
            "width_increment_ns": c.width_constraint.increment,
            "minimum_duration_ns": c.minimum_duration,
            "maximum_duration_ns": c.maximum_duration,
        }
    finally:
        raw.Picam_DestroyPulseConstraints(constraint_ptr)


def set_repetitive_gate(cam, delay_ns, width_ns, clip_to=None):
    """Set the Repetitive Gate (delay, width) in ns via the raw PICam call --
    cam.set_attribute_value("Repetitive Gate", (d, w)) is a SILENT NO-OP in pylablib
    1.4.4 (PicamAttribute has no Pulse-type branch). Does NOT call commit -- follow with
    safe_commit_parameters(cam).

    If `clip_to` is given (a dict from get_repetitive_gate_constraint), delay/width are
    clamped into range first instead of letting the driver reject an out-of-range value.
    """
    if clip_to is not None:
        delay_ns = min(max(delay_ns, clip_to["delay_min_ns"]), clip_to["delay_max_ns"])
        width_ns = min(max(width_ns, clip_to["width_min_ns"]), clip_to["width_max_ns"])
    pid = picam_defs.PicamParameter.PicamParameter_RepetitiveGate
    pulse = picam_defs.PicamPulse(delay_ns, width_ns)
    result = _raw_lib().Picam_SetParameterPulseValue(cam.handle, pid, ctypes.byref(pulse))
    if result != 0:
        raise RuntimeError(f"Picam_SetParameterPulseValue failed with PICam error code {result}")
    return delay_ns, width_ns


def get_repetitive_gate(cam):
    """Read back the current Repetitive Gate (delay_ns, width_ns) via the raw PICam call
    -- cam.get_attribute_value("Repetitive Gate") returns None in pylablib 1.4.4."""
    pid = picam_defs.PicamParameter.PicamParameter_RepetitiveGate
    pulse_ptr = ctypes.POINTER(picam_defs.PicamPulse)()
    raw = _raw_lib()
    result = raw.Picam_GetParameterPulseValue(cam.handle, pid, ctypes.byref(pulse_ptr))
    if result != 0:
        raise RuntimeError(f"Picam_GetParameterPulseValue failed with PICam error code {result}")
    try:
        p = pulse_ptr.contents
        return p.delay, p.width
    finally:
        raw.Picam_DestroyPulses(pulse_ptr)


# --------------------------------------------------------------------------------------
# Acquisition
# --------------------------------------------------------------------------------------

def acquire_sum(cam, duration_s, poll_timeout=0.5):
    """Start acquisition, sum every frame that arrives for `duration_s` seconds, stop.
    Returns (summed_image_or_None, n_frames). Tolerates the occasional pylablib
    buffer-sequence RuntimeError by restarting acquisition rather than aborting the point.
    """
    accum = None
    n_frames = 0
    cam.start_acquisition()
    t0 = time.time()
    try:
        while time.time() - t0 < duration_s:
            try:
                if poll_frame(cam, poll_timeout):
                    for im in cam.read_multiple_images():
                        im = np.asarray(im, dtype=np.float64)
                        accum = im.copy() if accum is None else accum + im
                        n_frames += 1
            except RuntimeError:
                try:
                    cam.stop_acquisition()
                except Exception:
                    pass
                cam.start_acquisition()
    finally:
        cam.stop_acquisition()
        # Small fixed settle margin before the caller is free to commit new parameters.
        # Doesn't replace safe_commit_parameters/safe_set_attribute_value's retry loop
        # (which stays as the real fix for whatever settle time this doesn't cover) --
        # just cuts down how often that loop needs more than its first attempt, since a
        # longer/heavier acquisition (large Accumulations, long duration_s) empirically
        # leaves the driver disarming for longer than a short one (found 2026-09-21).
        time.sleep(0.2)
    return accum, n_frames


def wait_for_cooling(cam, timeout_s=1800, poll_s=5, temp_attr="Sensor Temperature Reading",
                      status_attr="Sensor Temperature Status", locked_value="Locked"):
    """Block until the sensor cooler reports Locked (or timeout_s elapses).

    pimax4-camera-gotchas memory, item 1: the TEC cools automatically once powered (no
    on/off attribute) and takes 15-30 min. Earlier sessions ran dark/gain characterization
    before the sensor was actually cold, which floods dark current into the readout at
    high gain. This is the check that was missing. Returns True if locked, False on timeout.
    """
    t0 = time.time()
    while time.time() - t0 < timeout_s:
        status = cam.get_attribute_value(status_attr)
        temp = cam.get_attribute_value(temp_attr)
        print(f"  cooling: {temp:.1f} C, status={status!r} ({time.time()-t0:.0f}s elapsed)")
        if str(status) == locked_value:
            return True
        time.sleep(poll_s)
    return False
