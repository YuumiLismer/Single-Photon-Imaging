"""
Append-only run log: one JSON line per acquisition attempt, in config/run_log.jsonl.

Stage 1 of the staged plan calls for "a config file logging parameters per run" --
this is that config file. Every scan/acquisition cell should call `log_run(...)` once
per attempt (successful or not) so the running history of what was tried survives even
if the notebook/script itself gets edited or cleared later (see pimax4-camera-gotchas
memory item 12a on notebooks growing past editable size and needing outputs stripped).
"""

import json
import time
from pathlib import Path

_LOG_PATH = Path(__file__).resolve().parent.parent / "config" / "run_log.jsonl"


def log_run(stage, params, result=None, notes=""):
    """Append one entry to config/run_log.jsonl.

    stage:  short label, e.g. "internal_trigger_check", "delay_scan_1", "dark_characterization".
    params: dict of the camera parameters actually used (gain, exposure, accumulations,
            gate delay/width, trigger threshold, ROI, ...).
    result: dict of what came back (n_frames, summed_intensity, blob_score, best_delay, ...).
    notes:  free-text, e.g. "flat scan, no peak found" or "confirmed working, 65x frame rate".
    """
    entry = {
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "stage": stage,
        "params": params,
        "result": result or {},
        "notes": notes,
    }
    _LOG_PATH.parent.mkdir(parents=True, exist_ok=True)
    with open(_LOG_PATH, "a", encoding="utf-8") as f:
        f.write(json.dumps(entry) + "\n")
    return entry


def read_log():
    """Return the full run log as a list of dicts, oldest first. Empty list if no runs yet."""
    if not _LOG_PATH.exists():
        return []
    with open(_LOG_PATH, "r", encoding="utf-8") as f:
        return [json.loads(line) for line in f if line.strip()]
