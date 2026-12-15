# Single-Photon-Imaging

Heralded single-photon imaging on the PI-MAX4 emICCD (Resch lab). Python 3, Windows, run on the lab PC.
The photon counter (tagger GUI, overnight APD runs) lives in its own repo: YuumiLismer/photon-counter.

## Main programs

| File | What it does |
|---|---|
| `live_view.py` | Live full-frame PI-MAX4 view for aligning the camera / imaging optics (gain 1, short gates, saturation safety). `python live_view.py` |
| `photon_hunt.py` | Heralded-photon search on the PI-MAX4 (gate delay / gate width scans, A/B herald on-off tests). |
| `hoi_troubleshoot.py` | Shared camera helpers: experiment folders, runs, safety limits (gain never above 9000). Used by everything else. |
| `xps_waveplate.py` | Newport XPS (192.168.0.254) control: pump HWP (S.Pos2), path stages (P), pinhole stage (T). |
| `hold_herald_rate.py` | Holds the herald rate in a band (default 15-20 kHz) with the pump HWP; `--find-min` sweeps to the global minimum. |
| `trigger_rate_monitor.py` | Reads the herald rate at the PI-MAX4 TRIGGER IN. |
| `agent_scripts/phase_lock.py` | Two-path interference phase: calibrate the slides, record drift, hold the phase (PI-MAX fringes, P stages). |
| `agent_scripts/` | One-off experiment scripts (A/B tests, aperture/ladder scans, health checks, diode location...). |
| `agent_log.md` | Lab log of every session: what was tried and what was found. |
| `troubleshoot.ipynb`, `compare_runs.ipynb` | Notebooks for PI-MAX runs. |

## Supporting folders

| Folder | Contents |
|---|---|
| `hoi_src/` | `camera_control.py` (PI-MAX4 via PICam / raw DLL), `scans.py`, `postprocessing.py`, `run_logger.py`. Copy of `Desktop\HOI_freshstaret\src`; `hoi_troubleshoot.py` uses the Desktop copy if present, else this one. |
| `hoi_config/` | `target_parameters.json` (target camera/trigger settings, from the Cameron and Xu theses) and the XPS config backup (`xps_stages.ini`, `xps_system.ini`). |
| `hoi_notebooks/` | Original setup / dark / trigger check notebooks. |
| `fringe_lock/` | LaserCam-HR fringe camera (`fringe_cam.py probe/run/lock`, via lucamapi.dll; close BeamView first), reports (`cam_report.py`, `cam_compare.py`), and the photodiode/scope fringe tools (`scope.py` = TBS2072 at 192.168.0.66, `fringe_fit.py`, `overnight.py`, `slit_test.py`, `make_report.py`, `noise_proof.py`). |
| `lab_tools/` | `hwp_step.py <delta_deg> [n]` steps the pump HWP; `watch_log.py` tails the photon-counter GUI log and prints changes. |

## Safety rules

- Never set the emICCD gain above 9000; live view at gain 1 only. Don't run the PI-MAX unless the HeNe is blocked.
- Keep the herald below 20 kHz (camera trigger ceiling).
- XPS: only move the P stages, S.Pos2 and stage T; never S.Pos1; never home group P (slides).
- Only one program can hold each device (PI-MAX, tagger, LaserCam): close the other first.

Data are written to `Desktop\HOI_freshstaret\data\troubleshoot\<date>\<time>_<name>\` (not in git).
