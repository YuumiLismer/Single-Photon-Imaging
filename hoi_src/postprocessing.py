"""
Post-processing for accumulated single-photon images: background subtraction, the
two-pass Wiener filter, SNR, and beam-envelope removal.

Procedure follows Xu thesis Ch. 4.4 (pp.34-35, "Image Post-processing") and the
background-subtraction description in Cameron thesis p.104. See
config/target_parameters.json -> "postprocessing" for the cited procedure text.

Xu's description of steps 2-4 (Wiener filter passes) does not give exact formulas for
the "binning unit of 9x9 pixels" or the "non-linear Gaussian-relation color scaling" --
they're described qualitatively, with a before/after comparison figure (Fig 4.2) rather
than an equation. The implementations below are a literal, defensible reading of the
text (scipy.signal.wiener with a 9x9 local window for the binning; a Gaussian-shaped
intensity remap for the color scaling), but the exact parameters (window size, sigma)
should be tuned by eye against real data the way the thesis figure was, not trusted
blindly. That tuning step is still open -- see the project's open-questions log once
real signal is in hand.
"""

import numpy as np
from scipy.signal import wiener
from scipy.optimize import curve_fit


# --------------------------------------------------------------------------------------
# Step 1: background subtraction (Cameron p.104)
# --------------------------------------------------------------------------------------

def subtract_background(signal_frame, background_frame):
    """Pixel-by-pixel background subtraction. `background_frame` must be taken with
    identical acquisition parameters (gain, exposure, accumulations, gate, trigger rate)
    to `signal_frame`, with the signal beam physically blocked. Re-take the background
    whenever the idler trigger rate has drifted (Cameron p.104) rather than reusing an
    old one across a whole session.
    """
    return np.asarray(signal_frame, dtype=np.float64) - np.asarray(background_frame, dtype=np.float64)


# --------------------------------------------------------------------------------------
# Steps 2-4: two-pass Wiener filter (Xu p.34-35, Sec 4.4)
# --------------------------------------------------------------------------------------

def wiener_postprocess(signal_frame, noise_frame, window=9):
    """Xu's two-pass Wiener-filter procedure:

      1. Wiener-filter the noise/background frame (window x window local neighbourhood).
      2. Subtract that filtered noise from BOTH the original signal and original noise frame.
      3. Wiener-filter each of those two results again.

    Returns (signal_final, noise_final), both float64 arrays the same shape as the inputs.
    `window` is Xu's "binning unit of 9x9 pixels" (default 9); pass an odd int.
    """
    signal_frame = np.asarray(signal_frame, dtype=np.float64)
    noise_frame = np.asarray(noise_frame, dtype=np.float64)

    noise_filtered_1 = wiener(noise_frame, mysize=window)

    signal_pass2_input = signal_frame - noise_filtered_1
    noise_pass2_input = noise_frame - noise_filtered_1

    signal_final = wiener(signal_pass2_input, mysize=window)
    noise_final = wiener(noise_pass2_input, mysize=window)

    return signal_final, noise_final


def snr(signal_frame, noise_frame):
    """SNR = Signal / sqrt(Noise) per Xu Eq. 4.1, where Signal is the mean of the signal
    frame minus the mean of the noise frame, and Noise is the total (summed) noise-frame
    counts -- the thesis text is terse here ("the square root the noise counts for the
    whole frame"); this uses total counts, consistent with Poisson counting statistics.
    Cross-check against Table 3.1 in Cameron's thesis (SNR = signal mean / background std)
    if this formula and that one disagree noticeably on real data -- the two theses use
    two different SNR conventions.
    """
    signal_frame = np.asarray(signal_frame, dtype=np.float64)
    noise_frame = np.asarray(noise_frame, dtype=np.float64)
    signal = signal_frame.mean() - noise_frame.mean()
    noise_counts = noise_frame.sum()
    return signal / np.sqrt(noise_counts) if noise_counts > 0 else np.inf


# --------------------------------------------------------------------------------------
# Step 5: non-linear (Gaussian-relation) color scaling for display (Xu p.35)
# --------------------------------------------------------------------------------------

def gaussian_color_scale(img, center=None, sigma_frac=0.3):
    """Remap intensities through a Gaussian centered on the image's own peak, to visually
    separate the bright signal from the dark background (Xu p.35's "non-linear (Gaussian
    relation ...) color scaling"). This is for DISPLAY/contrast only -- do not use the
    output for further quantitative analysis (SNR, fitting, etc.), only the input.

    `center`: value to center the Gaussian on (default: img.max()).
    `sigma_frac`: Gaussian width as a fraction of `center` -- tune by eye, no value is
    given in the thesis text.
    """
    img = np.asarray(img, dtype=np.float64)
    if center is None:
        center = img.max()
    sigma = max(sigma_frac * center, 1e-9)
    return np.exp(-((img - center) ** 2) / (2 * sigma ** 2))


# --------------------------------------------------------------------------------------
# Step 6: remove the incident beam's own Gaussian envelope (Xu p.35)
# --------------------------------------------------------------------------------------

def _gaussian_2d(coords, amplitude, x0, y0, sigma_x, sigma_y, offset):
    x, y = coords
    return (offset + amplitude * np.exp(
        -(((x - x0) ** 2) / (2 * sigma_x ** 2) + ((y - y0) ** 2) / (2 * sigma_y ** 2))
    )).ravel()


def fit_gaussian_envelope(img):
    """Fit a 2D Gaussian to `img` (e.g. a laser-diode reference image with no lattice
    structure) and return (fit_params, fitted_surface) where fit_params is
    (amplitude, x0, y0, sigma_x, sigma_y, offset).
    """
    img = np.asarray(img, dtype=np.float64)
    h, w = img.shape
    y, x = np.mgrid[0:h, 0:w]
    p0 = (img.max() - img.min(), w / 2, h / 2, w / 4, h / 4, img.min())
    popt, _ = curve_fit(_gaussian_2d, (x, y), img.ravel(), p0=p0, maxfev=10000)
    fitted = _gaussian_2d((x, y), *popt).reshape(h, w)
    return popt, fitted


def remove_beam_envelope(img, envelope=None):
    """Divide `img` by its (or a supplied reference) Gaussian beam envelope, per Xu p.35:
    "we divide the signal by a Gaussian to remove the Gaussian profile of the beam."
    If `envelope` is None, fits a Gaussian to `img` itself; pass a separately-measured
    reference envelope (e.g. from a diode-laser calibration shot) when the beam profile
    should not be re-fit from the (noisy, structured) single-photon data itself.
    """
    img = np.asarray(img, dtype=np.float64)
    if envelope is None:
        _, envelope = fit_gaussian_envelope(img)
    envelope = np.where(envelope <= 0, np.nan, envelope)
    return img / envelope
