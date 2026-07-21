"""
amiga_analysis.py — Multi-phase boundary detection on AMiGA-fitted specific
growth rate curves, generalizing the project's original 2-phase valley method
(software/custom/biphasic_boundary.py) to an arbitrary number of phases.

Principle (unchanged from the original method): the specific growth rate
mu(t) = d(ln OD)/dt has a local maximum at the midpoint of each exponential
phase. A curve with N phases therefore shows N peaks separated by N-1
valleys; each valley is a natural, data-driven phase boundary. This module
applies that same peak/valley logic directly to AMiGA's GP-fitted mu1(t)
(pooled) or GP_Derivative (per-well) curve, independent of AMiGA's own
diauxie classifier.
"""
import numpy as np
from scipy.signal import find_peaks


def detect_phases(t, mu, prominence=0.05, distance=5, min_mu_peak=0.08):
    """
    Detect growth phases from a specific growth rate curve mu(t).

    Parameters
    ----------
    t, mu : 1-D array-like
        Time (h) and specific growth rate (h^-1), same length.
    prominence, distance : passed to scipy.signal.find_peaks.
    min_mu_peak : float
        Minimum growth rate (h^-1) for a detected peak to be reported as a
        real phase. GP posterior noise in the stationary/plateau region can
        otherwise produce small-amplitude wiggles (e.g. mu_peak ~ 0.02-0.03)
        that pass the prominence/distance filters but are not biologically
        meaningful growth phases. Sub-threshold phases are merged into the
        preceding phase (or the following phase, if it is the first one).

    Returns
    -------
    list of dict, one per detected phase, each with:
        t_start, t_end   : phase window (h)
        t_peak, mu_peak  : location/height of the phase's growth-rate peak (h^-1)
    Phases are ordered by time. If no peaks meet the prominence/distance
    criteria, a single phase spanning the whole curve is returned with
    mu_peak = max(mu).

    Note: scipy.signal.find_peaks never reports a boundary sample (index 0
    or -1) as a peak, even if it is the curve's true maximum -- this happens
    for isolates with no lag phase, where growth rate is already near its
    max at t=0 and decays monotonically. To handle this, the array is
    padded with sentinel values below the boundary samples before peak
    detection so that a true boundary maximum is still detected.
    """
    t = np.asarray(t, dtype=float)
    mu = np.asarray(mu, dtype=float)
    order = np.argsort(t)
    t, mu = t[order], mu[order]

    mu_padded = np.concatenate(([mu[0] - 1.0], mu, [mu[-1] - 1.0]))
    peaks_padded, _ = find_peaks(mu_padded, prominence=prominence, distance=distance)
    peaks = peaks_padded - 1
    peaks = peaks[(peaks >= 0) & (peaks < len(mu))]

    if len(peaks) == 0:
        i = int(np.nanargmax(mu))
        return [{"t_start": float(t[0]), "t_end": float(t[-1]),
                 "t_peak": float(t[i]), "mu_peak": float(mu[i])}]

    boundaries = [t[0]]
    for p1, p2 in zip(peaks[:-1], peaks[1:]):
        valley_idx = p1 + int(np.argmin(mu[p1:p2 + 1]))
        boundaries.append(t[valley_idx])
    boundaries.append(t[-1])

    phases = []
    for k, p in enumerate(peaks):
        phases.append({"t_start": float(boundaries[k]), "t_end": float(boundaries[k + 1]),
                        "t_peak": float(t[p]), "mu_peak": float(mu[p])})

    phases = _merge_weak_phases(phases, min_mu_peak)
    return phases


def _merge_weak_phases(phases, min_mu_peak):
    """Merge phases whose mu_peak falls below min_mu_peak into a neighbor."""
    merged = [dict(p) for p in phases]

    while len(merged) > 1:
        weak = [i for i, ph in enumerate(merged) if ph["mu_peak"] < min_mu_peak]
        if not weak:
            break
        i = weak[0]
        if i > 0:
            merged[i - 1]["t_end"] = merged[i]["t_end"]
            del merged[i]
        else:
            merged[1]["t_start"] = merged[0]["t_start"]
            del merged[0]

    return merged


def raw_od_from_log(mu, od0):
    """Back-transform a baseline-subtracted ln(OD/OD0) curve to raw OD units."""
    return od0 * np.exp(np.asarray(mu, dtype=float))


def estimate_od0(obs_time, obs_od, fit_time, fit_mu, min_od=0.05):
    """
    Robustly estimate OD0 (the baseline raw OD implicit in AMiGA's fitted
    mu(t) = ln(OD(t)/OD0) curve) so that raw_od_from_log(mu, od0) overlays
    correctly on observed raw OD.

    Using only the first observed timepoint as OD0 is fragile -- a single
    noisy/near-zero measurement can throw off the entire back-transformed
    curve (observed in practice: single-point OD0 estimates produced fitted
    curves several-fold off from the data). Instead, since
    ln(OD0) = ln(OD(t)) - mu(t) should hold (approximately) at every t, this
    computes the median of that residual across all timepoints where the
    observed OD is comfortably above the noise floor (> min_od), which is
    far more robust to noise at any single point.

    Parameters
    ----------
    obs_time, obs_od : 1-D array-like
        Observed time (h) and raw (blank-subtracted) OD.
    fit_time, fit_mu : 1-D array-like
        AMiGA-fitted time (h) and mu(t) = ln(OD/OD0) curve (same units of time).
    min_od : float
        Minimum observed OD for a timepoint to be used in the estimate.

    Returns
    -------
    float : estimated OD0.
    """
    obs_time = np.asarray(obs_time, dtype=float)
    obs_od = np.asarray(obs_od, dtype=float)
    mu_interp = np.interp(obs_time, np.asarray(fit_time, dtype=float), np.asarray(fit_mu, dtype=float))

    mask = obs_od > min_od
    if not np.any(mask):
        mask = obs_od > 0

    ln_od0 = np.log(obs_od[mask]) - mu_interp[mask]
    return float(np.exp(np.median(ln_od0)))


def flag_outlier_fits(summary_df, mse_col="MSE", method="iqr", threshold=3.0):
    """
    Data-driven QC: flag pooled-condition fits whose MSE (already computed by
    AMiGA and saved in every `*_summary.txt`) is an outlier relative to the
    rest of the fits in the same experiment. A large MSE outlier is a strong,
    zero-extra-cost signal that a fit may be compromised by a data artifact
    (e.g. the per-well baseline-normalization pinch-point issue described in
    `code/qmds/strain_dynamics.qmd`'s Methods) and is worth visual review.

    Parameters
    ----------
    summary_df : pandas.DataFrame
        An AMiGA `*_summary.txt` table (or any DataFrame with an MSE column).
    mse_col : str
        Name of the MSE column to check.
    method : {"iqr", "zscore"}
        "iqr" (default): flag rows above Q3 + threshold * IQR.
        "zscore": flag rows with (MSE - mean) / std > threshold.
    threshold : float
        IQR multiplier (default 3.0, a conservative/standard outlier cutoff)
        or z-score cutoff, depending on `method`.

    Returns
    -------
    pandas.Series (bool), aligned to summary_df.index: True where MSE is
    flagged as an outlier.
    """
    mse = summary_df[mse_col].astype(float)

    if method == "iqr":
        q1, q3 = mse.quantile(0.25), mse.quantile(0.75)
        iqr = q3 - q1
        cutoff = q3 + threshold * iqr
    elif method == "zscore":
        cutoff = mse.mean() + threshold * mse.std()
    else:
        raise ValueError("method must be 'iqr' or 'zscore'")

    return mse > cutoff
