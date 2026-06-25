"""
Shared growth-curve analysis utilities.

loglinear_fit
    R²-based piecewise log-linear maximum growth rate estimator.
    Scans all contiguous sub-windows of ln(OD) vs time and selects
    the window that maximises slope (mode='steepest', default) or
    length (mode='longest'), subject to R² ≥ threshold and a minimum
    point count.

Typical usage
-------------
from growth_curve_utils import loglinear_fit

# Phase 1 / monophasic — steepest window with ≥ 10 points
mu, r2, n, t_lo, t_hi = loglinear_fit(tv, ov, mode='steepest', min_pts=10)

# Phase 2 — steepest window with ≥ 5 points (short peak is acceptable)
mu, r2, n, t_lo, t_hi = loglinear_fit(tv, ov, t_lo=t_break, mode='steepest')
"""

import numpy as np

# Algorithm defaults — match exp1_params.py and dose_response_params.py
_MIN_OD    = 0.02    # OD below which readings are excluded (pre-growth noise)
_R2_START  = 0.999   # initial R² threshold
_R2_FLOOR  = 0.980   # lower bound; threshold relaxes in steps of 0.005
_MIN_PTS   = 5       # absolute minimum window length (points)
_SLOPE_MIN = 0.05    # h⁻¹ — exclude flat / stationary windows


def loglinear_fit(tv, ov, t_lo=None, t_hi=None, mode='steepest', min_pts=None):
    """Find the best log-linear window within the time interval [t_lo, t_hi].

    Parameters
    ----------
    tv : array-like of float
        Time values in hours.
    ov : array-like of float
        Blank-subtracted OD₆₀₀ values.
    t_lo, t_hi : float or None
        Time constraints; None means no bound on that side.
    mode : {'steepest', 'longest'}
        'steepest' (default)
            Select the window with the **highest slope** subject to
            R² ≥ threshold and length ≥ min_pts.
            Recommended for Phase 1 (min_pts=10) to ensure the window
            lands on the early exponential phase consistently across
            isolates, and for Phase 2 (min_pts=5) to avoid selecting
            the slow early shoulder above the Phase 1 plateau.
        'longest'
            Select the longest window with R² ≥ threshold and
            slope > SLOPE_MIN.  Kept for reference / legacy use.
    min_pts : int or None
        Minimum window length.  None → 5 (module default).
        Recommended:
          10  for Phase 1 and monophasic isolates
           5  for Phase 2

    Returns
    -------
    slope : float   — maximum specific growth rate (h⁻¹), or nan
    r2    : float   — R² of the selected window, or nan
    n_pts : int     — number of points in the window, or 0
    t_win_lo : float — start time of the selected window, or nan
    t_win_hi : float — end time of the selected window, or nan
    """
    mp = int(min_pts) if min_pts is not None else _MIN_PTS

    tv = np.asarray(tv, dtype=float)
    ov = np.asarray(ov, dtype=float)

    mask = np.ones(len(tv), dtype=bool)
    if t_lo is not None:
        mask &= tv >= t_lo
    if t_hi is not None:
        mask &= tv <= t_hi
    mask &= ov > _MIN_OD

    tw, ow = tv[mask], ov[mask]
    if len(tw) < mp:
        return np.nan, np.nan, 0, np.nan, np.nan

    ln_ow = np.log(np.clip(ow, 1e-6, None))
    n = len(tw)

    # Prefix sums for O(1) windowed OLS
    pT  = np.concatenate([[0], np.cumsum(tw)])
    pL  = np.concatenate([[0], np.cumsum(ln_ow)])
    pT2 = np.concatenate([[0], np.cumsum(tw ** 2)])
    pTL = np.concatenate([[0], np.cumsum(tw * ln_ow)])
    pL2 = np.concatenate([[0], np.cumsum(ln_ow ** 2)])

    best_len   = 0
    best_slope = np.nan
    best_r2    = np.nan
    t_win_lo   = np.nan
    t_win_hi   = np.nan
    threshold  = _R2_START

    while threshold >= _R2_FLOOR and best_len < mp:
        for i in range(n - mp + 1):
            for j in range(i + mp, n + 1):
                m   = j - i
                sT  = pT[j]  - pT[i]
                sL  = pL[j]  - pL[i]
                sT2 = pT2[j] - pT2[i]
                sTL = pTL[j] - pTL[i]
                sL2 = pL2[j] - pL2[i]
                Stt = sT2 - sT * sT / m
                Stl = sTL - sT * sL / m
                Sll = sL2 - sL * sL / m
                if Stt < 1e-12:
                    continue
                slope = Stl / Stt
                if slope < _SLOPE_MIN:
                    continue
                r2 = 1.0 if Sll < 1e-12 else Stl ** 2 / (Stt * Sll)
                if r2 < threshold:
                    continue

                if mode == 'longest':
                    better = (m > best_len or (m == best_len and slope > best_slope))
                else:  # 'steepest'
                    better = (np.isnan(best_slope) or slope > best_slope or
                              (abs(slope - best_slope) < 1e-9 and m > best_len))
                if better:
                    best_len   = m
                    best_slope = slope
                    best_r2    = r2
                    t_win_lo   = float(tw[i])
                    t_win_hi   = float(tw[j - 1])

        if best_len >= mp:
            break
        threshold -= 0.005

    if best_len < mp:
        return np.nan, np.nan, 0, np.nan, np.nan
    return float(best_slope), float(best_r2), int(best_len), t_win_lo, t_win_hi
