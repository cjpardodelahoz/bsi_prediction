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


# ---------------------------------------------------------------------------
# Piecewise log-linear fit (two consecutive exponential phases)
# ---------------------------------------------------------------------------

def piecewise_loglinear_fit(tv, ov, t_lo=None, t_hi=None,
                            min_pts=8, plateau_frac=0.82):
    """
    Test for and quantify two consecutive log-linear growth phases.

    Finds the breakpoint t* within the exponential region that minimises the
    total residual sum of squares (RSS) when fitting two independent OLS lines
    to ln(OD) vs t.  Significance is assessed with an F-test comparing the
    piecewise model (4 parameters: two slopes + two intercepts) against the
    single-slope reference (2 parameters).

    The exponential region is defined as:
        OD > _MIN_OD  AND  OD < plateau_frac * max(OD in window)
    This excludes the pre-growth noise floor and the saturation plateau.

    Parameters
    ----------
    tv           : 1-D array, time in hours
    ov           : 1-D array, blank-subtracted OD₆₀₀
    t_lo, t_hi   : optional time-window boundaries (hours)
    min_pts      : minimum points required in each segment (default 8).
                   Scale with sampling frequency — for 3-min intervals use 20
                   (≈1 h), for 10-min intervals the default of 8 gives ~80 min.
    plateau_frac : OD fraction of max used as the upper exclusion boundary
                   (default 0.82 — excludes top 18% to avoid fitting in the
                   saturation phase)

    Returns
    -------
    dict with keys:
        mu1, r2_1, n1, t1_lo, t1_hi  — Phase 1 parameters
        mu2, r2_2, n2, t2_lo, t2_hi  — Phase 2 parameters
        t_break                        — optimal breakpoint (h)
        delta_mu                       — mu1 − mu2 (positive = Phase 1 faster)
        rss_single                     — RSS of the single-slope fit
        rss_piecewise                  — RSS of the best two-segment fit
        f_stat, p_val                  — F-test (piecewise vs single-slope)
        mu_single, r2_single           — single-slope reference estimates

    All numeric values are NaN on failure (insufficient data, flat curve, etc.).

    Notes
    -----
    The F-test has high power with dense data (many timepoints); statistical
    significance does not guarantee practical relevance.  Use delta_mu and
    visual inspection to assess whether the two phases are biologically
    meaningful.  A practical threshold of delta_mu > 0.1 h⁻¹ is reasonable
    for typical plate-reader growth curves.
    """
    from scipy.stats import linregress
    from scipy.stats import f as f_dist

    nan_result = {k: np.nan for k in [
        'mu1', 'r2_1', 'n1', 't1_lo', 't1_hi',
        'mu2', 'r2_2', 'n2', 't2_lo', 't2_hi',
        't_break', 'delta_mu',
        'rss_single', 'rss_piecewise', 'f_stat', 'p_val',
        'mu_single', 'r2_single',
    ]}

    tv = np.asarray(tv, dtype=float)
    ov = np.asarray(ov, dtype=float)

    # --- restrict to requested time window ---
    mask = np.ones(len(tv), dtype=bool)
    if t_lo is not None:
        mask &= tv >= t_lo
    if t_hi is not None:
        mask &= tv <= t_hi
    mask &= ov > _MIN_OD

    if mask.sum() < 2 * min_pts + 1:
        return nan_result

    tw_full = tv[mask]
    ow_full = ov[mask]

    # --- exclude plateau ---
    od_ceil = float(np.nanmax(ow_full)) * plateau_frac
    exp_mask = ow_full < od_ceil

    if exp_mask.sum() < 2 * min_pts + 1:
        return nan_result

    tw  = tw_full[exp_mask]
    lnw = np.log(np.clip(ow_full[exp_mask], 1e-9, None))
    n   = len(tw)

    # --- single-slope reference ---
    s0, ic0, r0, _, _ = linregress(tw, lnw)
    res0     = lnw - (s0 * tw + ic0)
    rss_1    = float(np.dot(res0, res0))
    r2_single = float(r0 ** 2)

    if s0 < _SLOPE_MIN:
        return {**nan_result, 'mu_single': float(s0), 'r2_single': r2_single}

    # --- grid search for optimal breakpoint ---
    best_rss = np.inf
    best_i   = None

    for i in range(min_pts, n - min_pts):
        x1, y1 = tw[:i],  lnw[:i]
        x2, y2 = tw[i:],  lnw[i:]

        # need at least 2 distinct time values in each segment
        if np.ptp(x1) < 1e-9 or np.ptp(x2) < 1e-9:
            continue

        s1, ic1, _, _, _ = linregress(x1, y1)
        s2, ic2, _, _, _ = linregress(x2, y2)

        if s1 < _SLOPE_MIN or s2 < _SLOPE_MIN:
            continue

        r1 = y1 - (s1 * x1 + ic1)
        r2 = y2 - (s2 * x2 + ic2)
        rss_p = float(np.dot(r1, r1) + np.dot(r2, r2))

        if rss_p < best_rss:
            best_rss = rss_p
            best_i   = i

    if best_i is None:
        return {**nan_result, 'mu_single': float(s0), 'r2_single': r2_single}

    # --- final piecewise fit at best breakpoint ---
    x1, y1 = tw[:best_i],  lnw[:best_i]
    x2, y2 = tw[best_i:],  lnw[best_i:]

    s1, ic1, r1, _, _ = linregress(x1, y1)
    s2, ic2, r2, _, _ = linregress(x2, y2)

    res1 = y1 - (s1 * x1 + ic1)
    res2 = y2 - (s2 * x2 + ic2)
    rss_2 = float(np.dot(res1, res1) + np.dot(res2, res2))

    # F-test: 2 extra parameters (piecewise has 4, single has 2)
    # df_extra = 2, df_residual = n - 4
    if n > 4 and rss_2 > 0:
        f_stat = float(((rss_1 - rss_2) / 2.0) / (rss_2 / (n - 4)))
        p_val  = float(f_dist.sf(f_stat, 2, n - 4))
    else:
        f_stat = np.nan
        p_val  = np.nan

    return {
        'mu1':   float(s1),   'r2_1': float(r1 ** 2), 'n1': int(best_i),
        't1_lo': float(x1[0]), 't1_hi': float(x1[-1]),
        'mu2':   float(s2),   'r2_2': float(r2 ** 2), 'n2': int(n - best_i),
        't2_lo': float(x2[0]), 't2_hi': float(x2[-1]),
        't_break':     float(tw[best_i]),
        'delta_mu':    float(s1 - s2),
        'rss_single':  rss_1,
        'rss_piecewise': rss_2,
        'f_stat':  f_stat,
        'p_val':   p_val,
        'mu_single': float(s0),
        'r2_single': r2_single,
    }
