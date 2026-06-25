"""
Piecewise log-linear parameter estimation for Experiment 2 dose-response.

For each strain × concentration:
  - mu_ph1: OLS slope of ln(OD) vs t in the Phase 1 exponential window.
    Window: ascending OD phase, OD in [OD_LO, EXP_FRAC × phase1_plateau].
    Falls back to (ow >= OD_LO) & ascending if fewer than 3 points survive.
  - t_break: Phase 1/2 boundary for CP30 (ST736), detected via the μ(t)
    valley using the same detect_boundary algorithm as Experiment 1.
    "—" when only one peak is found (growth suppressed at intermediate
    ampicillin concentrations).
  - mu_ph2: OLS slope of ln(OD) vs t in the Phase 2 ascending window
    (CP30 only; "—" when no Phase 2 is detected).
  - Plateau OD: OD at the first time μ(t) drops below MU_FLOOR after the
    last growth-rate peak, averaged over the following 1 h.
"""

import sys, os, warnings
import numpy as np
import pandas as pd
from scipy.signal import savgol_filter, find_peaks

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "..", "..", "software", "custom"))
from biphasic_boundary import read_plate_data, detect_boundary

XLSX    = "data/lab_raw/growth/Growth_curve_efaecium_20260618.xlsx"
OUTCSV  = ("analyses/strain_dynamics/growth_curves/"
           "Growth_curve_efaecium_20260618_dose_response_parameters.csv")
MIN_OD     = 0.02   # exclude pre-growth time points
SG_W       = 11
SG_O       = 3
MU_FLOOR   = 0.02
R2_START   = 0.999  # initial R² threshold for exponential window search
R2_FLOOR   = 0.980  # lower bound; threshold relaxes in steps of 0.005
MIN_PTS    = 5      # minimum number of points for a valid window
SLOPE_MIN  = 0.05   # h⁻¹ — exclude flat/stationary windows

STRAINS = {
    "CP18 (ST18)":  ("B", "E"),
    "CP30 (ST736)": ("C", "F"),
    "CP1 (ST17)":   ("D", "G"),
}
CONCS = [
    ("256", 2), ("128", 3), ("64", 4), ("32", 5),
    ("16",  6), ("8",   7), ("4",  8), ("2",  9), ("0 ctrl", 10),
]


def smooth_mu(tv, ov):
    """Savitzky-Golay smoothing of OD and numerical derivative → μ(t)."""
    start = int(np.argmax(ov > MIN_OD))
    tw, ow = tv[start:], ov[start:]
    wl = min(SG_W, len(ow) - (1 - len(ow) % 2))
    wl = max(wl, SG_O + 2 if (SG_O + 2) % 2 == 1 else SG_O + 3)
    ods = savgol_filter(np.clip(ow, 1e-6, None), wl, SG_O)
    mu  = savgol_filter(np.gradient(np.log(ods), tw), wl, SG_O)
    return tw, mu, start


def plateau_od(tv, ov, tw, mu):
    """OD at first time μ(t) < MU_FLOOR after last growth peak, averaged over 1 h."""
    peaks, _ = find_peaks(mu, prominence=0.03, distance=3)
    if len(peaks) == 0:
        return float(np.max(ov))
    t_last_peak = tw[peaks[-1]]
    after = tw > t_last_peak
    if not np.any(after):
        return float(np.max(ov))
    mu_after = mu[after]
    tw_after = tw[after]
    below = np.where(mu_after < MU_FLOOR)[0]
    if len(below) == 0:
        return float(np.max(np.interp(tw_after, tv, ov)))
    t_stop = tw_after[below[0]]
    mask = (tv >= t_stop) & (tv <= t_stop + 1.0)
    if np.sum(mask) == 0:
        mask = tv >= t_stop
    return float(np.mean(ov[mask][:5]))


def loglinear_fit(tv, ov, t_lo=None, t_hi=None, mode='steepest', min_pts=None):
    """Find the log-linear window where ln(OD) ~ t is linear with R² >= threshold.

    mode='steepest' (default) — highest-slope window; use min_pts=10 for Phase 1
                      (avoids picking a late, slower portion of the exponential
                      phase) and min_pts=5 for Phase 2.
    mode='longest'  — longest window; kept for reference.

    Returns (slope h⁻¹, R², n_pts, t_win_lo, t_win_hi)
    or (nan, nan, 0, nan, nan) on failure.
    """
    mp = min_pts if min_pts is not None else MIN_PTS

    mask = np.ones(len(tv), dtype=bool)
    if t_lo is not None:
        mask &= tv >= t_lo
    if t_hi is not None:
        mask &= tv <= t_hi
    mask &= ov > MIN_OD

    tw, ow = tv[mask], ov[mask]
    if len(tw) < mp:
        return np.nan, np.nan, 0, np.nan, np.nan

    ln_ow = np.log(np.clip(ow, 1e-6, None))
    n = len(tw)

    # Pre-compute prefix sums for fast windowed OLS
    T  = tw
    L  = ln_ow
    pT  = np.concatenate([[0], np.cumsum(T)])
    pL  = np.concatenate([[0], np.cumsum(L)])
    pT2 = np.concatenate([[0], np.cumsum(T ** 2)])
    pTL = np.concatenate([[0], np.cumsum(T * L)])
    pL2 = np.concatenate([[0], np.cumsum(L ** 2)])

    best_len   = 0
    best_slope = np.nan
    best_r2    = np.nan
    t_win_lo   = np.nan
    t_win_hi   = np.nan
    threshold  = R2_START

    while threshold >= R2_FLOOR and best_len < mp:
        for i in range(n - mp + 1):
            for j in range(i + mp, n + 1):
                m = j - i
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
                if slope < SLOPE_MIN:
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


def main():
    df    = read_plate_data(XLSX)
    tc    = next(c for c in df.columns if "time" in str(c).lower())
    tarr  = (pd.to_numeric(df[tc], errors="coerce") / 3600).values.astype(float)
    wcols = [c for c in df.columns if isinstance(c, str) and len(c) >= 2
             and c[0].isalpha() and any(ch.isdigit() for ch in c)]
    dw    = df[wcols].apply(pd.to_numeric, errors="coerce")
    bp    = [w for w in dw.columns if w.endswith("11")]
    if bp:
        dw = dw.subtract(dw[bp].mean(axis=1), axis=0)

    rows = []
    for strain, (rA, rB) in STRAINS.items():
        is_cp30 = "ST736" in strain
        for conc_label, col in CONCS:
            wells = [f"{rA}{col}", f"{rB}{col}"]
            wok   = [w for w in wells if w in dw.columns]
            od    = dw[wok].astype(float).mean(axis=1).values
            valid = np.isfinite(tarr) & np.isfinite(od)
            tv, ov = tarr[valid], od[valid]

            tw, mu, _ = smooth_mu(tv, ov)
            plat      = plateau_od(tv, ov, tw, mu)
            mu_ph1 = np.nan; mu_ph2 = np.nan; t_break = np.nan

            if is_cp30:
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        t_break_val, _, _, _, peaks, _, _ = detect_boundary(
                            tv, ov, min_od=MIN_OD, sg_window=SG_W, sg_order=SG_O,
                            prominence=0.03, peak_distance=3)
                    if len(peaks) >= 2:
                        t_break = t_break_val
                        mu_ph1, _, _, _, _ = loglinear_fit(
                            tv, ov, t_hi=t_break, mode='steepest', min_pts=10)
                        mu_ph2, _, _, _, _ = loglinear_fit(
                            tv, ov, t_lo=t_break, mode='steepest')
                    else:
                        # Single-phase or suppressed biphasic: fit whole curve
                        mu_ph1, _, _, _, _ = loglinear_fit(
                            tv, ov, mode='steepest', min_pts=10)
                except Exception:
                    mu_ph1, _, _, _, _ = loglinear_fit(
                        tv, ov, mode='steepest', min_pts=10)
            else:
                mu_ph1, _, _, _, _ = loglinear_fit(
                    tv, ov, mode='steepest', min_pts=10)

            rows.append({
                "Isolate":            strain,
                "Ampicillin (ug/mL)": conc_label,
                "mu_ph1 (h-1)":       round(mu_ph1, 3) if np.isfinite(mu_ph1) else "—",
                "t_break (h)":        round(t_break, 2) if np.isfinite(t_break) else "—",
                "mu_ph2 (h-1)":       round(mu_ph2, 3) if np.isfinite(mu_ph2) else "—",
                "Plateau OD":         round(plat,   3),
            })

    result = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(OUTCSV), exist_ok=True)
    result.to_csv(OUTCSV, index=False)
    print(result.to_string(index=False))


if __name__ == "__main__":
    main()
