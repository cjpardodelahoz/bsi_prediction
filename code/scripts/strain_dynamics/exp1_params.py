"""
Piecewise log-linear parameter estimation for Experiment 1
(Growth_curve_efaecium_20260614.xlsx, antibiotic-free BHI).

Same R²-based window algorithm as dose_response_params.py.
Replaces the SG-peak μ(t) estimates previously used for:
  - the summary table (CP18, CP30, CP1 μ_max comparison)
  - the biphasic table Phase 1 and Phase 2 μ_peak for CP30, CP31

For CP30 and CP31 the phase boundary is detected with detect_boundary
(same algorithm as the original biphasic_boundary.py run that produced
the QMD figures). Phase 1 and Phase 2 windows are then fitted separately.
"""

import sys, os, warnings
import numpy as np
import pandas as pd
from scipy.signal import savgol_filter, find_peaks

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "..", "..", "software", "custom"))
from biphasic_boundary import read_plate_data, detect_boundary

XLSX   = "data/lab_raw/growth/Growth_curve_efaecium_20260614.xlsx"
MIN_OD     = 0.02
SG_W       = 11
SG_O       = 3
R2_START   = 0.999
R2_FLOOR   = 0.980
MIN_PTS    = 5
SLOPE_MIN  = 0.05   # h⁻¹

# Isolate → (rows, col) ; blank = col10 rows C-F
MONOPHASIC = {
    "CP18": (["C", "D", "E", "F"], 2),
    "CP19": (["C", "D", "E", "F"], 3),
    "CP20": (["C", "D", "E", "F"], 4),
    "CP21": (["C", "D", "E", "F"], 5),
    "CP23": (["C", "D", "E", "F"], 6),
    "CP1":  (["C", "D", "E", "F"], 9),
}
BIPHASIC = {
    "CP30": (["C", "D", "E", "F"], 7),
    "CP31": (["C", "D", "E", "F"], 8),
}
BLANK_ROWS = ["C", "D", "E", "F"]
BLANK_COL  = 10


def smooth_mu(tv, ov):
    start = int(np.argmax(ov > MIN_OD))
    tw, ow = tv[start:], ov[start:]
    wl = min(SG_W, len(ow) - (1 - len(ow) % 2))
    wl = max(wl, SG_O + 2 if (SG_O + 2) % 2 == 1 else SG_O + 3)
    ods = savgol_filter(np.clip(ow, 1e-6, None), wl, SG_O)
    mu  = savgol_filter(np.gradient(np.log(ods), tw), wl, SG_O)
    return tw, mu


def loglinear_fit(tv, ov, t_lo=None, t_hi=None):
    """Longest window with R² >= threshold and slope > SLOPE_MIN.
    Threshold starts at R2_START and relaxes to R2_FLOOR in steps of 0.005.
    Returns (slope, R², n_pts) or (nan, nan, 0).
    """
    mask = np.ones(len(tv), dtype=bool)
    if t_lo is not None:
        mask &= tv >= t_lo
    if t_hi is not None:
        mask &= tv <= t_hi
    mask &= ov > MIN_OD

    tw, ow = tv[mask], ov[mask]
    if len(tw) < MIN_PTS:
        return np.nan, np.nan, 0

    ln_ow = np.log(np.clip(ow, 1e-6, None))
    n = len(tw)

    pT  = np.concatenate([[0], np.cumsum(tw)])
    pL  = np.concatenate([[0], np.cumsum(ln_ow)])
    pT2 = np.concatenate([[0], np.cumsum(tw ** 2)])
    pTL = np.concatenate([[0], np.cumsum(tw * ln_ow)])
    pL2 = np.concatenate([[0], np.cumsum(ln_ow ** 2)])

    best_len = 0
    best_slope = np.nan
    best_r2 = np.nan
    threshold = R2_START

    while threshold >= R2_FLOOR and best_len < MIN_PTS:
        for i in range(n - MIN_PTS + 1):
            for j in range(i + MIN_PTS, n + 1):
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
                if r2 >= threshold and (
                    m > best_len or (m == best_len and r2 > best_r2)
                ):
                    best_len = m
                    best_slope = slope
                    best_r2 = r2
        if best_len >= MIN_PTS:
            break
        threshold -= 0.005

    if best_len < MIN_PTS:
        return np.nan, np.nan, 0
    return float(best_slope), float(best_r2), int(best_len)


def main():
    df    = read_plate_data(XLSX)
    tc    = next(c for c in df.columns if "time" in str(c).lower())
    tarr  = (pd.to_numeric(df[tc], errors="coerce") / 3600).values.astype(float)
    wcols = [c for c in df.columns if isinstance(c, str) and len(c) >= 2
             and c[0].isalpha() and any(ch.isdigit() for ch in c)]
    dw    = df[wcols].apply(pd.to_numeric, errors="coerce")

    blank_wells = [f"{r}{BLANK_COL}" for r in BLANK_ROWS if f"{r}{BLANK_COL}" in dw.columns]
    if blank_wells:
        dw = dw.subtract(dw[blank_wells].mean(axis=1), axis=0)

    def get_od(rows, col):
        wells = [f"{r}{col}" for r in rows if f"{r}{col}" in dw.columns]
        od = dw[wells].astype(float).mean(axis=1).values
        valid = np.isfinite(tarr) & np.isfinite(od)
        return tarr[valid], od[valid]

    rows_out = []

    # --- Monophasic isolates ---
    for name, (rows, col) in MONOPHASIC.items():
        tv, ov = get_od(rows, col)
        mu_ll, r2, npts = loglinear_fit(tv, ov)
        plateau = float(np.max(ov))
        rows_out.append({
            "Isolate": name, "Phase": "1",
            "mu_loglin (h-1)": round(mu_ll, 3) if np.isfinite(mu_ll) else "—",
            "R²": round(r2, 4) if np.isfinite(r2) else "—",
            "n_pts": npts,
            "t_break (h)": "—",
            "Plateau OD": round(plateau, 3),
        })

    # --- Biphasic isolates (CP30, CP31) ---
    for name, (rows, col) in BIPHASIC.items():
        tv, ov = get_od(rows, col)
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                t_break, _, _, _, peaks, _, _ = detect_boundary(
                    tv, ov, min_od=MIN_OD, sg_window=SG_W, sg_order=SG_O,
                    prominence=0.05, peak_distance=5)
        except Exception:
            peaks = []
            t_break = np.nan

        if len(peaks) >= 2:
            mu_ph1, r2_1, n1 = loglinear_fit(tv, ov, t_hi=t_break)
            mu_ph2, r2_2, n2 = loglinear_fit(tv, ov, t_lo=t_break)
            k1 = float(np.interp(t_break, tv, ov))        # Phase 1 plateau = OD at boundary
            k2 = float(np.max(ov[tv >= t_break]))          # Phase 2 plateau = max OD after break
            rows_out.append({
                "Isolate": name, "Phase": "1",
                "mu_loglin (h-1)": round(mu_ph1, 3) if np.isfinite(mu_ph1) else "—",
                "R²": round(r2_1, 4) if np.isfinite(r2_1) else "—",
                "n_pts": n1,
                "t_break (h)": round(t_break, 2),
                "Plateau OD": round(k1, 3),
            })
            rows_out.append({
                "Isolate": name, "Phase": "2",
                "mu_loglin (h-1)": round(mu_ph2, 3) if np.isfinite(mu_ph2) else "—",
                "R²": round(r2_2, 4) if np.isfinite(r2_2) else "—",
                "n_pts": n2,
                "t_break (h)": "—",
                "Plateau OD": round(k2, 3),
            })
        else:
            mu_ll, r2, npts = loglinear_fit(tv, ov)
            plateau = float(np.max(ov))
            rows_out.append({
                "Isolate": name, "Phase": "1 (no boundary)",
                "mu_loglin (h-1)": round(mu_ll, 3) if np.isfinite(mu_ll) else "—",
                "R²": round(r2, 4) if np.isfinite(r2) else "—",
                "n_pts": npts,
                "t_break (h)": "—",
                "Plateau OD": round(plateau, 3),
            })

    result = pd.DataFrame(rows_out)
    print(result.to_string(index=False))


if __name__ == "__main__":
    main()
