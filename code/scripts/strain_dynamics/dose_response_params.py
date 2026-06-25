import sys, os, warnings
import numpy as np
import pandas as pd
from scipy.signal import savgol_filter, find_peaks
from scipy.optimize import curve_fit

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "..", "..", "software", "custom"))
from biphasic_boundary import read_plate_data, detect_boundary, fit_phase1

XLSX    = "data/lab_raw/growth/Growth_curve_efaecium_20260618.xlsx"
OUTCSV  = ("analyses/strain_dynamics/growth_curves/"
           "Growth_curve_efaecium_20260618_dose_response_parameters.csv")
MIN_OD   = 0.02
SG_W     = 11
SG_O     = 3
MU_FLOOR = 0.02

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
    start = int(np.argmax(ov > MIN_OD))
    tw, ow = tv[start:], ov[start:]
    wl = min(SG_W, len(ow) - (1 - len(ow) % 2))
    wl = max(wl, SG_O + 2 if (SG_O + 2) % 2 == 1 else SG_O + 3)
    ods = savgol_filter(np.clip(ow, 1e-6, None), wl, SG_O)
    mu  = savgol_filter(np.gradient(np.log(ods), tw), wl, SG_O)
    return tw, mu, start


def plateau_od(tv, ov, tw, mu):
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


def logistic4(t, K, r, lag, y0):
    return K / (1 + ((K - y0) / y0) * np.exp(-r * (t - lag)))


def fit_logistic_full(tv, ov):
    try:
        K0  = ov.max()
        y00 = max(float(ov[0]), 0.005)
        popt, _ = curve_fit(logistic4, tv, ov, p0=[K0, 1.0, 0.5, y00],
                            bounds=([0.001, 0.001, 0, 0.0001], [2, 10, 5, 1.0]),
                            maxfev=8000)
        return popt
    except Exception:
        return (np.nan,) * 4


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
            plat = plateau_od(tv, ov, tw, mu)
            r_out = np.nan; mu_peak = np.nan; t_break = np.nan

            if is_cp30:
                try:
                    with warnings.catch_warnings():
                        warnings.simplefilter("ignore")
                        t_break, _, mu_sm, t_work, peaks, _, _ = detect_boundary(
                            tv, ov, min_od=MIN_OD, sg_window=SG_W, sg_order=SG_O,
                            prominence=0.03, peak_distance=3)
                    if len(peaks) >= 2:
                        p1 = fit_phase1(tv[tv <= t_break], ov[tv <= t_break])
                        if p1 is not None:
                            _, r_out, _, _ = p1
                        mu_p1 = mu_sm[t_work <= t_break]
                        mu_peak = float(mu_p1.max()) if len(mu_p1) else np.nan
                    else:
                        _, r_out, _, _ = fit_logistic_full(tv, ov)
                        mu_peak = float(mu.max())
                        t_break = np.nan
                except Exception:
                    _, r_out, _, _ = fit_logistic_full(tv, ov)
                    mu_peak = float(mu.max())
                    t_break = np.nan
            else:
                _, r_out, _, _ = fit_logistic_full(tv, ov)
                mu_peak = float(mu.max())

            rows.append({
                "Isolate":            strain,
                "Ampicillin (ug/mL)": conc_label,
                "r Phase1 (h-1)":     round(r_out,   3) if np.isfinite(r_out)   else "—",
                "mu_peak (h-1)":      round(mu_peak, 3) if np.isfinite(mu_peak) else "—",
                "t_break (h)":        round(t_break, 2) if np.isfinite(t_break) else "—",
                "Plateau OD":         round(plat,    3),
            })

    result = pd.DataFrame(rows)
    os.makedirs(os.path.dirname(OUTCSV), exist_ok=True)
    result.to_csv(OUTCSV, index=False)
    print(result.to_string(index=False))


if __name__ == "__main__":
    main()
