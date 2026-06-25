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


def loglinear_fit(tv, ov, t_lo=None, t_hi=None, mode='steepest', min_pts=None):
    """Find the log-linear window in the time interval [t_lo, t_hi].

    mode='steepest' (default) — highest-slope window with R² ≥ threshold and
                      length ≥ min_pts; ties broken by length.  Used for both
                      Phase 1 (min_pts=10, avoids picking a late, slower portion
                      of the exponential phase) and Phase 2 (min_pts=5, captures
                      the true exponential peak above the Phase 1 shoulder).
    mode='longest'  — longest window with R² ≥ threshold and slope > SLOPE_MIN;
                      kept for reference but not used by default.

    min_pts — minimum window length (default: MIN_PTS=5).
              Use 10 for Phase 1 / monophasic (forces a substantive window that
              sits on the early exponential phase for all isolates consistently).
              Use 5 for Phase 2 (short peak is acceptable).

    Threshold starts at R2_START and relaxes to R2_FLOOR in steps of 0.005.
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
    threshold  = R2_START

    while threshold >= R2_FLOOR and best_len < mp:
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
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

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
        mu_ll, r2, npts, _, _ = loglinear_fit(tv, ov, mode='steepest', min_pts=10)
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
    biphasic_fits = {}   # store fit results for figure generation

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
            # Phase 1: 'steepest' + min_pts=10 ensures the window lands on the
            # early exponential phase for all isolates, not a later slower portion.
            mu_ph1, r2_1, n1, tw1_lo, tw1_hi = loglinear_fit(
                tv, ov, t_hi=t_break, mode='steepest', min_pts=10)
            # Phase 2: 'steepest' + min_pts=5 captures the true exponential peak
            # above the Phase 1 shoulder (short window is acceptable here).
            mu_ph2, r2_2, n2, tw2_lo, tw2_hi = loglinear_fit(
                tv, ov, t_lo=t_break, mode='steepest')
            k1 = float(np.interp(t_break, tv, ov))
            k2 = float(np.max(ov[tv >= t_break]))
            biphasic_fits[name] = dict(
                tv=tv, ov=ov, t_break=t_break,
                tw1_lo=tw1_lo, tw1_hi=tw1_hi, mu_ph1=mu_ph1,
                tw2_lo=tw2_lo, tw2_hi=tw2_hi, mu_ph2=mu_ph2,
            )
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
            mu_ll, r2, npts, _, _ = loglinear_fit(tv, ov, mode='steepest', min_pts=10)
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

    # --- Diagnostic figure: ln(OD) with selected windows highlighted ---
    if biphasic_fits:
        outdir = "analyses/strain_dynamics/growth_curves"
        os.makedirs(outdir, exist_ok=True)
        figpath = os.path.join(
            outdir,
            "Growth_curve_efaecium_20260614_ST736_loglinear_windows.png")

        fig, axes = plt.subplots(1, len(biphasic_fits), figsize=(5 * len(biphasic_fits), 4),
                                 sharey=False)
        if len(biphasic_fits) == 1:
            axes = [axes]

        for ax, (name, fit) in zip(axes, biphasic_fits.items()):
            tv, ov = fit['tv'], fit['ov']
            t_break = fit['t_break']

            # All data (log scale)
            valid = ov > MIN_OD
            ax.plot(tv[valid], np.log(ov[valid]), 'o', color='#cccccc',
                    ms=4, zorder=1, label='Data')

            # Phase 1 selected window
            if np.isfinite(fit['tw1_lo']):
                w1 = (tv >= fit['tw1_lo']) & (tv <= fit['tw1_hi']) & valid & (tv <= t_break)
                ax.plot(tv[w1], np.log(ov[w1]), 'o', color='#2166ac',
                        ms=6, zorder=3, label=f"Ph1 fit (μ={fit['mu_ph1']:.3f} h⁻¹)")
                if w1.sum() >= 2:
                    t_fit = np.array([tv[w1].min(), tv[w1].max()])
                    coef  = np.polyfit(tv[w1], np.log(np.clip(ov[w1], 1e-6, None)), 1)
                    ax.plot(t_fit, np.polyval(coef, t_fit), '-', color='#2166ac', lw=2, zorder=4)

            # Phase 2 selected window
            if np.isfinite(fit['tw2_lo']):
                w2 = (tv >= fit['tw2_lo']) & (tv <= fit['tw2_hi']) & valid & (tv >= t_break)
                ax.plot(tv[w2], np.log(ov[w2]), 's', color='#d6604d',
                        ms=6, zorder=3, label=f"Ph2 fit (μ={fit['mu_ph2']:.3f} h⁻¹)")
                if w2.sum() >= 2:
                    t_fit = np.array([tv[w2].min(), tv[w2].max()])
                    coef  = np.polyfit(tv[w2], np.log(np.clip(ov[w2], 1e-6, None)), 1)
                    ax.plot(t_fit, np.polyval(coef, t_fit), '-', color='#d6604d', lw=2, zorder=4)

            ax.axvline(t_break, color='#888888', ls='--', lw=1,
                       label=f"t_break = {t_break:.1f} h")
            ax.set_xlabel('Time (h)')
            ax.set_ylabel('ln(OD₆₀₀)')
            ax.set_title(name)
            ax.legend(fontsize=8, loc='lower right')

        fig.suptitle('ST736 — log-linear fit windows\n'
                     '(Phase 1: steepest ≥10 pts; Phase 2: steepest ≥5 pts)', fontsize=10)
        fig.tight_layout()
        fig.savefig(figpath, dpi=150, bbox_inches='tight')
        plt.close(fig)
        print(f"\nDiagnostic figure saved: {figpath}")


if __name__ == "__main__":
    main()
