#!/usr/bin/env python3
"""
biphasic_boundary.py — Detect biphasic growth phase boundaries, fit a
four-parameter logistic to Phase 1, and characterise Phase 2 from the μ(t)
curve peak (model-free Monod approach).

Boundary detection uses the valley of the specific growth rate
μ(t) = d(ln OD)/dt between its two peaks, then fits a four-parameter
logistic to Phase 1 only.  Phase 2 is characterised by reading μ_peak
directly from the second μ(t) peak — equivalent to the slope of the
log-linear (ln OD vs t) plot in the Phase 2 exponential window.

Usage
-----
    python3 software/custom/biphasic_boundary.py <xlsx> \\
        --blank-wells col10 \\
        --grouping "CP30=col7" --grouping "CP31=col8" \\
        --outdir analyses/strain_dynamics/growth_curves/ \\
        --suffix ST736_biphasic

Arguments
---------
xlsx            : Tecan Spark Excel export (same format as plot_growth.py)
--blank-wells   : Comma-separated well IDs or colN specifiers for blank subtraction
--grouping      : NAME=WellSpec pairs (same syntax as plot_growth.py). Repeatable.
--outdir        : Output directory (created if absent)
--suffix        : Suffix appended to all output filenames
--min-od        : Exclude time points with OD below this before computing μ(t).
                  Default 0.02. Increase if early noise is a problem.
--sg-window     : Savitzky-Golay window length (odd integer, default 11).
--sg-order      : Savitzky-Golay polynomial order (default 3).
--prominence    : Minimum peak prominence in μ(t) to count as a phase peak
                  (h⁻¹, default 0.05).
--peak-distance : Minimum time-step separation between detected peaks (default 5).

Outputs (per grouping name)
---------------------------
  <outdir>/<stem>_<suffix>_<name>_biphasic.png   — OD + μ(t) diagnostic figure
  <outdir>/<stem>_<suffix>_biphasic_parameters.csv — per-strain, per-phase params
"""
import argparse, os, sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec
from scipy.signal import savgol_filter, find_peaks
from scipy.optimize import curve_fit


# ── I/O helpers (shared logic with plot_growth.py) ───────────────────────────

def find_header_row(path: str) -> int:
    tmp = pd.read_excel(path, header=None, nrows=200)
    rows = tmp[tmp.iloc[:, 0] == "Cycle Nr."].index.tolist()
    if not rows:
        raise ValueError('Could not find "Cycle Nr." in column A.')
    return rows[0]


def read_plate_data(path: str) -> pd.DataFrame:
    hr = find_header_row(path)
    df = pd.read_excel(path, header=hr)
    fc = df.columns[0]
    end = df[df[fc].astype(str).str.contains("End Time", na=False)].index
    if len(end):
        df = df.loc[:end[0] - 1].copy()
    return df


def parse_well_list(s: str, df_cols) -> list:
    wells = []
    for item in [x.strip() for x in s.split(",") if x.strip()]:
        if item.lower().startswith("col"):
            try:
                n = int(item[3:])
                wells.extend([f"{r}{n}" for r in "ABCDEFGH" if f"{r}{n}" in df_cols])
            except Exception:
                pass
        elif item in df_cols:
            wells.append(item)
    return wells


def parse_groupings(grouping_strs, df_cols) -> dict:
    groups = {}
    for s in grouping_strs or []:
        if "=" not in s:
            raise ValueError(f"Grouping must be NAME=WellSpec. Got: {s}")
        name, wells_str = s.split("=", 1)
        wl = parse_well_list(wells_str, df_cols)
        if wl:
            groups[name.strip()] = wl
    return groups


def compute_mean(df_wells, cols):
    return df_wells[cols].astype(float).mean(axis=1).values


# ── Growth models ─────────────────────────────────────────────────────────────

def logistic4(t, K, r, lag, y0):
    """Four-parameter logistic: lower asymptote y0, upper K."""
    return K / (1 + ((K - y0) / y0) * np.exp(-r * (t - lag)))


def logistic_shifted_p2(t, K, r, t_mid, od_break):
    """Shifted logistic for Phase 2 — retained for reference / future use."""
    return od_break + (K - od_break) / (1 + np.exp(-r * (t - t_mid)))


def fit_phase1(time, od):
    """Fit four-parameter logistic to Phase 1 data."""
    mask = ~np.isnan(time) & ~np.isnan(od) & (od > 0)
    t, y = np.array(time)[mask], np.array(od)[mask]
    if len(t) < 6:
        return None
    y0g   = float(np.min(y))
    Kg    = float(np.max(y))
    noise = float(np.std(y[:5])) if len(y) >= 5 else 0.01
    lag_c = t[y > y0g + 2 * noise]
    lagg  = float(lag_c[0]) if len(lag_c) else float(t[0])
    try:
        popt, _ = curve_fit(
            logistic4, t, y,
            p0=[Kg, 1.0, lagg, y0g],
            bounds=([0, 0, 0, 0], [np.inf, np.inf, float(np.max(t)), np.inf]),
            maxfev=10000,
        )
        return popt  # K, r, lag, y0
    except Exception as e:
        print(f"  Phase 1 fit failed: {e}", file=sys.stderr)
        return None


# ── Boundary detection ───────────────────────────────────────────────────────

def detect_boundary(time_arr, od_mean, min_od=0.02, sg_window=11,
                    sg_order=3, prominence=0.05, peak_distance=5):
    """
    Find the phase boundary as the valley of μ(t) = d(ln OD)/dt between
    the two largest specific-growth-rate peaks.

    Returns
    -------
    t_break    : float, time (h) of the phase boundary
    od_break   : float, blank-corrected mean OD at t_break
    mu_smooth  : array, smoothed μ(t) over the working time window
    t_work     : array, time values for mu_smooth
    peaks      : array, indices into t_work of the detected μ peaks
    start_idx  : int, index into original arrays where t_work begins
    valley_idx : int, index into t_work of the detected valley
    """
    start_idx = int(np.argmax(od_mean > min_od))
    t_work  = time_arr[start_idx:]
    od_work = od_mean[start_idx:]

    # Savitzky-Golay window must be odd and ≤ n_points
    wl = min(sg_window, len(od_work) - (1 - len(od_work) % 2))
    wl = max(wl, sg_order + 2 if (sg_order + 2) % 2 == 1 else sg_order + 3)

    od_smooth = savgol_filter(np.clip(od_work, 1e-6, None), wl, sg_order)
    mu        = np.gradient(np.log(od_smooth), t_work)
    mu_smooth = savgol_filter(mu, wl, sg_order)

    peaks, _ = find_peaks(mu_smooth, prominence=prominence, distance=peak_distance)

    if len(peaks) >= 2:
        p1, p2       = peaks[0], peaks[1]
        valley_rel   = int(np.argmin(mu_smooth[p1:p2]))
        valley_idx   = p1 + valley_rel
    elif len(peaks) == 1:
        # Fallback: look for minimum of dOD/dt after the single peak
        dod         = np.gradient(od_smooth, t_work)
        valley_idx  = int(np.argmin(dod[peaks[0]:]) + peaks[0])
        print("  Warning: only 1 μ peak found; using dOD/dt minimum as fallback.",
              file=sys.stderr)
    else:
        valley_idx = len(t_work) // 2
        print("  Warning: no μ peaks found; using midpoint as fallback.",
              file=sys.stderr)

    t_break  = float(t_work[valley_idx])
    od_break = float(od_mean[start_idx + valley_idx])
    return t_break, od_break, mu_smooth, t_work, peaks, start_idx, valley_idx


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    p = argparse.ArgumentParser(
        description="Detect biphasic growth phase boundaries and fit two logistic models.",
        formatter_class=argparse.RawDescriptionHelpFormatter,
        epilog=__doc__,
    )
    p.add_argument("xlsx",              help="Tecan Spark Excel export.")
    p.add_argument("--blank-wells",     default="", help="Wells/colN for blank subtraction.")
    p.add_argument("--grouping", action="append", default=[],
                   help='NAME=WellSpec. Repeatable.')
    p.add_argument("--outdir",          default=".", help="Output directory.")
    p.add_argument("--suffix",          default="",  help="Filename suffix.")
    p.add_argument("--min-od",    type=float, default=0.02,
                   help="Exclude points below this OD before computing μ(t). Default 0.02.")
    p.add_argument("--sg-window", type=int,   default=11,
                   help="Savitzky-Golay window length (odd integer). Default 11.")
    p.add_argument("--sg-order",  type=int,   default=3,
                   help="Savitzky-Golay polynomial order. Default 3.")
    p.add_argument("--prominence", type=float, default=0.05,
                   help="Min μ(t) peak prominence to count as a phase. Default 0.05.")
    p.add_argument("--peak-distance", type=int, default=5,
                   help="Min time-step separation between μ peaks. Default 5.")
    args = p.parse_args()

    # ── Load data ──────────────────────────────────────────────────────────────
    df     = read_plate_data(args.xlsx)
    time_c = next(c for c in df.columns if "time" in str(c).lower())
    time   = pd.to_numeric(df[time_c], errors="coerce") / 3600  # s → h

    potential_wells = [c for c in df.columns
                       if isinstance(c, str) and len(c) >= 2
                       and c[0].isalpha() and any(ch.isdigit() for ch in c)]
    df_wells = df[potential_wells].apply(pd.to_numeric, errors="coerce")
    time_arr = time.values.astype(float)

    blank_wells = parse_well_list(args.blank_wells, df_wells.columns)
    if blank_wells:
        bp = [w for w in blank_wells if w in df_wells.columns]
        if bp:
            df_wells = df_wells.subtract(df_wells[bp].mean(axis=1), axis=0)

    groups = parse_groupings(args.grouping, df_wells.columns)
    if not groups:
        raise SystemExit("No valid groupings found — check --grouping arguments.")

    os.makedirs(args.outdir, exist_ok=True)
    base_stem  = os.path.splitext(os.path.basename(args.xlsx))[0]
    suffix_tag = f"_{args.suffix}" if args.suffix else ""
    param_rows = []
    all_data   = []  # caches per-grouping results for the combined figure

    # ── Per-grouping analysis ──────────────────────────────────────────────────
    for name, wells in groups.items():
        wells_ok = [w for w in wells if w in df_wells.columns]
        od_mean  = compute_mean(df_wells, wells_ok)

        print(f"\n{'='*60}\n{name}")

        t_break, od_break, mu_smooth, t_work, peaks, start_idx, valley_idx = \
            detect_boundary(time_arr, od_mean,
                            min_od=args.min_od,
                            sg_window=args.sg_window,
                            sg_order=args.sg_order,
                            prominence=args.prominence,
                            peak_distance=args.peak_distance)

        peak_t = t_work[peaks] if len(peaks) else np.array([])
        print(f"  μ(t) peaks at t = {peak_t.round(2)} h")
        print(f"  Phase boundary: t = {t_break:.2f} h, OD = {od_break:.3f}")

        mask1 = time_arr <= t_break

        p1_fit = fit_phase1(time_arr[mask1], od_mean[mask1])

        if p1_fit is not None:
            print(f"  Phase 1 (t \u2264 {t_break:.1f} h): "
                  f"r={p1_fit[1]:.3f} h\u207b\u00b9, K={p1_fit[0]:.3f}, lag={p1_fit[2]:.2f} h")
            param_rows.append(dict(grouping=name, phase=1,
                                   t_max=round(t_break, 2),
                                   r=p1_fit[1], K=p1_fit[0],
                                   lag=p1_fit[2], y0=p1_fit[3]))

        # Phase 2: characterise from the \u03bc(t) peak (model-free Monod approach)
        mu2_peak = mu2_t = K2_obs = None
        if len(peaks) >= 2:
            mu2_peak = float(mu_smooth[peaks[1]])
            mu2_t    = float(t_work[peaks[1]])
            K2_obs   = float(np.nanmax(od_mean[time_arr > t_break]))
            print(f"  Phase 2 \u03bc peak (from \u03bc(t)): "
                  f"\u03bc_peak = {mu2_peak:.3f} h\u207b\u00b9 at t = {mu2_t:.2f} h, "
                  f"K\u2082 (obs. plateau) = {K2_obs:.3f}")
            param_rows.append(dict(grouping=name, phase=2,
                                   t_min=round(t_break, 2),
                                   mu_peak=round(mu2_peak, 4),
                                   t_mu_peak=round(mu2_t, 2),
                                   K2_plateau=round(K2_obs, 4)))

        # ── Diagnostic figure (3 panels: OD, ln OD, μ(t)) ────────────────────
        fig = plt.figure(figsize=(10, 11))
        gs  = gridspec.GridSpec(3, 1, hspace=0.5)

        # Top: OD with Phase 1 logistic fit
        ax1 = fig.add_subplot(gs[0])
        ax1.plot(time_arr, od_mean, "o", ms=3, color="#888", alpha=0.6, label="data (mean)")
        if p1_fit is not None:
            t_f1 = np.linspace(time_arr[mask1][0], t_break, 300)
            ax1.plot(t_f1, logistic4(t_f1, *p1_fit), "b-", lw=2,
                     label=f"Phase 1: r={p1_fit[1]:.3f} h\u207b\u00b9, K={p1_fit[0]:.3f}")
        ax1.axvline(t_break, ls="--", color="k", lw=1, alpha=0.7,
                    label=f"boundary t={t_break:.1f} h")
        ax1.set_xlabel("Time (h)"); ax1.set_ylabel("OD\u2086\u2080\u2080")
        ax1.set_title(f"{name} \u2014 OD\u2086\u2080\u2080 with Phase 1 logistic fit")
        ax1.legend(fontsize=8); ax1.grid(True)
        ax1.set_xticks(np.arange(0, max(time_arr) + 2, 4))

        # Middle: ln(OD) — log-linear view
        ax_ln = fig.add_subplot(gs[1])
        od_pos = np.where(od_mean > 0, od_mean, np.nan)
        ax_ln.plot(time_arr, np.log(od_pos), "o", ms=3, color="#888",
                   alpha=0.6, label="ln(OD) data")
        if p1_fit is not None:
            t_f1 = np.linspace(time_arr[mask1][0], t_break, 300)
            ax_ln.plot(t_f1, np.log(np.clip(logistic4(t_f1, *p1_fit), 1e-9, None)),
                       "b-", lw=2, label="Phase 1 fit")
        ax_ln.axvline(t_break, ls="--", color="k", lw=1, alpha=0.7)
        # Annotate Phase 2 exponential slope from μ peak
        if mu2_peak is not None:
            idx_p2 = int(np.argmin(np.abs(time_arr - mu2_t)))
            ln_p2  = float(np.log(max(od_mean[idx_p2], 1e-9)))
            t_ref  = np.array([mu2_t - 1.5, mu2_t + 1.5])
            ax_ln.plot(t_ref, ln_p2 + mu2_peak * (t_ref - mu2_t),
                       "r--", lw=1.8, alpha=0.85,
                       label=f"Phase 2 slope: \u03bc\u2082 \u2248 {mu2_peak:.2f} h\u207b\u00b9")
        ax_ln.set_xlabel("Time (h)")
        ax_ln.set_ylabel("ln(OD\u2086\u2080\u2080)")
        ax_ln.set_title(f"{name} \u2014 log-linear (exponential phase = straight line)")
        ax_ln.legend(fontsize=8); ax_ln.grid(True)
        ax_ln.set_xticks(np.arange(0, max(time_arr) + 2, 4))

        # Bottom: μ(t) with peaks and valley
        ax2 = fig.add_subplot(gs[2])
        ax2.plot(t_work, mu_smooth, "k-", lw=1.5, label="μ(t) smoothed")
        if len(peaks):
            ax2.plot(t_work[peaks], mu_smooth[peaks], "^", ms=8,
                     color="#E69F00", zorder=5, label="μ peaks")
        ax2.axvline(t_break, ls="--", color="k", lw=1, alpha=0.7,
                    label=f"boundary t={t_break:.1f} h")
        ax2.axhline(0, color="#999", lw=0.8)
        ax2.set_xlabel("Time (h)")
        ax2.set_ylabel("μ(t) = d(ln OD)/dt  [h⁻¹]")
        ax2.set_title(f"{name} — specific growth rate")
        ax2.legend(fontsize=8); ax2.grid(True)
        ax2.set_xticks(np.arange(0, max(time_arr) + 2, 4))

        fig.suptitle(f"Biphasic boundary detection — {name}", fontsize=11)
        fname = os.path.join(args.outdir,
                             f"{base_stem}{suffix_tag}_{name}_biphasic.png")
        fig.savefig(fname, dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"  Saved: {fname}")

        all_data.append(dict(
            name=name, od_mean=od_mean,
            t_break=t_break, od_break=od_break,
            p1_fit=p1_fit,
            mu2_peak=mu2_peak, mu2_t=mu2_t,
            mu_smooth=mu_smooth, t_work=t_work, peaks=peaks,
            mask1=mask1,
        ))

    # ── Combined figure (all groupings in one panel) ─────────────────────────
    if len(all_data) > 1:
        n   = len(all_data)
        fig, axes = plt.subplots(3, n, figsize=(6 * n, 11),
                                 sharey="row", sharex="col")
        for col, d in enumerate(all_data):
            nm      = d["name"]
            odm     = d["od_mean"]
            tb      = d["t_break"]
            p1      = d["p1_fit"]
            mu2_p   = d["mu2_peak"]
            mu2_tp  = d["mu2_t"]
            mums    = d["mu_smooth"]
            tw      = d["t_work"]
            pk      = d["peaks"]
            mk1     = d["mask1"]

            ax_od = axes[0, col]
            ax_ln = axes[1, col]
            ax_mu = axes[2, col]

            # OD + Phase 1 fit
            ax_od.plot(time_arr, odm, "o", ms=3, color="#888",
                       alpha=0.6, label="data")
            if p1 is not None:
                t_f1 = np.linspace(time_arr[mk1][0], tb, 300)
                ax_od.plot(t_f1, logistic4(t_f1, *p1), "b-", lw=2,
                           label=f"Phase 1  r={p1[1]:.2f} h\u207b\u00b9")
            ax_od.axvline(tb, ls="--", color="k", lw=1, alpha=0.7)
            ax_od.set_title(nm, fontsize=11, fontweight="bold")
            if col == 0:
                ax_od.set_ylabel("OD\u2086\u2080\u2080")
            ax_od.legend(fontsize=8)
            ax_od.grid(True)
            ax_od.set_xticks(np.arange(0, max(time_arr) + 2, 4))

            # ln(OD) — log-linear view
            od_pos = np.where(odm > 0, odm, np.nan)
            ax_ln.plot(time_arr, np.log(od_pos), "o", ms=3, color="#888",
                       alpha=0.6, label="ln(OD)")
            if p1 is not None:
                t_f1 = np.linspace(time_arr[mk1][0], tb, 300)
                ax_ln.plot(t_f1,
                           np.log(np.clip(logistic4(t_f1, *p1), 1e-9, None)),
                           "b-", lw=2, label="Phase 1 fit")
            ax_ln.axvline(tb, ls="--", color="k", lw=1, alpha=0.7)
            if mu2_p is not None:
                idx_p2 = int(np.argmin(np.abs(time_arr - mu2_tp)))
                ln_p2  = float(np.log(max(odm[idx_p2], 1e-9)))
                t_ref  = np.array([mu2_tp - 1.5, mu2_tp + 1.5])
                ax_ln.plot(t_ref, ln_p2 + mu2_p * (t_ref - mu2_tp),
                           "r--", lw=1.8, alpha=0.85,
                           label=f"\u03bc\u2082 \u2248 {mu2_p:.2f} h\u207b\u00b9")
            if col == 0:
                ax_ln.set_ylabel("ln(OD\u2086\u2080\u2080)")
            ax_ln.legend(fontsize=8)
            ax_ln.grid(True)
            ax_ln.set_xticks(np.arange(0, max(time_arr) + 2, 4))

            # μ(t)
            ax_mu.plot(tw, mums, "k-", lw=1.5, label="\u03bc(t)")
            if len(pk):
                ax_mu.plot(tw[pk], mums[pk], "^", ms=8,
                           color="#E69F00", zorder=5, label="\u03bc peaks")
            ax_mu.axvline(tb, ls="--", color="k", lw=1, alpha=0.7)
            ax_mu.axhline(0, color="#999", lw=0.8)
            ax_mu.set_xlabel("Time (h)")
            if col == 0:
                ax_mu.set_ylabel("\u03bc(t) = d(ln OD)/dt  [h\u207b\u00b9]")
            ax_mu.legend(fontsize=8)
            ax_mu.grid(True)
            ax_mu.set_xticks(np.arange(0, max(time_arr) + 2, 4))

        fig.suptitle("Biphasic boundary detection", fontsize=13)
        fig.tight_layout()
        fname_comb = os.path.join(
            args.outdir, f"{base_stem}{suffix_tag}_combined_biphasic.png")
        fig.savefig(fname_comb, dpi=300, bbox_inches="tight")
        plt.close(fig)
        print(f"\nCombined figure saved: {fname_comb}")

    # ── Parameter CSV ──────────────────────────────────────────────────────────
    if param_rows:
        csv_path = os.path.join(args.outdir,
                                f"{base_stem}{suffix_tag}_biphasic_parameters.csv")
        pd.DataFrame(param_rows).to_csv(csv_path, index=False)
        print(f"\nParameters saved: {csv_path}")


if __name__ == "__main__":
    main()
