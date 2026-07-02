"""
exp4_focused.py — Deep-dive growth kinetics for CP4, CP8, CP10 from Experiment 4.

ST assignments (from enterococcus_diversity_III):
  CP4, CP8 — novel ST
  CP10     — ST789

Analysis:
  1. Average 4 replicates (B–E) per isolate before fitting.
  2. Fit 2-phase piecewise log-linear on the replicate mean.
  3. Test for a 3rd phase: recursively apply piecewise fit to each sub-segment.
  4. Savitzky–Golay smooth d(ln OD)/dt as orthogonal phase-boundary check.

Outputs (analyses/strain_dynamics/growth_curves/):
  Growth_curve_efaecium_480_20260628_focused_params.csv
  Growth_curve_efaecium_480_20260628_focused_combined.png
"""

import os, sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.signal import savgol_filter

_HERE   = os.path.dirname(os.path.abspath(__file__))
_CUSTOM = os.path.join(_HERE, '..', '..', '..', 'software', 'custom')
sys.path.insert(0, _CUSTOM)
from growth_curve_utils import piecewise_loglinear_fit   # noqa: E402

# ---------------------------------------------------------------------------
# Constants
# ---------------------------------------------------------------------------
XLSX   = 'data/lab_raw/growth/Growth_curve_efaecium_480_20260628.xlsx'
OUTDIR = 'analyses/strain_dynamics/growth_curves'

FOCUS = {
    'CP4':  {'col': 3, 'st': 'novel ST'},
    'CP8':  {'col': 5, 'st': 'novel ST'},
    'CP10': {'col': 6, 'st': 'ST789'},
}
REPS       = list('BCDE')
REP_COLORS = {'B': '#4878d0', 'C': '#ee854a', 'D': '#6acc65', 'E': '#d65f5f'}

BLANK_WELLS = [f'F{c}' for c in range(3, 12)]
MIN_OD      = 0.02
XLIM        = (0, 10)

# Savitzky-Golay: 3-min intervals; SG_W=21 ≈ 1h window (odd, ≥ SG_O+2)
SG_W = 21
SG_O = 3

# 3-phase test thresholds
P_3PHASE   = 0.001     # F-test significance for sub-segment split
DMU_3PHASE = 0.10      # minimum Δμ to count as biologically meaningful

# Phase colours (consistent in both panels)
COL_P1  = '#2ca02c'    # green — Phase 1
COL_P2  = '#d62728'    # red   — Phase 2
COL_P1a = '#98df8a'    # light green — Phase 1a sub-split
COL_P2b = '#ff9896'    # light red   — Phase 2b sub-split


# ---------------------------------------------------------------------------
# Data loading
# ---------------------------------------------------------------------------
def load():
    df_raw = pd.read_excel(XLSX, header=None, sheet_name=0)
    hdr = next(i for i, row in df_raw.iterrows()
               if any('cycle nr' in str(v).lower() for v in row))
    df = pd.read_excel(XLSX, header=hdr, sheet_name=0)
    df = df[pd.to_numeric(df['Cycle Nr.'], errors='coerce').notna()].copy()
    t_h = df['Time [s]'].astype(float).values / 3600.0
    wc  = [c for c in df.columns if isinstance(c, str) and len(c) >= 2
           and c[0].isalpha() and any(ch.isdigit() for ch in c)]
    od  = df[wc].apply(pd.to_numeric, errors='coerce').reset_index(drop=True)
    blank = np.nanmean(
        np.array([od[w].values for w in BLANK_WELLS if w in od.columns],
                 dtype=float),
        axis=0
    )
    return t_h, od, blank


# ---------------------------------------------------------------------------
# Smooth derivative
# ---------------------------------------------------------------------------
def smooth_derivative(tv, ov):
    """
    Savitzky–Golay smooth d(ln OD)/dt.

    Uses two passes: first smooth OD to reduce noise before log-transform,
    then smooth the gradient of ln(OD) to obtain a clean instantaneous
    growth rate estimate.  Operates only on the OD > MIN_OD window.
    """
    mask = ov > MIN_OD
    if mask.sum() < SG_W + 1:
        return tv, np.full_like(tv, np.nan)
    tw = tv[mask]
    ow = np.clip(ov[mask], 1e-9, None)
    # pass 1: smooth OD
    wl = min(SG_W, len(ow))
    if wl % 2 == 0:
        wl -= 1
    wl = max(wl, SG_O + 2 if (SG_O + 2) % 2 == 1 else SG_O + 3)
    ods     = savgol_filter(ow, wl, SG_O)
    # pass 2: smooth d(ln OD)/dt
    raw_mu  = np.gradient(np.log(np.clip(ods, 1e-9, None)), tw)
    mu_sm   = savgol_filter(raw_mu, wl, SG_O)
    return tw, mu_sm


# ---------------------------------------------------------------------------
# Fit-line helper (anchors visual segment to actual mean data)
# ---------------------------------------------------------------------------
def anchored_line(tv, lnov, t_lo, t_hi, slope):
    """
    Return (x, y) endpoints for plotting a line with a given slope, anchored
    via OLS intercept (fixed slope) to the data in [t_lo, t_hi].
    """
    mask = (tv >= t_lo) & (tv <= t_hi)
    if mask.sum() < 2:
        return None, None
    xm, ym = tv[mask], lnov[mask]
    ic = np.mean(ym) - slope * np.mean(xm)
    return np.array([t_lo, t_hi]), ic + slope * np.array([t_lo, t_hi])


# ---------------------------------------------------------------------------
# 3-phase recursive test
# ---------------------------------------------------------------------------
def test_third_phase(tv, ov_mean, res2):
    """
    After a 2-phase fit, test whether Phase 1 or Phase 2 sub-splits.

    Uses min_pts=15 (45 min minimum at 3-min intervals) to give short sub-
    segments a chance; plateau_frac=0.92 for Phase 2 to avoid prematurely
    excluding the tail of the second phase.

    Returns
    -------
    dict with keys 'p1_split' and 'p2_split': each is None (not significant)
    or a piecewise_loglinear_fit result dict.
    """
    t_break = res2.get('t_break', np.nan)
    if np.isnan(t_break):
        return {'p1_split': None, 'p2_split': None}

    p1_split = p2_split = None

    # --- Phase 1 sub-split: region before the main breakpoint ---
    r_p1 = piecewise_loglinear_fit(tv, ov_mean, t_hi=t_break,
                                    min_pts=15, plateau_frac=0.82)
    if (not np.isnan(r_p1.get('p_val', np.nan)) and
            r_p1['p_val'] < P_3PHASE and
            r_p1.get('delta_mu', 0) > DMU_3PHASE):
        p1_split = r_p1

    # --- Phase 2 sub-split: region after the main breakpoint ---
    r_p2 = piecewise_loglinear_fit(tv, ov_mean, t_lo=t_break,
                                    min_pts=15, plateau_frac=0.92)
    if (not np.isnan(r_p2.get('p_val', np.nan)) and
            r_p2['p_val'] < P_3PHASE and
            r_p2.get('delta_mu', 0) > DMU_3PHASE):
        p2_split = r_p2

    return {'p1_split': p1_split, 'p2_split': p2_split}


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    os.makedirs(OUTDIR, exist_ok=True)
    t_h, od, blank = load()

    # -----------------------------------------------------------------------
    # Fit all three isolates
    # -----------------------------------------------------------------------
    results = {}
    for iso, info in FOCUS.items():
        col = info['col']
        reps_od = {}
        for r in REPS:
            w = f'{r}{col}'
            if w in od.columns:
                reps_od[r] = np.clip(od[w].values.astype(float) - blank, 0, None)

        od_mat  = np.vstack(list(reps_od.values()))
        od_mean = np.nanmean(od_mat, axis=0)

        res2 = piecewise_loglinear_fit(t_h, od_mean, min_pts=20, plateau_frac=0.82)
        res3 = test_third_phase(t_h, od_mean, res2)
        tw_sg, mu_sg = smooth_derivative(t_h, od_mean)

        results[iso] = {
            'info': info, 'reps_od': reps_od, 'od_mean': od_mean,
            'res2': res2, 'res3': res3,
            'tw_sg': tw_sg, 'mu_sg': mu_sg,
        }

        # --- console summary ---
        tb  = res2.get('t_break', np.nan)
        mu1 = res2.get('mu1', np.nan)
        mu2 = res2.get('mu2', np.nan)
        pv  = res2.get('p_val', np.nan)
        print(f"\n{'='*55}")
        print(f"  {iso}  ({info['st']})")
        print(f"{'='*55}")
        print(f"  2-phase:  μ₁={mu1:.3f}  μ₂={mu2:.3f}  t*={tb:.2f}h  "
              f"Δμ={res2.get('delta_mu', np.nan):.3f}  p={pv:.2e}")

        for label, sp in [('Phase-1 sub-split', res3['p1_split']),
                           ('Phase-2 sub-split', res3['p2_split'])]:
            if sp:
                print(f"  {label}: μₐ={sp['mu1']:.3f}  μᵦ={sp['mu2']:.3f}  "
                      f"t*={sp['t_break']:.2f}h  Δμ={sp['delta_mu']:.3f}  "
                      f"p={sp['p_val']:.2e}")
            else:
                print(f"  {label}: not significant (p≥{P_3PHASE} or Δμ≤{DMU_3PHASE})")

    # -----------------------------------------------------------------------
    # Save CSV
    # -----------------------------------------------------------------------
    rows = []
    for iso, d in results.items():
        base = {'isolate': iso, 'st': d['info']['st']}
        r2   = d['res2']
        rows.append({**base, 'fit_type': '2-phase', **r2})
        for label, sp in [('phase1_subsplit', d['res3']['p1_split']),
                           ('phase2_subsplit', d['res3']['p2_split'])]:
            if sp:
                rows.append({**base, 'fit_type': label, **sp})

    out_csv = os.path.join(
        OUTDIR, 'Growth_curve_efaecium_480_20260628_focused_params.csv')
    pd.DataFrame(rows).to_csv(out_csv, index=False)
    print(f"\nSaved {out_csv}")

    # -----------------------------------------------------------------------
    # Combined figure — 2 rows × 3 cols
    # Row 0: ln(OD) + piecewise fits
    # Row 1: smooth derivative + phase reference lines
    # -----------------------------------------------------------------------
    fig, axes = plt.subplots(
        2, 3, figsize=(15, 8.5),
        gridspec_kw={'height_ratios': [1.4, 1.0], 'hspace': 0.08,
                     'wspace': 0.22}
    )

    isolates = list(FOCUS.keys())

    for j, iso in enumerate(isolates):
        d    = results[iso]
        r2   = d['res2']
        r3   = d['res3']
        info = d['info']
        t    = t_h
        od_m = d['od_mean']
        lnod = np.log(np.clip(od_m, 1e-9, None))

        ax_ln  = axes[0, j]
        ax_der = axes[1, j]

        # ---- ln(OD) panel ----

        # individual replicates (thin, translucent)
        for r, oc in d['reps_od'].items():
            mk = (oc > MIN_OD) & (t >= XLIM[0]) & (t <= XLIM[1])
            ax_ln.plot(t[mk], np.log(np.clip(oc[mk], 1e-9, None)),
                       color=REP_COLORS[r], lw=0.9, alpha=0.25)

        # replicate mean (bold black)
        mk_m = (od_m > MIN_OD) & (t >= XLIM[0]) & (t <= XLIM[1])
        ax_ln.plot(t[mk_m], lnod[mk_m],
                   color='black', lw=2.0, label='Mean', zorder=5)

        # 2-phase fit segments
        for mu_v, lo, hi, col, ls, lbl in [
            (r2.get('mu1'), r2.get('t1_lo'), r2.get('t1_hi'),
             COL_P1, '-',  f"μ₁ = {r2.get('mu1', np.nan):.2f} h⁻¹"),
            (r2.get('mu2'), r2.get('t2_lo'), r2.get('t2_hi'),
             COL_P2, '--', f"μ₂ = {r2.get('mu2', np.nan):.2f} h⁻¹"),
        ]:
            if mu_v is not None and not np.isnan(mu_v):
                tx, ty = anchored_line(t, lnod, lo, hi, mu_v)
                if tx is not None:
                    ax_ln.plot(tx, ty, color=col, lw=2.8, ls=ls,
                               solid_capstyle='round', label=lbl, zorder=6)

        # main breakpoint
        tb = r2.get('t_break', np.nan)
        if not np.isnan(tb):
            ax_ln.axvline(tb, color='gray', lw=1.0, ls=':', alpha=0.8)

        # 3rd-phase sub-split breakpoints and additional segments
        for sp, lbl_p, col_a in [
            (r3['p1_split'], 'μ₁ₐ/₁ᵦ', COL_P1a),
            (r3['p2_split'], 'μ₂ₐ/₂ᵦ', COL_P2b),
        ]:
            if sp and not np.isnan(sp.get('t_break', np.nan)):
                ax_ln.axvline(sp['t_break'], color=col_a, lw=1.2,
                              ls='-.', alpha=0.85,
                              label=f"sub-split t*={sp['t_break']:.1f}h")
                # draw the two sub-segment lines
                for mu_v, lo, hi in [
                    (sp['mu1'], sp['t1_lo'], sp['t1_hi']),
                    (sp['mu2'], sp['t2_lo'], sp['t2_hi']),
                ]:
                    tx, ty = anchored_line(t, lnod, lo, hi, mu_v)
                    if tx is not None:
                        ax_ln.plot(tx, ty, color=col_a, lw=1.8, ls='-.',
                                   solid_capstyle='round', alpha=0.85, zorder=6)

        ax_ln.set_title(f"{iso}  ({info['st']})", fontsize=11, pad=5)
        ax_ln.set_xlim(XLIM)
        ax_ln.tick_params(labelsize=8)
        ax_ln.legend(fontsize=7.5, frameon=False, loc='upper left',
                     handlelength=1.6)
        ax_ln.spines[['top', 'right']].set_visible(False)
        ax_ln.grid(axis='y', ls=':', lw=0.4, alpha=0.5)
        ax_ln.set_xticklabels([])
        if j == 0:
            ax_ln.set_ylabel('ln(OD₆₀₀)', fontsize=9)

        # ---- smooth derivative panel ----
        tw_sg, mu_sg = d['tw_sg'], d['mu_sg']
        mask_sg = (
            (tw_sg >= XLIM[0]) & (tw_sg <= XLIM[1]) &
            np.isfinite(mu_sg) & (mu_sg > -0.5) & (mu_sg < 4.0)
        )

        ax_der.plot(tw_sg[mask_sg], mu_sg[mask_sg], color='black', lw=1.5)
        ax_der.axhline(0, color='gray', lw=0.7, ls='-', alpha=0.4)

        # reference horizontals at μ₁ and μ₂
        for mu_v, col, ls in [
            (r2.get('mu1', np.nan), COL_P1, '-'),
            (r2.get('mu2', np.nan), COL_P2, '--'),
        ]:
            if not np.isnan(mu_v):
                ax_der.axhline(mu_v, color=col, lw=1.3, ls=ls, alpha=0.7)

        # main breakpoint vertical
        if not np.isnan(tb):
            ax_der.axvline(tb, color='gray', lw=1.0, ls=':', alpha=0.8)

        # 3rd-phase sub-split lines on derivative
        for sp, col_a in [(r3['p1_split'], COL_P1a), (r3['p2_split'], COL_P2b)]:
            if sp and not np.isnan(sp.get('t_break', np.nan)):
                ax_der.axvline(sp['t_break'], color=col_a, lw=1.2,
                               ls='-.', alpha=0.85)
                for mu_v in [sp.get('mu1', np.nan), sp.get('mu2', np.nan)]:
                    if not np.isnan(mu_v):
                        ax_der.axhline(mu_v, color=col_a, lw=1.0,
                                       ls=':', alpha=0.75)

        # y-limits: symmetric around 0, cap at reasonable max
        if mask_sg.any():
            y_hi = min(float(np.nanmax(mu_sg[mask_sg])) * 1.15, 2.5)
        else:
            y_hi = 2.0
        ax_der.set_xlim(XLIM)
        ax_der.set_ylim(-0.2, y_hi)
        ax_der.set_xlabel('Time (h)', fontsize=9)
        ax_der.tick_params(labelsize=8)
        ax_der.spines[['top', 'right']].set_visible(False)
        ax_der.grid(axis='y', ls=':', lw=0.4, alpha=0.5)
        if j == 0:
            ax_der.set_ylabel('d ln(OD)/dt  (h⁻¹)', fontsize=9)

    # --- figure-level legend for replicate colours ---
    rep_handles = [
        Line2D([0], [0], color=REP_COLORS[r], lw=1.5, alpha=0.55, label=f'Rep {r}')
        for r in REPS
    ]
    rep_handles.append(
        Line2D([0], [0], color='black', lw=2.0, label='Mean'))
    fig.legend(handles=rep_handles, loc='center right', fontsize=8,
               frameon=False, bbox_to_anchor=(1.01, 0.72), title='Replicates',
               title_fontsize=8)

    fig.suptitle(
        'CP4 / CP8 / CP10 — replicate-averaged growth kinetics\n'
        'Top: ln(OD₆₀₀) with 2-phase piecewise fit  '
        '(green solid = Phase 1, red dashed = Phase 2, grey dotted = breakpoint)\n'
        'Bottom: Savitzky–Golay smooth d ln(OD)/dt  '
        '(horizontal lines = fitted μ₁/μ₂, dash-dot = 3rd-phase sub-split)',
        fontsize=9, y=1.02
    )

    out_png = os.path.join(
        OUTDIR,
        'Growth_curve_efaecium_480_20260628_focused_combined.png')
    fig.savefig(out_png, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f"Saved {out_png}")


if __name__ == '__main__':
    main()
