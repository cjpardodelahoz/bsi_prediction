"""
exp4_piecewise.py — Two-phase piecewise log-linear analysis for Experiment 4.

Tests whether the exponential growth of patient 1044 isolates consists of two
consecutive near-exponential phases (fast then slower) using piecewise_loglinear_fit
from growth_curve_utils.py.

Outputs (analyses/strain_dynamics/growth_curves/):
  Growth_curve_efaecium_480_20260628_piecewise_params.csv
  Growth_curve_efaecium_480_20260628_piecewise_lnod.png
  Growth_curve_efaecium_480_20260628_piecewise_mu_comparison.png
"""

import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker
from matplotlib.lines import Line2D

_HERE   = os.path.dirname(os.path.abspath(__file__))
_CUSTOM = os.path.join(_HERE, '..', '..', '..', 'software', 'custom')
sys.path.insert(0, _CUSTOM)

from growth_curve_utils import piecewise_loglinear_fit   # noqa: E402

# ---------------------------------------------------------------------------
# Constants (same as exp4_patient1044.py)
# ---------------------------------------------------------------------------
XLSX   = 'data/lab_raw/growth/Growth_curve_efaecium_480_20260628.xlsx'
OUTDIR = 'analyses/strain_dynamics/growth_curves'
BLANK_WELLS = [f'F{c}' for c in range(3, 12)]  # F2 excluded
ISOLATE_COLS = {
    'CP2':   2,  'CP4':   3,  'CP6':   4,  'CP8':   5,
    'CP10':  6,  'CP12':  7,  'CP14s': 8,  'CP16s': 9,
    'CP14b': 10, 'CP16b': 11,
}
REPS       = list('BCDE')
REP_COLORS = {'B': '#1f77b4', 'C': '#ff7f0e', 'D': '#2ca02c', 'E': '#9467bd'}
MIN_OD     = 0.02
XLIM       = (0, 8)    # time range shown in ln(OD) plots


# ---------------------------------------------------------------------------
# Load + blank-subtract
# ---------------------------------------------------------------------------
def load():
    df_raw = pd.read_excel(XLSX, header=None, sheet_name=0)
    hdr = next(i for i, row in df_raw.iterrows()
               if any('cycle nr' in str(v).lower() for v in row))
    df = pd.read_excel(XLSX, header=hdr, sheet_name=0)
    df = df[pd.to_numeric(df['Cycle Nr.'], errors='coerce').notna()].copy()
    t_h = df['Time [s]'].astype(float).values / 3600.0
    wc = [c for c in df.columns if isinstance(c, str) and len(c) >= 2
          and c[0].isalpha() and any(ch.isdigit() for ch in c)]
    od = df[wc].apply(pd.to_numeric, errors='coerce').reset_index(drop=True)
    blank = np.nanmean(
        np.array([od[w].values for w in BLANK_WELLS if w in od.columns]),
        axis=0
    )
    return t_h, od, blank


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    os.makedirs(OUTDIR, exist_ok=True)
    t_h, od, blank = load()

    records = []
    for isolate, col in ISOLATE_COLS.items():
        for row in REPS:
            well = f'{row}{col}'
            if well not in od.columns:
                continue
            oc = np.clip(od[well].values.astype(float) - blank, 0, None)
            res = piecewise_loglinear_fit(t_h, oc, min_pts=20, plateau_frac=0.82)
            records.append({'isolate': isolate, 'replicate': row,
                            'well': well, **res})

    params = pd.DataFrame(records)
    out_csv = os.path.join(OUTDIR,
        'Growth_curve_efaecium_480_20260628_piecewise_params.csv')
    params.to_csv(out_csv, index=False)
    print(f'Saved {out_csv}')

    # quick console summary
    cols_show = ['isolate', 'replicate', 'well',
                 'mu1', 'mu2', 'delta_mu', 't_break', 'p_val', 'mu_single']
    print()
    print(params[cols_show].round(3).to_string(index=False))

    # -----------------------------------------------------------------------
    # Figure 1 — ln(OD) with piecewise fits (10-panel)
    # -----------------------------------------------------------------------
    isolates = list(ISOLATE_COLS.keys())
    fig1, axes1 = plt.subplots(2, 5, figsize=(16, 7))

    for idx, iso in enumerate(isolates):
        ax    = axes1.flatten()[idx]
        col   = ISOLATE_COLS[iso]
        sub_p = params[params['isolate'] == iso]

        for row in REPS:
            well  = f'{row}{col}'
            if well not in od.columns:
                continue
            color = REP_COLORS[row]
            oc    = np.clip(od[well].values.astype(float) - blank, MIN_OD * 0.5, None)

            # full ln(OD) trace (light, thin)
            ceil  = float(np.nanmax(oc)) * 0.95
            mask  = (oc > MIN_OD) & (oc < ceil) & (t_h >= XLIM[0]) & (t_h <= XLIM[1])
            ax.plot(t_h[mask], np.log(oc[mask]),
                    color=color, linewidth=0.9, alpha=0.35)

            # piecewise fit lines
            rw = sub_p[sub_p['replicate'] == row]
            if rw.empty or np.isnan(rw['mu1'].values[0]):
                continue

            mu1, mu2 = rw['mu1'].values[0], rw['mu2'].values[0]
            t1lo, t1hi = rw['t1_lo'].values[0], rw['t1_hi'].values[0]
            t2lo, t2hi = rw['t2_lo'].values[0], rw['t2_hi'].values[0]
            tb = rw['t_break'].values[0]

            # compute intercepts to keep the lines visually anchored
            lnoc = np.log(np.clip(oc, 1e-9, None))

            def fit_line(t_a, t_b, slope):
                """Return two endpoints for plotting a slope through data midpoint."""
                mid = (t_a + t_b) / 2
                # anchor on the actual data at mid
                idx_mid = np.argmin(np.abs(t_h - mid))
                ic = lnoc[idx_mid] - slope * t_h[idx_mid]
                return np.array([t_a, t_b]), ic + slope * np.array([t_a, t_b])

            tx1, ty1 = fit_line(t1lo, t1hi, mu1)
            tx2, ty2 = fit_line(t2lo, t2hi, mu2)

            ax.plot(tx1, ty1, color=color, linewidth=2.0, alpha=0.9, solid_capstyle='round')
            ax.plot(tx2, ty2, color=color, linewidth=2.0, alpha=0.9,
                    linestyle='--', solid_capstyle='round')
            ax.axvline(tb, color=color, linewidth=0.6, alpha=0.4, linestyle=':')

        ax.set_title(f'{iso}', fontsize=9, pad=4)
        ax.set_xlim(XLIM)
        ax.tick_params(labelsize=7)
        ax.grid(axis='y', linestyle=':', linewidth=0.4, alpha=0.5)
        ax.spines[['top', 'right']].set_visible(False)
        if idx % 5 == 0:
            ax.set_ylabel('ln(OD₆₀₀)', fontsize=8)
        if idx >= 5:
            ax.set_xlabel('Time (h)', fontsize=8)

    # legend: line style = phase
    leg_handles = (
        [Line2D([0], [0], color=REP_COLORS[r], linewidth=1.5, label=f'Rep {r}')
         for r in REPS] +
        [Line2D([0], [0], color='k', linewidth=1.5, label='Phase 1 (solid)'),
         Line2D([0], [0], color='k', linewidth=1.5, linestyle='--',
                label='Phase 2 (dashed)')]
    )
    fig1.legend(handles=leg_handles, loc='center right', fontsize=7,
                frameon=False, bbox_to_anchor=(1.01, 0.5))
    fig1.suptitle(
        'Piecewise log-linear fits — two consecutive exponential phases\n'
        'Solid = Phase 1 (fast), Dashed = Phase 2 (slower), '
        'Dotted vertical = breakpoint',
        fontsize=10, y=1.01
    )
    fig1.tight_layout()
    out1 = os.path.join(OUTDIR,
        'Growth_curve_efaecium_480_20260628_piecewise_lnod.png')
    fig1.savefig(out1, dpi=150, bbox_inches='tight')
    plt.close(fig1)
    print(f'\nSaved {out1}')

    # -----------------------------------------------------------------------
    # Figure 2 — μ1 vs μ2 per replicate, per isolate
    # -----------------------------------------------------------------------
    fig2, axes2 = plt.subplots(2, 5, figsize=(14, 6), sharey=False, sharex=False)

    for idx, iso in enumerate(isolates):
        ax  = axes2.flatten()[idx]
        sub = params[params['isolate'] == iso].dropna(subset=['mu1', 'mu2'])

        mu1_vals = sub['mu1'].values
        mu2_vals = sub['mu2'].values

        # diagonal y=x reference
        lim_lo = min(mu1_vals.min(), mu2_vals.min()) * 0.9
        lim_hi = max(mu1_vals.max(), mu2_vals.max()) * 1.1
        ax.plot([lim_lo, lim_hi], [lim_lo, lim_hi],
                color='#AAAAAA', linewidth=0.8, linestyle='--', zorder=1)

        for _, rw in sub.iterrows():
            ax.scatter(rw['mu1'], rw['mu2'],
                       color=REP_COLORS[rw['replicate']],
                       s=60, zorder=3, edgecolors='white', linewidths=0.5)
            # arrow from mu_single (where single-slope estimate sits)
            ax.annotate('', xy=(rw['mu2'], rw['mu2']),
                        xytext=(rw['mu1'], rw['mu2']),
                        arrowprops=dict(arrowstyle='->', color=REP_COLORS[rw['replicate']],
                                        lw=0.7, alpha=0.4))

        ax.set_title(f'{iso}', fontsize=9, pad=4)
        ax.tick_params(labelsize=7)
        ax.spines[['top', 'right']].set_visible(False)
        ax.set_xlim(lim_lo, lim_hi)
        ax.set_ylim(lim_lo, lim_hi)
        if idx % 5 == 0:
            ax.set_ylabel('μ₂ (h⁻¹)', fontsize=8)
        if idx >= 5:
            ax.set_xlabel('μ₁ (h⁻¹)', fontsize=8)

    handles2 = [Line2D([0], [0], marker='o', color='w',
                       markerfacecolor=REP_COLORS[r], markersize=8, label=f'Rep {r}')
                for r in REPS]
    fig2.legend(handles=handles2, loc='center right', fontsize=8,
                frameon=False, bbox_to_anchor=(1.01, 0.5))
    fig2.suptitle(
        'μ₁ (Phase 1) vs μ₂ (Phase 2) per replicate\n'
        'Points above the diagonal (dashed) = Phase 1 faster than Phase 2',
        fontsize=10, y=1.01
    )
    fig2.tight_layout()
    out2 = os.path.join(OUTDIR,
        'Growth_curve_efaecium_480_20260628_piecewise_mu_comparison.png')
    fig2.savefig(out2, dpi=150, bbox_inches='tight')
    plt.close(fig2)
    print(f'Saved {out2}')


if __name__ == '__main__':
    main()
