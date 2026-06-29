"""
exp4_patient1044.py — Per-replicate growth rate estimation and plotting
for Experiment 4 (Growth_curve_efaecium_480_20260628.xlsx, June 27/28, 2026).

Patient 1044 isolates in BHI, 37°C.  ST IDs not yet available.

Plate layout:
  Isolates: cols 2–11, rows B–E (4 technical replicates each).
  Blank BHI: row F, cols 3–11 (F2 excluded — outlier artifact).
  col2=cp2, col3=cp4, col4=cp6, col5=cp8, col6=cp10,
  col7=cp12, col8=cp14s, col9=cp16s, col10=cp14b, col11=cp16b

Outputs (analyses/strain_dynamics/growth_curves/):
  Growth_curve_efaecium_480_20260628_per_replicate_params.csv
  Growth_curve_efaecium_480_20260628_mu_distribution.png
  Growth_curve_efaecium_480_20260628_individual_replicates.png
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

from growth_curve_utils import loglinear_fit   # noqa: E402

# ---------------------------------------------------------------------------
# Paths and layout
# ---------------------------------------------------------------------------
XLSX   = 'data/lab_raw/growth/Growth_curve_efaecium_480_20260628.xlsx'
OUTDIR = 'analyses/strain_dynamics/growth_curves'

ISOLATE_COLS = {
    'CP2':   2,  'CP4':   3,  'CP6':   4,  'CP8':   5,
    'CP10':  6,  'CP12':  7,  'CP14s': 8,  'CP16s': 9,
    'CP14b': 10, 'CP16b': 11,
}
REPLICATE_ROWS = list('BCDE')

# Blank wells: row F, cols 3-11 (F2 excluded as outlier)
BLANK_WELLS = [f'F{c}' for c in range(3, 12)]

MIN_OD = 0.02      # passed to loglinear_fit
MIN_PTS = 20       # ~1 h minimum at 3-min sampling intervals (vs 10 pts at 10 min in Exp 1)

# replicate colors (consistent across panels)
REP_COLORS = {'B': '#1f77b4', 'C': '#ff7f0e', 'D': '#2ca02c', 'E': '#9467bd'}

# ---------------------------------------------------------------------------
# Load data
# ---------------------------------------------------------------------------
def load_data():
    df_raw = pd.read_excel(XLSX, header=None, sheet_name=0)
    hdr = next(i for i, row in df_raw.iterrows()
               if any('cycle nr' in str(v).lower() for v in row))
    df = pd.read_excel(XLSX, header=hdr, sheet_name=0)
    df = df[pd.to_numeric(df['Cycle Nr.'], errors='coerce').notna()].copy()
    t_h = df['Time [s]'].astype(float).values / 3600.0

    well_cols = [c for c in df.columns if isinstance(c, str) and len(c) >= 2
                 and c[0].isalpha() and any(ch.isdigit() for ch in c)]
    od = df[well_cols].apply(pd.to_numeric, errors='coerce').reset_index(drop=True)
    return t_h, od


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    os.makedirs(OUTDIR, exist_ok=True)
    t_h, od = load_data()

    # --- blank per timepoint (mean of F3-F11, F2 excluded) ---
    blank_mat = np.array([od[w].values for w in BLANK_WELLS
                          if w in od.columns], dtype=float)
    blank = np.nanmean(blank_mat, axis=0)   # shape (n_timepoints,)

    # --- per-replicate loglinear_fit ---
    records = []
    for isolate, col in ISOLATE_COLS.items():
        for row in REPLICATE_ROWS:
            well = f'{row}{col}'
            if well not in od.columns:
                continue
            od_raw  = od[well].values.astype(float)
            od_corr = np.clip(od_raw - blank, 0, None)
            slope, r2, n, tlo, thi = loglinear_fit(
                t_h, od_corr, mode='steepest', min_pts=MIN_PTS
            )
            records.append({
                'isolate': isolate,
                'replicate': row,
                'well': well,
                'mu_h': slope,
                'r2': r2,
                'n_pts': n,
                't_win_lo': tlo,
                't_win_hi': thi,
                'plateau_OD': float(np.nanmax(od_corr)),
            })

    params = pd.DataFrame(records)
    out_csv = os.path.join(OUTDIR, 'Growth_curve_efaecium_480_20260628_per_replicate_params.csv')
    params.to_csv(out_csv, index=False)
    print(f'Saved {out_csv}')
    print()
    print(params.to_string(index=False))

    # -----------------------------------------------------------------------
    # Figure 1 — μ distribution per isolate (strip + box)
    # -----------------------------------------------------------------------
    isolates = list(ISOLATE_COLS.keys())
    n_iso    = len(isolates)
    x_pos    = {iso: i for i, iso in enumerate(isolates)}

    fig1, ax1 = plt.subplots(figsize=(9, 4))

    # boxplot (no fliers — individual points shown as strips)
    bplot_data = [params.loc[params['isolate'] == iso, 'mu_h'].dropna().values
                  for iso in isolates]
    bp = ax1.boxplot(bplot_data, positions=range(n_iso), widths=0.35,
                     patch_artist=True, showfliers=False,
                     medianprops=dict(color='black', linewidth=2),
                     boxprops=dict(facecolor='#D0D0D0', alpha=0.6),
                     whiskerprops=dict(color='#888888'),
                     capprops=dict(color='#888888'))

    # individual replicate dots, jittered by replicate row so they're separated
    jitter = {'B': -0.18, 'C': -0.06, 'D': 0.06, 'E': 0.18}
    for _, rw in params.dropna(subset=['mu_h']).iterrows():
        xj = x_pos[rw['isolate']] + jitter[rw['replicate']]
        ax1.scatter(xj, rw['mu_h'], color=REP_COLORS[rw['replicate']],
                    s=55, zorder=4, edgecolors='white', linewidths=0.5)

    # legend for replicates
    handles = [Line2D([0], [0], marker='o', color='w',
                      markerfacecolor=REP_COLORS[r], markersize=8, label=f'Rep {r}')
               for r in REPLICATE_ROWS]
    ax1.legend(handles=handles, fontsize=8, frameon=False,
               loc='upper right', ncol=4)

    ax1.set_xticks(range(n_iso))
    ax1.set_xticklabels(isolates, rotation=30, ha='right', fontsize=9)
    ax1.set_ylabel('μ (h⁻¹)', fontsize=10)
    ax1.set_title('Experiment 4 — Growth rate distribution per isolate\n'
                  'Patient 1044, BHI 37°C (June 27, 2026)', fontsize=10)
    ax1.tick_params(labelsize=8)
    ax1.grid(axis='y', linestyle=':', linewidth=0.5, alpha=0.6)
    ax1.spines[['top', 'right']].set_visible(False)
    fig1.tight_layout()

    out_dist = os.path.join(OUTDIR, 'Growth_curve_efaecium_480_20260628_mu_distribution.png')
    fig1.savefig(out_dist, dpi=150, bbox_inches='tight')
    plt.close(fig1)
    print(f'\nSaved {out_dist}')

    # -----------------------------------------------------------------------
    # Figure 2 — Individual replicate curves per isolate (10-panel grid)
    # -----------------------------------------------------------------------
    ncols = 5
    nrows = 2
    fig2, axes = plt.subplots(nrows, ncols, figsize=(14, 6), sharey=False)
    axes_flat  = axes.flatten()

    for idx, isolate in enumerate(isolates):
        ax = axes_flat[idx]
        col = ISOLATE_COLS[isolate]
        has_valid = False

        for row in REPLICATE_ROWS:
            well = f'{row}{col}'
            if well not in od.columns:
                continue
            od_corr = np.clip(od[well].values.astype(float) - blank, 0, None)

            # fetch fit window for this replicate
            rw = params[(params['isolate'] == isolate) &
                        (params['replicate'] == row)]
            ax.plot(t_h, od_corr, color=REP_COLORS[row], linewidth=1.2,
                    alpha=0.85, label=f'Rep {row}')

            # mark the loglinear window as a thicker segment
            if not rw.empty and not np.isnan(rw['mu_h'].values[0]):
                tlo_ = rw['t_win_lo'].values[0]
                thi_ = rw['t_win_hi'].values[0]
                mask = (t_h >= tlo_) & (t_h <= thi_)
                ax.plot(t_h[mask], od_corr[mask],
                        color=REP_COLORS[row], linewidth=3.0, alpha=0.6)
            has_valid = True

        ax.set_title(isolate, fontsize=9, pad=4)
        ax.tick_params(labelsize=7)
        ax.xaxis.set_minor_locator(mticker.AutoMinorLocator(2))
        ax.grid(axis='y', linestyle=':', linewidth=0.4, alpha=0.5)
        ax.spines[['top', 'right']].set_visible(False)

        if idx % ncols == 0:
            ax.set_ylabel('OD₆₀₀ (blank-sub.)', fontsize=8)
        if idx >= ncols:
            ax.set_xlabel('Time (h)', fontsize=8)

    # shared legend on the side
    handles2 = [Line2D([0], [0], color=REP_COLORS[r], linewidth=1.8, label=f'Rep {r}')
                for r in REPLICATE_ROWS]
    fig2.legend(handles=handles2, loc='center right', fontsize=8,
                frameon=False, bbox_to_anchor=(1.01, 0.5))

    fig2.suptitle('Experiment 4 — Individual replicate growth curves (thicker segment = μ window)\n'
                  'Patient 1044 isolates, BHI 37°C', fontsize=10, y=1.01)
    fig2.tight_layout()

    out_reps = os.path.join(OUTDIR,
                            'Growth_curve_efaecium_480_20260628_individual_replicates.png')
    fig2.savefig(out_reps, dpi=150, bbox_inches='tight')
    plt.close(fig2)
    print(f'Saved {out_reps}')


if __name__ == '__main__':
    main()
