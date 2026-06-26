"""
exp3_coculture.py — Growth curve extraction and plotting for Experiment 3
(Cerillo Duet co-culture plates, 2026-06-24).

Cerillo plate layout:
  Duet A+B: CP18 individual (row A) vs blank BHI (row B)
  Duet C+D: blank BHI (row C) vs CP30 individual (row D)
  Duet E+F: CP18 co-culture (row E) vs CP30 co-culture (row F)
  Columns 1–3 used; B3/C3 contaminated (excluded from blank).

Outputs (analyses/strain_dynamics/growth_curves/):
  Growth_curve_efaecium_20260624_coculture_overview.png
  Growth_curve_efaecium_20260624_CP18_individual_vs_coculture.png
  Growth_curve_efaecium_20260624_CP30_individual_vs_coculture.png
  Growth_curve_efaecium_20260624_cerillo_extracted.csv  (long-format data)
"""

import os
import sys
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.ticker as mticker

# --- locate software/custom/ ---
_HERE = os.path.dirname(os.path.abspath(__file__))
_CUSTOM = os.path.join(_HERE, '..', '..', '..', 'software', 'custom')
sys.path.insert(0, _CUSTOM)

from cerillo_duet import build_layout, extract_cerillo_data   # noqa: E402

# ---------------------------------------------------------------------------
# Paths
# ---------------------------------------------------------------------------
XLSX   = 'data/lab_raw/growth/Growth_curve_efaecium_20260624.xlsx'
OUTDIR = 'analyses/strain_dynamics/growth_curves'
OUTCSV = os.path.join(OUTDIR, 'Growth_curve_efaecium_20260624_cerillo_extracted.csv')

# ---------------------------------------------------------------------------
# Cerillo plate layout (Experiment 3, June 24, 2026)
# ---------------------------------------------------------------------------
LAYOUT = build_layout(
    {'A': 'CP18_individual',
     'B': {1: 'blank_BHI', 2: 'blank_BHI', 3: 'CP18_contamination'},
     'C': {1: 'blank_BHI', 2: 'blank_BHI', 3: 'CP30_contamination'},
     'D': 'CP30_individual',
     'E': 'CP18_coculture',
     'F': 'CP30_coculture'},
    cols=[1, 2, 3]
)

# ---------------------------------------------------------------------------
# Colors / labels
# ---------------------------------------------------------------------------
COLORS = {
    'CP18_individual': '#2166AC',   # deep blue
    'CP18_coculture':  '#92C5DE',   # light blue
    'CP30_individual': '#D6604D',   # deep red
    'CP30_coculture':  '#F4A582',   # light red/salmon
    'blank_BHI':       '#AAAAAA',
}
LABELS = {
    'CP18_individual': 'CP18 individual (ST18)',
    'CP18_coculture':  'CP18 co-culture (ST18)',
    'CP30_individual': 'CP30 individual (ST736)',
    'CP30_coculture':  'CP30 co-culture (ST736)',
}
PLOT_CONTENTS = list(LABELS.keys())
# Blank wells used for subtraction (B3 and C3 are contaminated — excluded)
BLANK_CONTENTS = {'blank_BHI'}


# ---------------------------------------------------------------------------
# Helper: mean ± SE per condition per timepoint
# ---------------------------------------------------------------------------
def mean_se(df, content):
    sub = df[df['content'] == content].copy()
    grp = sub.groupby('time_h')['OD600_corr']
    return grp.mean(), grp.sem()


def _axes_style(ax, title, xlabel=True):
    ax.set_title(title, fontsize=10, pad=6)
    ax.set_ylabel('OD$_{600}$ (blank-subtracted)', fontsize=9)
    if xlabel:
        ax.set_xlabel('Time (h)', fontsize=9)
    ax.tick_params(labelsize=8)
    ax.xaxis.set_minor_locator(mticker.AutoMinorLocator(2))
    ax.yaxis.set_minor_locator(mticker.AutoMinorLocator(2))
    ax.grid(axis='y', linestyle=':', linewidth=0.5, alpha=0.6)
    ax.spines[['top', 'right']].set_visible(False)


# ---------------------------------------------------------------------------
# Main
# ---------------------------------------------------------------------------
def main():
    os.makedirs(OUTDIR, exist_ok=True)

    # 1. Extract data --------------------------------------------------------
    df = extract_cerillo_data(XLSX, LAYOUT, used_cols=[1, 2, 3])
    df.to_csv(OUTCSV, index=False)
    print(f'Extracted {len(df)} rows -> {OUTCSV}')

    # 2. Blank subtraction ---------------------------------------------------
    blank_df = df[df['content'].isin(BLANK_CONTENTS)]
    blank_mean = blank_df.groupby('time_h')['OD600'].mean().rename('blank')
    df = df.merge(blank_mean, on='time_h', how='left')
    df['OD600_corr'] = np.clip(df['OD600'] - df['blank'], 0, None)

    # 3. Print summary table -------------------------------------------------
    print(f"\n{'Content':<30} {'MaxOD (mean)':>14} {'MaxOD (SE)':>12}")
    print('-' * 60)
    for c in PLOT_CONTENTS:
        sub = df[df['content'] == c].groupby('cerillo_well')['OD600_corr'].max()
        print(f'{c:<30} {sub.mean():>14.3f} {sub.sem():>12.3f}')

    # 4. Overview plot — all 4 conditions -----------------------------------
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for c in PLOT_CONTENTS:
        mu, se = mean_se(df, c)
        t = mu.index.values
        ax.fill_between(t, mu - se, mu + se, alpha=0.18, color=COLORS[c])
        ax.plot(t, mu, color=COLORS[c], linewidth=1.8, label=LABELS[c])

    ax.set_xlabel('Time (h)', fontsize=9)
    ax.set_ylabel('OD$_{600}$ (blank-subtracted)', fontsize=9)
    ax.set_title('Experiment 3 — CP18 vs CP30: individual and co-culture\n'
                 'Cerillo Duet plates, BHI, 37°C (June 24, 2026)', fontsize=10)
    ax.legend(fontsize=8, frameon=False)
    ax.tick_params(labelsize=8)
    ax.grid(axis='y', linestyle=':', linewidth=0.5, alpha=0.6)
    ax.spines[['top', 'right']].set_visible(False)
    fig.tight_layout()
    out1 = os.path.join(OUTDIR, 'Growth_curve_efaecium_20260624_coculture_overview.png')
    fig.savefig(out1, dpi=150, bbox_inches='tight')
    plt.close(fig)
    print(f'Saved {out1}')

    # 5. Per-strain comparison panels ----------------------------------------
    for strain, ind_key, coc_key in [
        ('CP18', 'CP18_individual', 'CP18_coculture'),
        ('CP30', 'CP30_individual', 'CP30_coculture'),
    ]:
        fig, axes = plt.subplots(1, 2, figsize=(9, 4), sharey=False)

        for ax, ckey, panel_title in zip(
            axes,
            [ind_key, coc_key],
            [f'{strain} individual', f'{strain} co-culture with {"CP30" if strain=="CP18" else "CP18"}']
        ):
            mu, se = mean_se(df, ckey)
            t = mu.index.values
            ax.fill_between(t, mu - se, mu + se, alpha=0.22, color=COLORS[ckey])
            ax.plot(t, mu, color=COLORS[ckey], linewidth=1.8, label=LABELS[ckey])

            # overlay replicate traces faintly
            for well, sub in df[df['content'] == ckey].groupby('cerillo_well'):
                ax.plot(sub['time_h'], sub['OD600_corr'],
                        color=COLORS[ckey], linewidth=0.5, alpha=0.35)

            _axes_style(ax, panel_title)
            ax.legend(fontsize=8, frameon=False)

        fig.suptitle(f'{strain} — individual monoculture vs Cerillo Duet co-culture '
                     f'(Experiment 3, June 24 2026)', fontsize=10, y=1.01)
        fig.tight_layout()
        out2 = os.path.join(
            OUTDIR,
            f'Growth_curve_efaecium_20260624_{strain}_individual_vs_coculture.png'
        )
        fig.savefig(out2, dpi=150, bbox_inches='tight')
        plt.close(fig)
        print(f'Saved {out2}')


if __name__ == '__main__':
    main()
