#!/usr/bin/env python3
"""
mu_ampicillin_comparison.py — Side-by-side comparison of biphasic kinetics:
  Left column  : CP18 (ST18)  — no biphasic growth
  Right column : CP30 (ST736) — biphasic growth

Three rows per strain:
  1. OD₆₀₀ overlay across ampicillin concentrations
  2. μ(t) overlay with auto-detected peak markers
  3. μ(t) heatmap (concentration × time)

Run from the bsi_prediction project root:
    python3 code/scripts/strain_dynamics/mu_ampicillin_comparison.py
"""
import sys, os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "..", "software", "custom"))
from biphasic_boundary import read_plate_data

# ── Configuration ─────────────────────────────────────────────────────────────

XLSX    = "data/lab_raw/growth/Growth_curve_efaecium_20260618.xlsx"
OUTDIR  = "analyses/strain_dynamics/growth_curves/"
OUTFILE = "Growth_curve_efaecium_20260618_ST18_ST736_mu_comparison.png"

# Colour gradient: same for both strains (dark red 256 → blue ctrl)
CONC_GROUPS = [
    ("256",  "#7F0000"),
    ("128",  "#B50000"),
    ("64",   "#E60000"),
    ("32",   "#FF5500"),
    ("16",   "#FF8800"),
    ("8",    "#FFAA00"),
    ("4",    "#FFCC00"),
    ("2",    "#FFE600"),
    ("ctrl", "#2196F3"),
]

# Well mapping per strain (high → low concentration)
STRAINS = [
    {
        "name":   "CP18 (ST18)",
        "wells":  {
            "256":  ["B2",  "E2" ],
            "128":  ["B3",  "E3" ],
            "64":   ["B4",  "E4" ],
            "32":   ["B5",  "E5" ],
            "16":   ["B6",  "E6" ],
            "8":    ["B7",  "E7" ],
            "4":    ["B8",  "E8" ],
            "2":    ["B9",  "E9" ],
            "ctrl": ["B10", "E10"],
        },
    },
    {
        "name":   "CP30 (ST736)",
        "wells":  {
            "256":  ["C2",  "F2" ],
            "128":  ["C3",  "F3" ],
            "64":   ["C4",  "F4" ],
            "32":   ["C5",  "F5" ],
            "16":   ["C6",  "F6" ],
            "8":    ["C7",  "F7" ],
            "4":    ["C8",  "F8" ],
            "2":    ["C9",  "F9" ],
            "ctrl": ["C10", "F10"],
        },
    },
]

MIN_OD     = 0.02
SG_W       = 11
SG_O       = 3
HM_VMIN    = 0.0
HM_VMAX    = 0.25   # clip so 2nd peak (~0.12–0.15 h⁻¹) is visible


# ── μ(t) computation ──────────────────────────────────────────────────────────

def smooth_mu(time_arr, od_mean):
    start = int(np.argmax(od_mean > MIN_OD))
    tw    = time_arr[start:]
    ow    = od_mean[start:]
    wl    = min(SG_W, len(ow) - (1 - len(ow) % 2))
    wl    = max(wl, SG_O + 2 if (SG_O + 2) % 2 == 1 else SG_O + 3)
    ods   = savgol_filter(np.clip(ow, 1e-6, None), wl, SG_O)
    mu    = np.gradient(np.log(ods), tw)
    return tw, savgol_filter(mu, wl, SG_O)


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    # Load and blank-subtract
    df   = read_plate_data(XLSX)
    tc   = next(c for c in df.columns if "time" in str(c).lower())
    tarr = (pd.to_numeric(df[tc], errors="coerce") / 3600).values.astype(float)

    wcols = [c for c in df.columns
             if isinstance(c, str) and len(c) >= 2
             and c[0].isalpha() and any(ch.isdigit() for ch in c)]
    dw = df[wcols].apply(pd.to_numeric, errors="coerce")

    bp = [w for w in dw.columns if w.endswith("11")]
    if bp:
        dw = dw.subtract(dw[bp].mean(axis=1), axis=0)

    # Common time grid for heatmap
    t_valid = tarr[np.isfinite(tarr)]
    t_grid  = np.linspace(t_valid.min(), t_valid.max(), 300)

    # ── Figure: 3 rows × 2 columns ────────────────────────────────────────────
    fig, axes = plt.subplots(
        3, 2,
        figsize=(14, 11),
        gridspec_kw={"hspace": 0.50, "wspace": 0.30, "height_ratios": [1, 1, 0.7]},
    )
    # axes[row, col]  row: 0=OD, 1=μ(t), 2=heatmap   col: 0=ST18, 1=ST736

    im_handles = []     # for shared colourbar

    for col, strain in enumerate(STRAINS):
        ax_od = axes[0, col]
        ax_mu = axes[1, col]
        ax_hm = axes[2, col]

        mu_matrix = np.full((len(CONC_GROUPS), len(t_grid)), np.nan)

        for i, (label, color) in enumerate(CONC_GROUPS):
            wells = strain["wells"][label]
            wok   = [w for w in wells if w in dw.columns]
            if not wok:
                continue
            od = dw[wok].astype(float).mean(axis=1).values
            se = dw[wok].astype(float).sem(axis=1).values

            leg_label = f"{label} µg/mL" if label != "ctrl" else "0 µg/mL (ctrl)"
            lw = 2.2 if label == "ctrl" else 1.5

            # OD
            ax_od.plot(tarr, od, color=color, lw=lw, label=leg_label)
            ax_od.fill_between(tarr, od - se, od + se, color=color, alpha=0.15)

            # μ(t)
            tw, mu = smooth_mu(tarr, od)
            ax_mu.plot(tw, mu, color=color, lw=lw)

            # Heatmap row
            mu_matrix[i] = np.interp(t_grid, tw, mu)

        # ── OD panel ────────────────────────────────────────────────────────
        ax_od.set_ylabel("OD₆₀₀")
        ax_od.set_title(strain["name"], fontsize=12, fontweight="bold")
        ax_od.set_ylim(bottom=-0.05)
        ax_od.set_xticks(np.arange(0, t_grid.max() + 2, 4))
        ax_od.grid(True, alpha=0.4)
        if col == 1:
            ax_od.legend(title="Ampicillin", fontsize=7.5, title_fontsize=8,
                         loc="upper right", ncol=2)

        # ── μ(t) panel ───────────────────────────────────────────────────────
        ax_mu.axhline(0, color="#aaa", lw=0.8)
        ax_mu.set_ylabel("μ(t)  [h⁻¹]")
        ax_mu.set_ylim(-0.2, 1.3)
        ax_mu.set_xticks(np.arange(0, t_grid.max() + 2, 4))
        ax_mu.grid(True, alpha=0.4)
        ax_mu.set_xlabel("Time (h)")

        # ── Heatmap panel ────────────────────────────────────────────────────
        im = ax_hm.imshow(
            np.clip(mu_matrix, HM_VMIN, HM_VMAX),
            aspect="auto",
            cmap="YlOrRd",
            vmin=HM_VMIN, vmax=HM_VMAX,
            extent=[t_grid[0], t_grid[-1], len(CONC_GROUPS) - 0.5, -0.5],
            origin="upper",
        )
        im_handles.append(im)
        ax_hm.set_yticks(range(len(CONC_GROUPS)))
        ax_hm.set_yticklabels(
            [f"{lbl} µg/mL" if lbl != "ctrl" else "0 (ctrl)"
             for lbl, _ in CONC_GROUPS],
            fontsize=8,
        )
        ax_hm.set_xlabel("Time (h)")
        ax_hm.set_ylabel("Ampicillin")
        ax_hm.set_xticks(np.arange(0, t_grid.max() + 2, 4))

    # Shared colorbar attached to the right heatmap
    cbar = fig.colorbar(im_handles[-1], ax=axes[2, :], orientation="vertical",
                        fraction=0.015, pad=0.02)
    cbar.set_label("μ(t)  [h⁻¹]", fontsize=9)

    # Row labels
    axes[0, 0].text(-0.12, 0.5, "OD₆₀₀", va="center", ha="right",
                    transform=axes[0, 0].transAxes, fontsize=10, fontweight="bold")
    axes[1, 0].text(-0.12, 0.5, "μ(t)", va="center", ha="right",
                    transform=axes[1, 0].transAxes, fontsize=10, fontweight="bold")
    axes[2, 0].text(-0.12, 0.5, "Heatmap", va="center", ha="right",
                    transform=axes[2, 0].transAxes, fontsize=10, fontweight="bold")

    # Save
    os.makedirs(OUTDIR, exist_ok=True)
    out = os.path.join(OUTDIR, OUTFILE)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")


if __name__ == "__main__":
    main()
