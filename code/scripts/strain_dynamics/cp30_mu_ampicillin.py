#!/usr/bin/env python3
"""
cp30_mu_ampicillin.py — Three-panel figure for CP30 (ST736):
  1. OD₆₀₀ overlay across ampicillin concentrations
  2. μ(t) overlay with auto-detected peak markers
  3. μ(t) heatmap (concentration × time) — two biphasic peaks visible as bright bands

Run from the bsi_prediction project root:
    python3 code/scripts/strain_dynamics/cp30_mu_ampicillin.py
"""
import sys, os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import matplotlib.colors as mcolors
from scipy.signal import savgol_filter, find_peaks

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "..", "software", "custom"))
from biphasic_boundary import read_plate_data

# ── Configuration ─────────────────────────────────────────────────────────────

XLSX    = "data/lab_raw/growth/Growth_curve_efaecium_20260618.xlsx"
OUTDIR  = "analyses/strain_dynamics/growth_curves/"
OUTFILE = "Growth_curve_efaecium_20260618_CP30_mu_ampicillin.png"

# CP30 occupies rows C and F; blank is column 11
# Listed high→low concentration so the heatmap rows read naturally top-to-bottom
GROUPS = [
    ("256",  ["C2",  "F2" ],  "#7F0000"),
    ("128",  ["C3",  "F3" ],  "#B50000"),
    ("64",   ["C4",  "F4" ],  "#E60000"),
    ("32",   ["C5",  "F5" ],  "#FF5500"),
    ("16",   ["C6",  "F6" ],  "#FF8800"),
    ("8",    ["C7",  "F7" ],  "#FFAA00"),
    ("4",    ["C8",  "F8" ],  "#FFCC00"),
    ("2",    ["C9",  "F9" ],  "#FFE600"),
    ("ctrl", ["C10", "F10"],  "#2196F3"),
]

MIN_OD     = 0.02
SG_W       = 11
SG_O       = 3
PROMINENCE = 0.03   # relaxed from 0.05 to catch attenuated 2nd peak
PEAK_DIST  = 3      # relaxed from 5


# ── μ(t) computation (same algorithm as biphasic_boundary.py) ─────────────────

def smooth_mu(time_arr, od_mean, min_od=MIN_OD, sg_w=SG_W, sg_o=SG_O):
    start = int(np.argmax(od_mean > min_od))
    tw    = time_arr[start:]
    ow    = od_mean[start:]
    wl    = min(sg_w, len(ow) - (1 - len(ow) % 2))
    wl    = max(wl, sg_o + 2 if (sg_o + 2) % 2 == 1 else sg_o + 3)
    ods   = savgol_filter(np.clip(ow, 1e-6, None), wl, sg_o)
    mu    = np.gradient(np.log(ods), tw)
    return tw, savgol_filter(mu, wl, sg_o), start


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

    # Common interpolation grid for heatmap
    t_valid = tarr[np.isfinite(tarr)]
    t_grid  = np.linspace(t_valid.min(), t_valid.max(), 300)
    mu_matrix = np.full((len(GROUPS), len(t_grid)), np.nan)

    # ── Figure: 3 panels ─────────────────────────────────────────────────────
    fig, axes = plt.subplots(3, 1, figsize=(9, 11), sharex=False,
                              gridspec_kw={"hspace": 0.45, "height_ratios": [1, 1, 0.7]})
    ax_od, ax_mu, ax_hm = axes

    for i, (label, wells, color) in enumerate(GROUPS):
        wok = [w for w in wells if w in dw.columns]
        if not wok:
            continue
        od = dw[wok].astype(float).mean(axis=1).values
        se = dw[wok].astype(float).sem(axis=1).values

        leg_label = f"{label} µg/mL" if label != "ctrl" else "0 µg/mL (ctrl)"
        lw = 2.2 if label == "ctrl" else 1.5

        # Panel 1: OD
        ax_od.plot(tarr, od, color=color, lw=lw, label=leg_label)
        ax_od.fill_between(tarr, od - se, od + se, color=color, alpha=0.15)

        # Panel 2: μ(t) with peak markers
        tw, mu, _ = smooth_mu(tarr, od)
        ax_mu.plot(tw, mu, color=color, lw=lw)
        peaks, _ = find_peaks(mu, prominence=PROMINENCE, distance=PEAK_DIST)
        if len(peaks) >= 1:
            ax_mu.plot(tw[peaks[0]], mu[peaks[0]], "o", color=color,
                       ms=7, zorder=5, markeredgecolor="k", markeredgewidth=0.5)
        if len(peaks) >= 2:
            ax_mu.plot(tw[peaks[1]], mu[peaks[1]], "^", color=color,
                       ms=8, zorder=5, markeredgecolor="k", markeredgewidth=0.5)

        # Panel 3 data: interpolate μ to common grid
        mu_interp = np.interp(t_grid, tw, mu)
        mu_matrix[i] = mu_interp

    # Panel 1 formatting
    ax_od.set_ylabel("OD₆₀₀")
    ax_od.set_title("CP30 (ST736) — biphasic growth across ampicillin concentrations",
                    fontsize=11)
    ax_od.legend(title="Ampicillin", fontsize=8, title_fontsize=8,
                 loc="upper right", ncol=2)
    ax_od.grid(True, alpha=0.4)
    ax_od.set_ylim(bottom=-0.05)
    ax_od.set_xticks(np.arange(0, t_grid.max() + 2, 4))

    # Panel 2 formatting
    ax_mu.axhline(0, color="#aaa", lw=0.8)
    ax_mu.set_ylabel("μ(t)  [h⁻¹]")
    ax_mu.set_ylim(-0.2, 1.3)
    ax_mu.grid(True, alpha=0.4)
    ax_mu.set_xticks(np.arange(0, t_grid.max() + 2, 4))
    # Legend for markers
    ax_mu.plot([], [], "ok", ms=6, markeredgecolor="k", label="1st μ peak")
    ax_mu.plot([], [], "^k", ms=7, markeredgecolor="k", label="2nd μ peak")
    ax_mu.legend(fontsize=8, loc="upper right")
    ax_mu.set_xlabel("Time (h)")

    # Panel 3: heatmap
    # Use vmax=0.25 so the second peak (~0.12-0.15 h⁻¹) appears as warm orange
    # while the first peak is saturated dark red — both bands become visible
    vmax = 0.25
    vmin = 0.0
    im = ax_hm.imshow(
        np.clip(mu_matrix, vmin, vmax),
        aspect="auto",
        cmap="YlOrRd",
        vmin=vmin, vmax=vmax,
        extent=[t_grid[0], t_grid[-1], len(GROUPS) - 0.5, -0.5],
        origin="upper",
    )
    ax_hm.set_yticks(range(len(GROUPS)))
    ax_hm.set_yticklabels(
        [f"{lbl} µg/mL" if lbl != "ctrl" else "0 (ctrl)" for lbl, _, _ in GROUPS],
        fontsize=8,
    )
    ax_hm.set_xlabel("Time (h)")
    ax_hm.set_ylabel("Ampicillin")
    ax_hm.set_title("μ(t) heatmap — two bright bands = two growth phases", fontsize=10)
    ax_hm.set_xticks(np.arange(0, t_grid.max() + 2, 4))
    cbar = fig.colorbar(im, ax=ax_hm, orientation="vertical", fraction=0.02, pad=0.01)
    cbar.set_label("μ(t)  [h⁻¹]", fontsize=8)

    # Save
    os.makedirs(OUTDIR, exist_ok=True)
    out = os.path.join(OUTDIR, OUTFILE)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")


if __name__ == "__main__":
    main()

