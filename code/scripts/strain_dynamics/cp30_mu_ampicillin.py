#!/usr/bin/env python3
"""
cp30_mu_ampicillin.py — Two-panel figure for CP30 (ST736) showing OD₆₀₀ and
μ(t) = d(ln OD)/dt across all ampicillin concentrations (2026-06-18 experiment).

Run from the bsi_prediction project root:
    python3 code/scripts/strain_dynamics/cp30_mu_ampicillin.py
"""
import sys, os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.signal import savgol_filter

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", "..", "..", "software", "custom"))
from biphasic_boundary import read_plate_data

# ── Configuration ─────────────────────────────────────────────────────────────

XLSX   = "data/lab_raw/growth/Growth_curve_efaecium_20260618.xlsx"
OUTDIR = "analyses/strain_dynamics/growth_curves/"
OUTFILE = "Growth_curve_efaecium_20260618_CP30_mu_ampicillin.png"

# CP30 occupies rows C and F; blank is column 11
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

MIN_OD  = 0.02
SG_W    = 11
SG_O    = 3


# ── μ(t) computation (same algorithm as biphasic_boundary.py) ─────────────────

def smooth_mu(time_arr, od_mean, min_od=MIN_OD, sg_w=SG_W, sg_o=SG_O):
    start = int(np.argmax(od_mean > min_od))
    tw    = time_arr[start:]
    ow    = od_mean[start:]
    wl    = min(sg_w, len(ow) - (1 - len(ow) % 2))
    wl    = max(wl, sg_o + 2 if (sg_o + 2) % 2 == 1 else sg_o + 3)
    ods   = savgol_filter(np.clip(ow, 1e-6, None), wl, sg_o)
    mu    = np.gradient(np.log(ods), tw)
    return tw, savgol_filter(mu, wl, sg_o)


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    # Load and blank-subtract
    df   = read_plate_data(XLSX)
    tc   = next(c for c in df.columns if "time" in str(c).lower())
    tarr = (pd.to_numeric(df[tc], errors="coerce") / 3600).values.astype(float)

    wcols = [c for c in df.columns
             if isinstance(c, str) and len(c) >= 2
             and c[0].isalpha() and any(ch.isdigit() for ch in c)]
    dw    = df[wcols].apply(pd.to_numeric, errors="coerce")

    bp = [w for w in dw.columns if w.endswith("11")]
    if bp:
        dw = dw.subtract(dw[bp].mean(axis=1), axis=0)

    # ── Figure: 2 panels (OD + μ(t)) ─────────────────────────────────────────
    fig, (ax_od, ax_mu) = plt.subplots(2, 1, figsize=(9, 8), sharex=True,
                                        gridspec_kw={"hspace": 0.10})

    for label, wells, color in GROUPS:
        wok = [w for w in wells if w in dw.columns]
        if not wok:
            print(f"  Warning: no wells for {label}", file=sys.stderr)
            continue
        od = dw[wok].astype(float).mean(axis=1).values
        se = dw[wok].astype(float).sem(axis=1).values

        leg_label = f"{label} µg/mL" if label != "ctrl" else "0 µg/mL (ctrl)"
        lw = 2.2 if label == "ctrl" else 1.5

        # OD panel
        ax_od.plot(tarr, od, color=color, lw=lw, label=leg_label)
        ax_od.fill_between(tarr, od - se, od + se, color=color, alpha=0.15)

        # μ(t) panel
        tw, mu = smooth_mu(tarr, od)
        ax_mu.plot(tw, mu, color=color, lw=lw)

    # OD panel formatting
    ax_od.set_ylabel("OD₆₀₀")
    ax_od.set_title("CP30 (ST736) — OD₆₀₀ and μ(t) across ampicillin concentrations")
    ax_od.legend(title="Ampicillin", fontsize=8, title_fontsize=8,
                 loc="upper right", ncol=2)
    ax_od.grid(True, alpha=0.4)
    ax_od.set_ylim(bottom=-0.05)

    # μ(t) panel formatting
    ax_mu.axhline(0, color="#aaa", lw=0.8)
    ax_mu.set_xlabel("Time (h)")
    ax_mu.set_ylabel("μ(t) = d(ln OD)/dt  [h⁻¹]")
    ax_mu.set_ylim(-0.2, 1.3)   # clip early-noise spikes; focus on growth range
    ax_mu.grid(True, alpha=0.4)
    ax_mu.set_xticks(np.arange(0, np.nanmax(tarr) + 2, 4))

    # Save
    os.makedirs(OUTDIR, exist_ok=True)
    out = os.path.join(OUTDIR, OUTFILE)
    fig.savefig(out, dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved: {out}")


if __name__ == "__main__":
    main()
