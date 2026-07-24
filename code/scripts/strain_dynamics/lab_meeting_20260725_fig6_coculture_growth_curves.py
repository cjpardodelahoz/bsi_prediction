"""
lab_meeting_20260725_fig6_coculture_growth_curves.py -- Smoothed growth
curves of CP18 ("fast", ST18) and CP30 ("slow", ST736) IN CO-CULTURE
(Experiment 5), two panels stacked vertically: top = 0 ug/mL ampicillin,
bottom = 128 ug/mL ampicillin. Each panel shows a single mean line with an
uncertainty ribbon per isolate, both isolates on the same axes -- same
style as Figure 5. Prepared for the lab meeting on July 25, 2026.

No AMiGA/GP fitting is used here -- both the line and the ribbon come
directly from the observed raw (blank-subtracted) OD600 data: at each
observed timepoint, the mean and SD are computed across that isolate's
replicate wells (128 ug/mL: CP18 A10/A11, CP30 A22/A23 -- 2 replicates
each; 0 ug/mL: CP18 A7 only -- 1 replicate, SD reported as 0 and flagged
below -- CP30 A18/A19 -- 2 replicates).

Data source: Experiment 5 raw data (`data/Exp5.txt`) and well mapping
(`mapping/Exp5.txt`), restricted to CultureType == "coculture", Isolate ==
CP18 ("fast") and Isolate == CP30 ("slow") -- the same isolates used for
Exp5 in Figures 3/4 (not CP19, which was only used for the Exp1
monoculture comparison in Figure 5). Each panel's title is just its
ampicillin concentration (e.g. "0 ug/mL").

Outputs:
  document/plots/lab_meeting_20260725_fig6_coculture_growth_curves.pdf   (Illustrator)
  analyses/strain_dynamics/lab_meeting_20260725/figures/fig6_coculture_growth_curves.png (qmd)
  analyses/strain_dynamics/lab_meeting_20260725/figures/fig6_coculture_growth_curves_stats.csv
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42  # embed as TrueType, not Type 3, so text stays editable in Illustrator
import matplotlib.pyplot as plt

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.abspath(os.path.join(_HERE, "..", "..", ".."))

WD = os.path.join(_ROOT, "analyses", "strain_dynamics", "amiga", "exp5")
OUTDIR_PNG = os.path.join(_ROOT, "analyses", "strain_dynamics", "lab_meeting_20260725", "figures")
OUTDIR_PDF = os.path.join(_ROOT, "document", "plots")
os.makedirs(OUTDIR_PNG, exist_ok=True)
os.makedirs(OUTDIR_PDF, exist_ok=True)

ISOLATES = ["CP18", "CP30"]
LABEL = {"CP18": "Fast (ST18)", "CP30": "Slow (ST736)"}
COLOR = {"CP18": "#D55E00", "CP30": "#0072B2"}  # warm vermillion = fast, cool blue = slow (Wong 2011 colorblind-safe palette)
CULTURE_TYPE = "coculture"
CONCENTRATIONS = [0, 128]  # top panel, bottom panel (in plotting order)


def load_data():
    """Load raw (blank-subtracted) Exp5 OD data and well->isolate mapping."""
    data = pd.read_csv(os.path.join(WD, "data", "Exp5.txt"), sep="\t", index_col=0)
    mapping = pd.read_csv(os.path.join(WD, "mapping", "Exp5.txt"), sep="\t", index_col=0)
    time_h = data.columns.astype(float) / 3600.0
    data.columns = time_h
    return data, mapping


def main():
    data, mapping = load_data()

    rows = []
    curves = {amp: {} for amp in CONCENTRATIONS}
    for amp in CONCENTRATIONS:
        for iso in ISOLATES:
            wells = mapping[(mapping.Isolate == iso) & (mapping.CultureType == CULTURE_TYPE)
                            & (mapping.Amp == amp)].index
            sub = data.loc[wells]
            mean = sub.mean(axis=0)
            sd = sub.std(axis=0, ddof=1).fillna(0.0) if len(wells) > 1 else pd.Series(0.0, index=mean.index)
            curves[amp][iso] = {"time": mean.index.values, "mean": mean.values, "sd": sd.values}
            if len(wells) == 1:
                print(f"NOTE: {iso} @ {amp} ug/mL coculture has only 1 replicate well ({wells[0]}) -- SD reported as 0.")
            for t, m, s in zip(mean.index.values, mean.values, sd.values):
                rows.append({"Amp": amp, "Isolate": iso, "Time_h": t,
                             "OD_mean": m, "OD_low": m - s, "OD_high": m + s})
    stats = pd.DataFrame(rows)

    stats_path = os.path.join(OUTDIR_PNG, "fig6_coculture_growth_curves_stats.csv")
    stats.round(4).to_csv(stats_path, index=False)
    print("Wrote:", stats_path)

    plt.rcParams.update({
        "font.size": 9,
        "font.family": "sans-serif",
        "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
        "axes.linewidth": 0.8,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
    })
    fig, axes = plt.subplots(2, 1, figsize=(4.0, 5.4), sharex=True)

    for ax, amp in zip(axes, CONCENTRATIONS):
        for iso in ISOLATES:
            c = curves[amp][iso]
            ax.plot(c["time"], c["mean"], "-", lw=1.2, color=COLOR[iso], label=LABEL[iso], zorder=2)
            ax.fill_between(c["time"], c["mean"] - c["sd"], c["mean"] + c["sd"],
                             color=COLOR[iso], alpha=0.2, linewidth=0, zorder=1)
        ax.set_ylabel("OD$_{600}$")
        ax.set_title(f"{amp} \u03bcg/mL", fontsize=9)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(False)
        ax.set_ylim(bottom=0)

    axes[0].legend(fontsize=7.5, loc="upper left", frameon=False)
    axes[-1].set_xlabel("Time (h)")

    fig.tight_layout()
    png_path = os.path.join(OUTDIR_PNG, "fig6_coculture_growth_curves.png")
    pdf_path = os.path.join(OUTDIR_PDF, "lab_meeting_20260725_fig6_coculture_growth_curves.pdf")
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    print("Wrote:", png_path)
    print("Wrote:", pdf_path)


if __name__ == "__main__":
    main()
