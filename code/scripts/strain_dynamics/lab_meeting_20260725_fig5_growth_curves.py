"""
lab_meeting_20260725_fig5_growth_curves.py -- Smoothed growth curves in BHI
(Experiment 1, antibiotic-free) for ST18 (isolate CP19) and ST736 (isolate
CP30), each as a single mean line with an uncertainty ribbon, both on the
same axes. Prepared for the lab meeting on July 25, 2026.

No AMiGA/GP fitting is used here -- both the line and the ribbon come
directly from the observed raw (blank-subtracted) OD600 data: at each
observed timepoint, the mean and SD are computed across that isolate's 4
replicate wells. The resulting mean curve is already smooth because it is
an average across replicates, not a per-well trace.

Data source: Experiment 1 raw data (`data/Exp1.txt`) and well mapping
(`mapping/Exp1.txt`), restricted to Isolate == CP19 (representing ST18,
"fast") and Isolate == CP30 (representing ST736, "slow") -- NOT the CP18
well used to represent ST18 in Figure 1.

Outputs:
  document/plots/lab_meeting_20260725_fig5_growth_curves.pdf   (Illustrator)
  analyses/strain_dynamics/lab_meeting_20260725/figures/fig5_growth_curves.png (qmd)
  analyses/strain_dynamics/lab_meeting_20260725/figures/fig5_growth_curves_stats.csv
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

WD = os.path.join(_ROOT, "analyses", "strain_dynamics", "amiga", "exp1")
OUTDIR_PNG = os.path.join(_ROOT, "analyses", "strain_dynamics", "lab_meeting_20260725", "figures")
OUTDIR_PDF = os.path.join(_ROOT, "document", "plots")
os.makedirs(OUTDIR_PNG, exist_ok=True)
os.makedirs(OUTDIR_PDF, exist_ok=True)

ISOLATES = ["CP19", "CP30"]
ST = {"CP19": "ST18", "CP30": "ST736"}
LABEL = {"CP19": "Fast (ST18)", "CP30": "Slow (ST736)"}
COLOR = {"CP19": "#D55E00", "CP30": "#0072B2"}  # warm vermillion = fast, cool blue = slow (Wong 2011 colorblind-safe palette)


def load_data():
    """Load raw (blank-subtracted) Exp1 OD data and well->isolate mapping."""
    data = pd.read_csv(os.path.join(WD, "data", "Exp1.txt"), sep="\t", index_col=0)
    mapping = pd.read_csv(os.path.join(WD, "mapping", "Exp1.txt"), sep="\t", index_col=0)
    time_h = data.columns.astype(float) / 3600.0
    data.columns = time_h
    return data, mapping


def main():
    data, mapping = load_data()

    rows = []
    curves = {}
    for iso in ISOLATES:
        wells = mapping[mapping.Isolate == iso].index
        sub = data.loc[wells]
        mean = sub.mean(axis=0)
        sd = sub.std(axis=0, ddof=1)
        curves[iso] = {"time": mean.index.values, "mean": mean.values, "sd": sd.values}
        for t, m, s in zip(mean.index.values, mean.values, sd.values):
            rows.append({"Isolate": iso, "ST": ST[iso], "Time_h": t,
                         "OD_mean": m, "OD_low": m - s, "OD_high": m + s})
    stats = pd.DataFrame(rows)

    stats_path = os.path.join(OUTDIR_PNG, "fig5_growth_curves_stats.csv")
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
    fig, ax = plt.subplots(figsize=(4.0, 3.0))

    for iso in ISOLATES:
        c = curves[iso]
        ax.plot(c["time"], c["mean"], "-", lw=1.2, color=COLOR[iso], label=LABEL[iso], zorder=2)
        ax.fill_between(c["time"], c["mean"] - c["sd"], c["mean"] + c["sd"],
                         color=COLOR[iso], alpha=0.2, linewidth=0, zorder=1)

    ax.set_xlabel("Time (h)")
    ax.set_ylabel("OD$_{600}$")
    ax.set_title("Growth in BHI (Experiment 1)", fontsize=9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)
    ax.set_ylim(bottom=0)
    ax.legend(fontsize=7.5, loc="lower right", frameon=False)

    fig.tight_layout()
    png_path = os.path.join(OUTDIR_PNG, "fig5_growth_curves.png")
    pdf_path = os.path.join(OUTDIR_PDF, "lab_meeting_20260725_fig5_growth_curves.pdf")
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    print("Wrote:", png_path)
    print("Wrote:", pdf_path)


if __name__ == "__main__":
    main()
