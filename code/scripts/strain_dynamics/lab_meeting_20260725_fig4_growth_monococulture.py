"""
lab_meeting_20260725_fig4_growth_monococulture.py -- CP18 ("fast") vs CP30
("slow") maximum specific growth rate (mu_max) from the GP fits of
Experiment 5, monoculture vs. co-culture, across the ampicillin
dose-response series (0/64/128 ug/mL) -- the same concentration subset and
single-panel dose-response layout as Figure 3. Prepared for the lab
meeting on July 25, 2026.

Data source: Experiment 5 (Exp5_summary.txt), pooled by
--pool-by "Isolate,CultureType,Amp" -- this one experiment already contains
both the monoculture ("individual") and co-culture wells at 0/64/128 ug/mL,
so no other experiment is needed.

Statistics: same convention as Figure 1/the original Figure 4 -- mean(gr)
+/- Z*std(gr) from AMiGA's posterior summary, a 95% CI (Z ~ 1.96).

Styling: one panel, x-axis = ampicillin concentration (0/64/128 ug/mL, as
in Figure 3). At each concentration, both isolates' monoculture AND
co-culture values are shown (4 points per concentration): monoculture =
open circle, joined across concentrations by a SOLID line; co-culture =
filled circle, joined across concentrations by a DASHED line. Both series
for a given isolate share that isolate's own colour (CP18 vermillion, CP30
blue -- same scheme as every other figure this session). Marker/whisker
sizing matches Figures 2/3 (ms=1.5, thin lines/whiskers).

Outputs:
  document/plots/lab_meeting_20260725_fig4_growth_monococulture.pdf   (Illustrator)
  analyses/strain_dynamics/lab_meeting_20260725/figures/fig4_growth_monococulture.png (qmd)
  analyses/strain_dynamics/lab_meeting_20260725/figures/fig4_growth_monococulture_stats.csv
"""
import os
import numpy as np
import pandas as pd
from scipy.stats import norm
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42  # embed as TrueType, not Type 3, so text stays editable in Illustrator
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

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
CONCENTRATIONS = [0, 64, 128]  # co-culture subset tested in Experiment 5 (matches Fig. 3)
CULTURE_TYPES = ["individual", "coculture"]  # Exp5 mapping's own vocabulary (monoculture == "individual")
CULTURE_STYLE = {
    "individual": {"linestyle": "--", "filled": False},  # monoculture: dashed line, open circle
    "coculture": {"linestyle": "-", "filled": True},     # co-culture: solid line, filled circle
}
CONFIDENCE = 95.0
Z = norm.ppf((100 - (100 - CONFIDENCE) / 2) / 100)  # matches amiga compare's z-value (~1.96 for 95%)


def main():
    summary = pd.read_csv(os.path.join(WD, "summary", "Exp5_summary.txt"), sep="\t")
    summary = summary.set_index(["Isolate", "CultureType", "Amp"])

    rows = []
    for iso in ISOLATES:
        for ct in CULTURE_TYPES:
            for amp in CONCENTRATIONS:
                row = summary.loc[(iso, ct, amp)]
                mean, sd = row["mean(gr)"], row["std(gr)"]
                rows.append({
                    "Isolate": iso, "CultureType": ct, "Amp": amp,
                    "umax_mean": mean, "umax_low": mean - Z * sd, "umax_high": mean + Z * sd,
                })
    stats = pd.DataFrame(rows)

    stats_path = os.path.join(OUTDIR_PNG, "fig4_growth_monococulture_stats.csv")
    stats.round(4).to_csv(stats_path, index=False)
    print(stats.round(3).to_string(index=False))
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
    fig, ax = plt.subplots(figsize=(3.68, 2.8))
    x_pos = np.arange(len(CONCENTRATIONS))

    for iso in ISOLATES:
        for ct in CULTURE_TYPES:
            sub = stats[(stats.Isolate == iso) & (stats.CultureType == ct)].set_index("Amp").loc[CONCENTRATIONS]
            means = sub["umax_mean"].values
            err_low = means - sub["umax_low"].values
            err_high = sub["umax_high"].values - means
            style = CULTURE_STYLE[ct]

            ax.plot(x_pos, means, linestyle=style["linestyle"], lw=0.65, color=COLOR[iso], zorder=1)
            if style["filled"]:
                ax.errorbar(x_pos, means, yerr=[err_low, err_high], fmt="o", ms=3,
                            color=COLOR[iso], ecolor=COLOR[iso], elinewidth=0.65,
                            capsize=3, capthick=0.65, zorder=2)
            else:
                ax.errorbar(x_pos, means, yerr=[err_low, err_high], fmt="o", ms=3,
                            markerfacecolor="none", markeredgecolor=COLOR[iso], markeredgewidth=0.65,
                            ecolor=COLOR[iso], elinewidth=0.65, capsize=3, capthick=0.65, zorder=2)

    ax.set_xticks(x_pos)
    ax.set_xticklabels([str(c) for c in CONCENTRATIONS])
    ax.set_xlabel("Ampicillin (\u00b5g/mL)")
    ax.set_ylabel("\u03bc$_{max}$ (h$^{-1}$)")
    ax.set_title("Max. growth rate vs. ampicillin: mono- vs. co-culture", fontsize=9)
    ax.spines["top"].set_visible(False)
    ax.spines["right"].set_visible(False)
    ax.grid(False)
    ax.set_ylim(bottom=0)

    isolate_legend = [Line2D([0], [0], marker="o", linestyle="none", color=COLOR[iso],
                              markerfacecolor=COLOR[iso], ms=5, label=LABEL[iso]) for iso in ISOLATES]
    style_legend = [
        Line2D([0], [0], marker="o", linestyle="--", color="gray", markerfacecolor="none",
               markeredgecolor="gray", markeredgewidth=0.65, ms=5, lw=0.65, label="Monoculture"),
        Line2D([0], [0], marker="o", linestyle="-", color="gray", markerfacecolor="gray",
               markeredgecolor="gray", ms=5, lw=0.65, label="Co-culture"),
    ]
    leg1 = ax.legend(handles=isolate_legend, fontsize=7, loc="upper right", frameon=False,
                      bbox_to_anchor=(1.0, 1.0))
    ax.add_artist(leg1)
    ax.legend(handles=style_legend, fontsize=7, loc="upper right", frameon=False,
              bbox_to_anchor=(1.0, 0.8))

    fig.tight_layout()
    png_path = os.path.join(OUTDIR_PNG, "fig4_growth_monococulture.png")
    pdf_path = os.path.join(OUTDIR_PDF, "lab_meeting_20260725_fig4_growth_monococulture.pdf")
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    print("Wrote:", png_path)
    print("Wrote:", pdf_path)


if __name__ == "__main__":
    main()
