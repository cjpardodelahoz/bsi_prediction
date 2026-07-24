"""
lab_meeting_20260725_fig3_coculture_dose_response.py -- CP18 ("fast") vs CP30
("slow") ampicillin dose-response IN CO-CULTURE: max OD and stationary death
(both in raw OD600 units), point-and-whisker across the concentration series,
one strain's points connected by a solid line of its own colour. Prepared for
the lab meeting on July 25, 2026.

Same data source, panels, and styling as Figure 2
(lab_meeting_20260725_fig2_dose_response.py), except:
  - Data source: Experiment 5, CultureType == "coculture" only (not the
    "individual"/monoculture wells also present in that experiment).
  - Concentrations: 0, 64, 128 ug/mL only (the co-culture subset tested).

Both panels are computed directly from the observed raw (blank-subtracted)
data, per replicate well:
  well max OD           = max(OD(t)) over the whole time course
  well final OD         = OD(t) at the last observed timepoint
  well stationary death = well max OD - well final OD

These per-well values are then averaged (mean, SD) within each isolate x
concentration group for plotting. The CP18 / 0 ug/mL / co-culture condition
has only 1 replicate well (the other replicate was excluded, see Well
exclusions in the Experiment 5 write-up) -- its SD is reported as 0 and this
is flagged with a note printed to stdout.

Outputs:
  document/plots/lab_meeting_20260725_fig3_coculture_dose_response.pdf   (Illustrator)
  analyses/strain_dynamics/lab_meeting_20260725/figures/fig3_coculture_dose_response.png (qmd)
  analyses/strain_dynamics/lab_meeting_20260725/figures/fig3_coculture_dose_response_stats.csv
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
CONCENTRATIONS = [0, 64, 128]  # co-culture subset tested in Experiment 5


def load_data():
    """Load raw (blank-subtracted) Exp5 OD data and well->condition mapping."""
    data = pd.read_csv(os.path.join(WD, "data", "Exp5.txt"), sep="\t", index_col=0)
    mapping = pd.read_csv(os.path.join(WD, "mapping", "Exp5.txt"), sep="\t", index_col=0)
    time_h = data.columns.astype(float) / 3600.0
    data.columns = time_h
    return data, mapping


def observed_stats(data, mapping):
    """Per-well observed max OD and stationary death (max - final), then
    mean/SD across replicate wells for each isolate x concentration
    (co-culture wells only)."""
    well_max = data.max(axis=1)
    well_final = data.iloc[:, -1]
    well_death = well_max - well_final

    out = {}
    for iso in ISOLATES:
        for amp in CONCENTRATIONS:
            wells = mapping[(mapping.Isolate == iso) & (mapping.Amp == amp)
                             & (mapping.CultureType == "coculture")].index
            max_vals = well_max.loc[wells].values
            death_vals = well_death.loc[wells].values
            n = len(wells)
            odmax_sd = max_vals.std(ddof=1) if n > 1 else 0.0
            death_sd = death_vals.std(ddof=1) if n > 1 else 0.0
            if n == 1:
                print(f"NOTE: {iso} @ {amp} ug/mL co-culture has only 1 replicate well "
                      f"({wells[0]}) -- SD reported as 0.")
            out[(iso, amp)] = {
                "n": n,
                "odmax_mean": max_vals.mean(), "odmax_sd": odmax_sd,
                "death_mean": death_vals.mean(), "death_sd": death_sd,
            }
    return out


def main():
    data, mapping = load_data()
    obs = observed_stats(data, mapping)

    rows = []
    for iso in ISOLATES:
        for amp in CONCENTRATIONS:
            s = obs[(iso, amp)]
            odmax_mean, odmax_sd = s["odmax_mean"], s["odmax_sd"]
            death_mean, death_sd = s["death_mean"], s["death_sd"]
            rows.append({
                "Isolate": iso, "Amp": amp, "n": s["n"],
                "odmax_mean": odmax_mean, "odmax_low": odmax_mean - odmax_sd, "odmax_high": odmax_mean + odmax_sd,
                "death_mean": death_mean, "death_low": death_mean - death_sd, "death_high": death_mean + death_sd,
            })
    stats = pd.DataFrame(rows)

    stats_path = os.path.join(OUTDIR_PNG, "fig3_coculture_dose_response_stats.csv")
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
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(3.68, 4.0), sharex=True)
    x_pos = np.arange(len(CONCENTRATIONS))

    def panel(ax, mean_col, low_col, high_col, ylabel, title):
        for iso in ISOLATES:
            sub = stats[stats.Isolate == iso].set_index("Amp").loc[CONCENTRATIONS]
            means = sub[mean_col].values
            err_low = means - sub[low_col].values
            err_high = sub[high_col].values - means
            ax.plot(x_pos, means, "-", lw=0.65, color=COLOR[iso], zorder=1)
            ax.errorbar(x_pos, means, yerr=[err_low, err_high], fmt="o", ms=1.5,
                        color=COLOR[iso], ecolor=COLOR[iso], elinewidth=0.65,
                        capsize=3, capthick=0.65, label=LABEL[iso], zorder=2)
        ax.set_ylabel(ylabel)
        ax.set_title(title, fontsize=9)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(False)
        ax.set_ylim(bottom=0)

    panel(ax1, "odmax_mean", "odmax_low", "odmax_high", "Max. OD$_{600}$",
          "Max. OD vs. ampicillin (co-culture)")
    ax1.legend(fontsize=7.5, loc="upper right", frameon=False)

    panel(ax2, "death_mean", "death_low", "death_high", "Stationary death (\u0394 OD$_{600}$)",
          "Stationary death vs. ampicillin (co-culture)")
    ax2.set_xticks(x_pos)
    ax2.set_xticklabels([str(c) for c in CONCENTRATIONS])
    ax2.set_xlabel("Ampicillin (\u00b5g/mL)")

    fig.tight_layout()
    png_path = os.path.join(OUTDIR_PNG, "fig3_coculture_dose_response.png")
    pdf_path = os.path.join(OUTDIR_PDF, "lab_meeting_20260725_fig3_coculture_dose_response.pdf")
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    print("Wrote:", png_path)
    print("Wrote:", pdf_path)


if __name__ == "__main__":
    main()
