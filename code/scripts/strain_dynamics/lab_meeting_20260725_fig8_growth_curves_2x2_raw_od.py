"""Four-panel raw-OD CP18/CP30 curves in monoculture and co-culture.

Uses Experiment 5 (July 4, 2026) blank-subtracted OD600 data for 0 and
128 ug/mL ampicillin. Each panel shows the mean raw OD600 across replicate
wells with an SD ribbon, matching the visual style of lab-meeting Figure 6.

Outputs:
  document/plots/lab_meeting_20260725_fig8_growth_curves_2x2_raw_od.pdf
  analyses/strain_dynamics/lab_meeting_20260725/figures/fig8_growth_curves_2x2_raw_od.png
  analyses/strain_dynamics/lab_meeting_20260725/figures/fig8_growth_curves_2x2_raw_od_stats.csv
"""
import os

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
import matplotlib.pyplot as plt


_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.abspath(os.path.join(_HERE, "..", "..", ".."))
WD = os.path.join(_ROOT, "analyses", "strain_dynamics", "amiga", "exp5")
OUTDIR_PNG = os.path.join(
    _ROOT, "analyses", "strain_dynamics", "lab_meeting_20260725", "figures"
)
OUTDIR_PDF = os.path.join(_ROOT, "document", "plots")

ISOLATES = ["CP18", "CP30"]
LABEL = {"CP18": "Fast (ST18)", "CP30": "Slow (ST736)"}
COLOR = {"CP18": "#D55E00", "CP30": "#0072B2"}
CONCENTRATIONS = [0, 128]
CULTURE_TYPES = ["individual", "coculture"]
CULTURE_LABEL = {"individual": "Monoculture", "coculture": "Co-culture"}


def load_data():
    """Load Experiment 5 blank-subtracted OD data and well metadata."""
    data = pd.read_csv(os.path.join(WD, "data", "Exp5.txt"), sep="\t", index_col=0)
    mapping = pd.read_csv(os.path.join(WD, "mapping", "Exp5.txt"), sep="\t", index_col=0)
    data.columns = pd.to_numeric(data.columns) / 3600.0
    data.columns.name = "Time_h"
    return data, mapping


def summarize_curves(data, mapping):
    """Calculate raw-OD mean and sample SD across replicate wells."""
    curves = {}
    rows = []
    for amp in CONCENTRATIONS:
        for culture in CULTURE_TYPES:
            for isolate in ISOLATES:
                selected = mapping[
                    (mapping["Isolate"] == isolate)
                    & (mapping["CultureType"] == culture)
                    & (mapping["Amp"] == amp)
                ]
                wells = selected.index.tolist()
                if not wells:
                    raise ValueError(
                        f"No wells found for {isolate}, {culture}, {amp} ug/mL"
                    )

                od = data.loc[wells].to_numpy(dtype=float)
                n = np.isfinite(od).sum(axis=0)
                mean = np.nanmean(od, axis=0)
                sd = np.zeros(mean.shape, dtype=float)
                has_replicates = n > 1
                if np.any(has_replicates):
                    sd[has_replicates] = np.nanstd(
                        od[:, has_replicates], axis=0, ddof=1
                    )
                mean[n == 0] = np.nan
                sd[n == 0] = np.nan
                times = data.columns.to_numpy(dtype=float)
                curves[(amp, culture, isolate)] = {
                    "time": times,
                    "mean": mean,
                    "sd": sd,
                    "n": n,
                }

                for time_h, od_mean, od_sd, n_valid in zip(times, mean, sd, n):
                    rows.append(
                        {
                            "Amp_ug_mL": amp,
                            "CultureType": culture,
                            "Isolate": isolate,
                            "Time_h": time_h,
                            "N_wells": n_valid,
                            "OD600_mean": od_mean,
                            "OD600_low": od_mean - od_sd,
                            "OD600_high": od_mean + od_sd,
                            "Wells": ",".join(wells),
                        }
                    )
    return curves, pd.DataFrame(rows)


def main():
    os.makedirs(OUTDIR_PNG, exist_ok=True)
    os.makedirs(OUTDIR_PDF, exist_ok=True)
    data, mapping = load_data()
    curves, stats = summarize_curves(data, mapping)

    stats_path = os.path.join(
        OUTDIR_PNG, "fig8_growth_curves_2x2_raw_od_stats.csv"
    )
    stats.round(5).to_csv(stats_path, index=False)
    print("Wrote:", stats_path)

    plt.rcParams.update(
        {
            "font.size": 9,
            "font.family": "sans-serif",
            "font.sans-serif": ["Helvetica", "Arial", "DejaVu Sans"],
            "axes.linewidth": 0.8,
            "figure.facecolor": "white",
            "axes.facecolor": "white",
            "savefig.facecolor": "white",
        }
    )
    fig, axes = plt.subplots(2, 2, figsize=(7.2, 5.6), sharex=True, sharey=True)

    for row, amp in enumerate(CONCENTRATIONS):
        for col, culture in enumerate(CULTURE_TYPES):
            ax = axes[row, col]
            for isolate in ISOLATES:
                curve = curves[(amp, culture, isolate)]
                ax.plot(
                    curve["time"], curve["mean"], "-", lw=1.2,
                    color=COLOR[isolate], label=LABEL[isolate], zorder=2
                )
                ax.fill_between(
                    curve["time"],
                    curve["mean"] - curve["sd"],
                    curve["mean"] + curve["sd"],
                    color=COLOR[isolate], alpha=0.2, linewidth=0, zorder=1,
                )

            ax.set_title(
                f"{CULTURE_LABEL[culture]} — {amp} µg/mL ampicillin", fontsize=9
            )
            ax.set_xlabel("Time (h)")
            ax.set_ylabel("OD$_{600}$")
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.grid(False)

    axes[0, 0].legend(fontsize=7.5, loc="upper left", frameon=False)
    fig.tight_layout()

    png_path = os.path.join(
        OUTDIR_PNG, "fig8_growth_curves_2x2_raw_od.png"
    )
    pdf_path = os.path.join(
        OUTDIR_PDF, "lab_meeting_20260725_fig8_growth_curves_2x2_raw_od.pdf"
    )
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    print("Wrote:", png_path)
    print("Wrote:", pdf_path)


if __name__ == "__main__":
    main()
