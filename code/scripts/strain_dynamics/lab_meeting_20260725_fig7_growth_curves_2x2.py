"""Four-panel CP18/CP30 growth curves in monoculture and co-culture.

Uses Experiment 5 (July 4, 2026) raw blank-subtracted OD data for 0 and
128 ug/mL ampicillin. Each panel shows the mean log10(OD600) across replicate
wells with an SD ribbon, matching the visual style of lab-meeting Figure 6.

Readings at or below 3 SD of the time-matched clean-blank wells are treated as
below the detection limit and omitted before log transformation. The clean-blank
SD is recalculated from raw Experiment 5 blank wells after excluding B1, C1,
and C4, which were already QC-excluded from blank subtraction. This flags
background-level readings during the first ~0–1.25 h, including the early CP30
monoculture trace with a negative blank-subtracted starting value.

Outputs:
  document/plots/lab_meeting_20260725_fig7_growth_curves_2x2.pdf
  analyses/strain_dynamics/lab_meeting_20260725/figures/fig7_growth_curves_2x2.png
  analyses/strain_dynamics/lab_meeting_20260725/figures/fig7_growth_curves_2x2_stats.csv
"""
import os
import sys

import numpy as np
import pandas as pd
import matplotlib

matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42
import matplotlib.pyplot as plt


_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.abspath(os.path.join(_HERE, "..", "..", ".."))
WD = os.path.join(_ROOT, "analyses", "strain_dynamics", "amiga", "exp5")
RAW_XLSX = os.path.join(
    _ROOT, "data", "lab_raw", "growth", "Growth_curve_efaecium_480_20260704.xlsx"
)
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
_CUSTOM = os.path.join(_ROOT, "software", "custom")
sys.path.insert(0, _CUSTOM)
from cerillo_duet import build_layout, extract_cerillo_data  # noqa: E402


def load_data():
    """Load Exp5 blank-subtracted OD data and well metadata."""
    data = pd.read_csv(os.path.join(WD, "data", "Exp5.txt"), sep="\t", index_col=0)
    mapping = pd.read_csv(os.path.join(WD, "mapping", "Exp5.txt"), sep="\t", index_col=0)
    data.columns = pd.to_numeric(data.columns) / 3600.0
    data.columns.name = "Time_h"
    return data, mapping


def load_blank_sd():
    """Estimate time-matched blank SD, excluding QC-flagged blank wells."""
    layout = build_layout(
        {
            "A": "CP18_individual",
            "B": "blank_BHI",
            "C": "blank_BHI",
            "D": "CP30_individual",
            "E": "CP18_coculture",
            "F": "CP30_coculture",
        },
        cols=list(range(1, 7)),
    )
    raw = extract_cerillo_data(RAW_XLSX, layout, used_cols=list(range(1, 7)))
    excluded_blank_wells = {"B1", "C1", "C4"}
    blanks = raw[
        (raw["content"] == "blank_BHI")
        & (~raw["cerillo_well"].isin(excluded_blank_wells))
    ]
    return blanks.groupby("time_h")["OD600"].std(ddof=1)


def summarize_log_curves(data, mapping, blank_sd):
    """Summarize log10 OD after censoring readings below the blank-noise limit."""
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
                times = data.columns.to_numpy(dtype=float)
                sd_blank = np.interp(
                    times,
                    blank_sd.index.to_numpy(dtype=float),
                    blank_sd.to_numpy(dtype=float),
                )
                if np.isnan(sd_blank).any():
                    raise ValueError("Blank SD is missing for one or more data timepoints")
                lod = 3 * sd_blank
                valid = np.isfinite(od) & (od > lod[np.newaxis, :])
                log_od = np.where(valid, np.log10(np.where(valid, od, 1.0)), np.nan)
                n = valid.sum(axis=0)
                mean = np.nanmean(log_od, axis=0)
                sd = np.zeros(mean.shape, dtype=float)
                has_replicates = n > 1
                if np.any(has_replicates):
                    sd[has_replicates] = np.nanstd(
                        log_od[:, has_replicates], axis=0, ddof=1
                    )
                mean[n == 0] = np.nan
                sd[n == 0] = np.nan
                curves[(amp, culture, isolate)] = {
                    "time": times,
                    "mean": mean,
                    "sd": sd,
                    "n": n,
                }

                for time_h, log_mean, log_sd, n_valid, cutoff in zip(
                    times, mean, sd, n, lod
                ):
                    rows.append(
                        {
                            "Amp_ug_mL": amp,
                            "CultureType": culture,
                            "Isolate": isolate,
                            "Time_h": time_h,
                            "N_wells_above_blank_3SD": n_valid,
                            "Blank_3SD_OD_cutoff": cutoff,
                            "log10_OD_mean": log_mean,
                            "log10_OD_low": log_mean - log_sd,
                            "log10_OD_high": log_mean + log_sd,
                            "Wells": ",".join(wells),
                        }
                    )

                n_below_limit = int((~valid & np.isfinite(od)).sum())
                if n_below_limit:
                    print(
                        f"NOTE: {isolate}, {culture}, {amp} ug/mL: "
                        f"excluded {n_below_limit} well-time reading(s) at or below "
                        f"the blank-derived 3-SD detection limit across {', '.join(wells)}. "
                    )
    return curves, pd.DataFrame(rows)


def main():
    os.makedirs(OUTDIR_PNG, exist_ok=True)
    os.makedirs(OUTDIR_PDF, exist_ok=True)
    data, mapping = load_data()
    blank_sd = load_blank_sd()
    curves, stats = summarize_log_curves(data, mapping, blank_sd)

    stats_path = os.path.join(OUTDIR_PNG, "fig7_growth_curves_2x2_stats.csv")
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
            ax.set_ylabel("log$_{10}$ OD$_{600}$")
            ax.spines["top"].set_visible(False)
            ax.spines["right"].set_visible(False)
            ax.grid(False)

    axes[0, 0].legend(fontsize=7.5, loc="upper left", frameon=False)
    fig.tight_layout()

    png_path = os.path.join(OUTDIR_PNG, "fig7_growth_curves_2x2.png")
    pdf_path = os.path.join(OUTDIR_PDF, "lab_meeting_20260725_fig7_growth_curves_2x2.pdf")
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    plt.close(fig)
    print("Wrote:", png_path)
    print("Wrote:", pdf_path)


if __name__ == "__main__":
    main()