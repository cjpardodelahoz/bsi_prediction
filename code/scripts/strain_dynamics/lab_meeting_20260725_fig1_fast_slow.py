"""
lab_meeting_20260725_fig1_fast_slow.py -- Point-and-whisker comparison of
maximum specific growth rate (mu_max) and maximum OD600 between CP18 ("fast",
ST18) and CP30 ("slow", ST736) in antibiotic-free BHI monoculture
(Experiment 1). Prepared for the lab meeting on July 25, 2026.

Statistics
----------
AMiGA has a purpose-built command for exactly this kind of pairwise
comparison of GP-fitted growth parameters: `amiga compare` (libs/compare.py).
It takes each parameter's *mean* and *std* -- already computed by AMiGA's
--sample-posterior fit and saved in every `*_summary.txt` -- and reports a
z-based confidence interval (CI) plus a significance call based on whether
the two conditions' CIs overlap (non-overlapping = significant). This script
reproduces that same simple mean +/- z*std logic directly (rather than
shelling out to the CLI) so the figure's error bars and its significance
annotation are guaranteed to be consistent:
  - Growth rate (mu_max = mean(gr) +/- std(gr)): additive/normal CI, since
    growth rate is already a linear-scale rate parameter.
  - Max OD (from mean(k_log) +/- std(k_log)): AMiGA's GP fits ln(OD/OD0), so
    k_log is a *fold-change* parameter, not raw OD, and each isolate has its
    own OD0. Its CI is computed in log space, then back-transformed through
    each isolate's own OD0 (estimated from the raw data via
    `amiga_analysis.estimate_od0`, same convention as all other experiment
    plot scripts) to raw OD600 -- giving a proper (asymmetric) log-normal CI.
    Note the CI-overlap check is redone independently in OD units (not just
    inherited from the log-space verdict), since OD0 differs between
    isolates and a monotonic per-isolate rescaling does not, in general,
    preserve cross-isolate CI overlap/non-overlap.

Outputs:
  document/plots/lab_meeting_20260725_fig1_umax_maxOD.pdf   (Illustrator)
  analyses/strain_dynamics/lab_meeting_20260725/figures/fig1_umax_maxOD.png (qmd)
  analyses/strain_dynamics/lab_meeting_20260725/figures/fig1_umax_maxOD_stats.csv
"""
import os
import sys
import numpy as np
import pandas as pd
from scipy.stats import norm
import matplotlib
matplotlib.use("Agg")
matplotlib.rcParams["pdf.fonttype"] = 42  # embed as TrueType, not Type 3, so text stays editable in Illustrator
import matplotlib.pyplot as plt

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.abspath(os.path.join(_HERE, "..", "..", ".."))
_CUSTOM = os.path.join(_ROOT, "software", "custom")
sys.path.insert(0, _CUSTOM)
from amiga_analysis import estimate_od0  # noqa: E402

WD = os.path.join(_ROOT, "analyses", "strain_dynamics", "amiga", "exp1")
OUTDIR_PNG = os.path.join(_ROOT, "analyses", "strain_dynamics", "lab_meeting_20260725", "figures")
OUTDIR_PDF = os.path.join(_ROOT, "document", "plots")
os.makedirs(OUTDIR_PNG, exist_ok=True)
os.makedirs(OUTDIR_PDF, exist_ok=True)

ISOLATES = ["CP18", "CP30"]
LABEL = {"CP18": "Fast\n(ST18)", "CP30": "Slow\n(ST736)"}
COLOR = {"CP18": "#D55E00", "CP30": "#0072B2"}  # warm vermillion = fast, cool blue = slow (Wong 2011 colorblind-safe palette)
CONFIDENCE = 95.0
Z = norm.ppf((100 - (100 - CONFIDENCE) / 2) / 100)  # matches amiga compare's z-value (~1.96 for 95%)


def load_od0():
    """Estimate each isolate's OD0 from the raw (blank-subtracted) Exp1 data."""
    data = pd.read_csv(os.path.join(WD, "data", "Exp1.txt"), sep="\t", index_col=0)
    mapping = pd.read_csv(os.path.join(WD, "mapping", "Exp1.txt"), sep="\t", index_col=0)
    gp = pd.read_csv(os.path.join(WD, "derived", "Exp1_gp_data.txt"), sep="\t", index_col=0)
    time_h = data.columns.astype(float) / 3600.0
    data.columns = time_h

    od0 = {}
    for iso in ISOLATES:
        wells = mapping[mapping.Isolate == iso].index
        obs_od = data.loc[wells].mean(axis=0).values
        fit = gp[gp.Isolate == iso].sort_values("Time")
        od0[iso] = estimate_od0(time_h.values, obs_od, fit.Time.values, fit.mu.values)
    return od0


def sig_diff(low_a, high_a, low_b, high_b):
    """True if the two confidence intervals do NOT overlap (AMiGA's own convention)."""
    return not ((low_a <= high_b) and (low_b <= high_a))


def main():
    summary = pd.read_csv(os.path.join(WD, "summary", "Exp1_summary.txt"), sep="\t")
    summary = summary.set_index("Isolate")
    od0 = load_od0()

    rows = []
    for iso in ISOLATES:
        row = summary.loc[iso]
        gr_mean, gr_sd = row["mean(gr)"], row["std(gr)"]
        gr_low, gr_high = gr_mean - Z * gr_sd, gr_mean + Z * gr_sd

        k_mean, k_sd = row["mean(k_log)"], row["std(k_log)"]
        od_mean = od0[iso] * np.exp(k_mean)
        od_low = od0[iso] * np.exp(k_mean - Z * k_sd)
        od_high = od0[iso] * np.exp(k_mean + Z * k_sd)

        rows.append({
            "Isolate": iso,
            "umax_mean": gr_mean, "umax_low": gr_low, "umax_high": gr_high,
            "maxOD_mean": od_mean, "maxOD_low": od_low, "maxOD_high": od_high,
        })
    stats = pd.DataFrame(rows).set_index("Isolate")

    umax_sig = sig_diff(stats.loc["CP18", "umax_low"], stats.loc["CP18", "umax_high"],
                         stats.loc["CP30", "umax_low"], stats.loc["CP30", "umax_high"])
    maxod_sig = sig_diff(stats.loc["CP18", "maxOD_low"], stats.loc["CP18", "maxOD_high"],
                          stats.loc["CP30", "maxOD_low"], stats.loc["CP30", "maxOD_high"])

    stats_path = os.path.join(OUTDIR_PNG, "fig1_umax_maxOD_stats.csv")
    stats.to_csv(stats_path)
    print(stats.to_string())
    print(f"umax {CONFIDENCE:.0f}% CI non-overlap (significant):", umax_sig)
    print(f"maxOD {CONFIDENCE:.0f}% CI non-overlap (significant):", maxod_sig)
    print("Wrote:", stats_path)

    plt.rcParams.update({
        "font.size": 9,
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "axes.linewidth": 0.8,
        "figure.facecolor": "white",
        "axes.facecolor": "white",
        "savefig.facecolor": "white",
    })
    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(4.6, 2.7))

    def panel(ax, mean_col, low_col, high_col, ylabel, sig, title):
        for i, iso in enumerate(ISOLATES):
            mean = stats.loc[iso, mean_col]
            err_low = mean - stats.loc[iso, low_col]
            err_high = stats.loc[iso, high_col] - mean
            ax.errorbar(i, mean, yerr=[[err_low], [err_high]], fmt="o", ms=3.5,
                        color=COLOR[iso], ecolor=COLOR[iso], elinewidth=0.75,
                        capsize=4, capthick=0.75)
        ax.set_xticks([0, 1])
        ax.set_xticklabels([LABEL[iso] for iso in ISOLATES])
        ax.set_xlim(-0.6, 1.6)
        ax.set_ylabel(ylabel)
        ax.set_title(title, fontsize=9)
        ax.spines["top"].set_visible(False)
        ax.spines["right"].set_visible(False)
        ax.grid(False)
        ymax = stats[high_col].max()
        ymin = min(0, stats[low_col].min())
        headroom = (ymax - ymin) * 0.18
        ax.set_ylim(ymin, ymax + headroom * (1.8 if sig else 1.0))
        if sig:
            y0 = ymax + headroom * 0.5
            y1 = ymax + headroom * 0.7
            ax.plot([0, 0, 1, 1], [y0, y1, y1, y0], lw=1, color="black")
            ax.text(0.5, y1, "*", ha="center", va="bottom", fontsize=14)

    panel(ax1, "umax_mean", "umax_low", "umax_high", "\u03bc$_{max}$ (h$^{-1}$)",
          umax_sig, "Max. growth rate")
    panel(ax2, "maxOD_mean", "maxOD_low", "maxOD_high", "Max. OD$_{600}$",
          maxod_sig, "Max. OD")

    fig.tight_layout()
    png_path = os.path.join(OUTDIR_PNG, "fig1_umax_maxOD.png")
    pdf_path = os.path.join(OUTDIR_PDF, "lab_meeting_20260725_fig1_umax_maxOD.pdf")
    fig.savefig(png_path, dpi=300)
    fig.savefig(pdf_path)
    print("Wrote:", png_path)
    print("Wrote:", pdf_path)


if __name__ == "__main__":
    main()
