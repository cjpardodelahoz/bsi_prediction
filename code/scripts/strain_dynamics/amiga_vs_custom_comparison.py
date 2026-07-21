"""
Compare AMiGA (GP regression) vs the project's custom loglinear/piecewise
pipeline on Experiment 1 data (patient 1179 isolates, BHI, 37C).

Reads:
  - analyses/strain_dynamics/amiga_test/summary/Exp1_summary.txt   (AMiGA per-well params)
  - analyses/strain_dynamics/amiga_test/derived/Exp1_gp_data.txt   (AMiGA GP curves/derivative)
  - code/scripts/strain_dynamics/exp1_params.py results (hardcoded below;
    values reproduced from that script's stdout, see comment)

Outputs (analyses/strain_dynamics/amiga_test/):
  growth_rate_comparison.png
  cp30_cp31_biphasic_comparison.png
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

WD = "analyses/strain_dynamics/amiga_test"

# --- Custom pipeline results (from code/scripts/strain_dynamics/exp1_params.py) ---
# Monophasic isolates: single mu from the replicate-mean curve (R2-based steepest window)
CUSTOM_MONO = {
    "CP18": 0.899, "CP19": 1.003, "CP20": 1.019,
    "CP21": 1.007, "CP23": 1.033, "CP1": 1.022,
}
# Biphasic isolates: Phase 1 / Phase 2 mu, and the detected phase boundary (h)
CUSTOM_BIPHASIC = {
    "CP30": {"mu1": 0.624, "mu2": 0.130, "t_break": 5.83},
    "CP31": {"mu1": 0.672, "mu2": 0.156, "t_break": 5.83},
}

ORDER = ["CP18", "CP19", "CP20", "CP21", "CP23", "CP1", "CP30", "CP31"]
ST_COLOR = {"ST18": "#4C72B0", "ST736": "#C44E52", "ST17": "#55A868"}


def fig_growth_rate_comparison(summary):
    agg = summary.groupby("Isolate")["gr"].agg(["mean", "std"]).reindex(ORDER)

    fig, ax = plt.subplots(figsize=(9, 5))
    x = np.arange(len(ORDER))
    w = 0.35

    st_map = summary.drop_duplicates("Isolate").set_index("Isolate")["ST"]
    colors = [ST_COLOR[st_map[iso]] for iso in ORDER]

    ax.bar(x - w / 2, agg["mean"], width=w, yerr=agg["std"], capsize=3,
           color=colors, alpha=0.85, label="AMiGA (mean gr \u00b1 SD, n=4 wells)")

    custom_vals = []
    for iso in ORDER:
        if iso in CUSTOM_MONO:
            custom_vals.append(CUSTOM_MONO[iso])
        else:
            custom_vals.append(CUSTOM_BIPHASIC[iso]["mu1"])
    ax.scatter(x + w / 2, custom_vals, marker="D", s=60, color="black", zorder=5,
               label="Custom pipeline (\u03bc, Phase 1 for CP30/CP31)")

    # Phase 2 mu for biphasic isolates
    for i, iso in enumerate(ORDER):
        if iso in CUSTOM_BIPHASIC:
            ax.scatter(i + w / 2, CUSTOM_BIPHASIC[iso]["mu2"], marker="v", s=60,
                       color="dimgray", zorder=5,
                       label="Custom pipeline (\u03bc, Phase 2)" if iso == "CP30" else None)

    ax.set_xticks(x)
    ax.set_xticklabels(ORDER)
    ax.set_ylabel("Specific growth rate (h\u207b\u00b9)")
    ax.set_title("Experiment 1 \u2014 AMiGA vs custom pipeline growth rate estimates")
    ax.legend(fontsize=8, loc="upper right")
    ax.axhline(0, color="gray", lw=0.5)
    fig.tight_layout()
    outpath = os.path.join(WD, "growth_rate_comparison.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")
    return agg


def fig_biphasic_comparison(summary, gp):
    fig, axes = plt.subplots(2, 2, figsize=(11, 8), sharex="col")

    for col, iso in enumerate(["CP30", "CP31"]):
        wells = summary.loc[summary.Isolate == iso, "Sample_ID"].tolist()
        t_break_custom = CUSTOM_BIPHASIC[iso]["t_break"]

        ax_od = axes[0, col]
        ax_mu = axes[1, col]

        for sid in wells:
            sub = gp[gp.Sample_ID == sid].sort_values("Time")
            ax_od.plot(sub.Time, sub.OD_Data, "o", ms=2.5, color="#cccccc", zorder=1)
            ax_od.plot(sub.Time, sub.OD_Fit, "-", lw=1.3, color="#C44E52", alpha=0.7, zorder=2)
            ax_mu.plot(sub.Time, sub.GP_Derivative, "-", lw=1.3, color="#C44E52", alpha=0.7, zorder=2)

        ax_od.set_title(f"{iso} (ST736)")
        ax_od.set_ylabel("OD\u2086\u2080\u2080ta (blank-subtracted)")
        ax_od.axvline(t_break_custom, color="black", ls="--", lw=1.2,
                      label=f"Custom t_break = {t_break_custom} h")
        ax_od.legend(fontsize=7, loc="lower right")

        ax_mu.axvline(t_break_custom, color="black", ls="--", lw=1.2)
        ax_mu.axhline(0, color="gray", lw=0.5)
        ax_mu.set_xlabel("Time (h)")
        ax_mu.set_ylabel("d(ln OD)/dt  (h\u207b\u00b9)")

        # Annotate custom phase mu values
        mu1, mu2 = CUSTOM_BIPHASIC[iso]["mu1"], CUSTOM_BIPHASIC[iso]["mu2"]
        ax_mu.axhline(mu1, color="#2166ac", ls=":", lw=1,
                      label=f"Custom \u03bc\u2081={mu1}")
        ax_mu.axhline(mu2, color="#2166ac", ls=":", lw=1,
                      label=f"Custom \u03bc\u2082={mu2}")
        ax_mu.legend(fontsize=7, loc="upper right")

        n_diauxie = summary.loc[summary.Isolate == iso, "diauxie"].sum()
        ax_od.text(0.02, 0.95, f"AMiGA flagged diauxie in {int(n_diauxie)}/4 replicate wells",
                   transform=ax_od.transAxes, fontsize=8, va="top",
                   bbox=dict(boxstyle="round", fc="white", ec="gray", alpha=0.8))

    fig.suptitle("Experiment 1 \u2014 ST736 biphasic curves: AMiGA GP fit + derivative\n"
                 "(red = AMiGA per-well GP fit/derivative; dashed black = custom-pipeline phase boundary; "
                 "dotted blue = custom-pipeline \u03bc\u2081/\u03bc\u2082)", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.92])
    outpath = os.path.join(WD, "cp30_cp31_biphasic_comparison.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")


def main():
    summary = pd.read_csv(os.path.join(WD, "summary", "Exp1_summary.txt"), sep="\t")
    gp = pd.read_csv(os.path.join(WD, "derived", "Exp1_gp_data.txt"), sep="\t")

    agg = fig_growth_rate_comparison(summary)
    print("\nAMiGA per-isolate gr (mean \u00b1 SD):")
    print(agg.round(3).to_string())

    fig_biphasic_comparison(summary, gp)


if __name__ == "__main__":
    main()
