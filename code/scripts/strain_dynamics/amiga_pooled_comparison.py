"""
Compare AMiGA with replicate POOLING (--pool-by Isolate --sample-posterior)
against the custom pipeline, which also fits a single curve per isolate
(the replicate-mean OD curve). This is the fair, apples-to-apples comparison
requested after noting that the first comparison (amiga_vs_custom_comparison.py)
fit AMiGA per-well rather than on pooled replicates.

Reads:
  - analyses/strain_dynamics/amiga_test/summary/Exp1_pooled_summary.txt
  - analyses/strain_dynamics/amiga_test/derived/Exp1_pooled_gp_data.txt

Outputs (analyses/strain_dynamics/amiga_test/):
  growth_rate_comparison_pooled.png
  cp30_cp31_biphasic_pooled.png
"""
import os
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

WD = "analyses/strain_dynamics/amiga_test"

CUSTOM_MONO = {
    "CP18": 0.899, "CP19": 1.003, "CP20": 1.019,
    "CP21": 1.007, "CP23": 1.033, "CP1": 1.022,
}
CUSTOM_BIPHASIC = {
    "CP30": {"mu1": 0.624, "mu2": 0.130, "t_break": 5.83},
    "CP31": {"mu1": 0.672, "mu2": 0.156, "t_break": 5.83},
}

ORDER = ["CP18", "CP19", "CP20", "CP21", "CP23", "CP1", "CP30", "CP31"]
ST_COLOR = {"CP18": "#4C72B0", "CP19": "#4C72B0", "CP20": "#4C72B0", "CP21": "#4C72B0",
            "CP23": "#4C72B0", "CP1": "#55A868", "CP30": "#C44E52", "CP31": "#C44E52"}


def fig_growth_rate(pooled):
    p = pooled.set_index("Isolate").reindex(ORDER)

    fig, ax = plt.subplots(figsize=(9, 5))
    x = np.arange(len(ORDER))
    w = 0.35

    ax.bar(x - w / 2, p["mean(gr)"], width=w, yerr=p["std(gr)"], capsize=3,
           color=[ST_COLOR[i] for i in ORDER], alpha=0.85,
           label="AMiGA pooled GP (mean(gr) \u00b1 std, posterior sampling, n=4 wells jointly modeled)")

    custom_vals = [CUSTOM_MONO.get(iso, CUSTOM_BIPHASIC.get(iso, {}).get("mu1")) for iso in ORDER]
    ax.scatter(x + w / 2, custom_vals, marker="D", s=60, color="black", zorder=5,
               label="Custom pipeline \u03bc (fit on replicate-mean curve; Phase 1 for CP30/CP31)")

    for i, iso in enumerate(ORDER):
        if iso in CUSTOM_BIPHASIC:
            ax.scatter(i + w / 2, CUSTOM_BIPHASIC[iso]["mu2"], marker="v", s=60,
                       color="dimgray", zorder=5,
                       label="Custom pipeline \u03bc, Phase 2" if iso == "CP30" else None)

    ax.set_xticks(x)
    ax.set_xticklabels(ORDER)
    ax.set_ylabel("Specific growth rate (h\u207b\u00b9)")
    ax.set_title("Experiment 1 \u2014 AMiGA (pooled replicates) vs custom pipeline")
    ax.legend(fontsize=7.5, loc="upper right")
    ax.axhline(0, color="gray", lw=0.5)
    fig.tight_layout()
    outpath = os.path.join(WD, "growth_rate_comparison_pooled.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")


def fig_biphasic_pooled(gp):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)

    for ax, iso in zip(axes, ["CP30", "CP31"]):
        sub = gp[gp.Isolate == iso].sort_values("Time")
        t_break = CUSTOM_BIPHASIC[iso]["t_break"]
        mu1c, mu2c = CUSTOM_BIPHASIC[iso]["mu1"], CUSTOM_BIPHASIC[iso]["mu2"]

        se = np.sqrt(sub["Sigma1"])
        ax.plot(sub.Time, sub.mu1, "-", color="#C44E52", lw=1.8, label="AMiGA pooled GP derivative")
        ax.fill_between(sub.Time, sub.mu1 - se, sub.mu1 + se, color="#C44E52", alpha=0.2,
                         label="\u00b11 SD (GP posterior)")
        ax.axvline(t_break, color="black", ls="--", lw=1.2, label=f"Custom t_break={t_break} h")
        ax.axhline(mu1c, color="#2166ac", ls=":", lw=1, label=f"Custom \u03bc\u2081={mu1c}")
        ax.axhline(mu2c, color="#2166ac", ls=":", lw=1, label=f"Custom \u03bc\u2082={mu2c}")
        ax.axhline(0, color="gray", lw=0.5)
        ax.set_title(f"{iso} (ST736) \u2014 pooled (n=4)")
        ax.set_xlabel("Time (h)")
        ax.legend(fontsize=7, loc="upper right")

    axes[0].set_ylabel("d(ln OD)/dt, pooled GP (h\u207b\u00b9)")
    fig.suptitle("Experiment 1 \u2014 ST736 pooled-replicate GP derivative vs custom pipeline", fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.94])
    outpath = os.path.join(WD, "cp30_cp31_biphasic_pooled.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")


def main():
    pooled = pd.read_csv(os.path.join(WD, "summary", "Exp1_pooled_summary.txt"), sep="\t")
    gp = pd.read_csv(os.path.join(WD, "derived", "Exp1_pooled_gp_data.txt"), sep="\t")

    fig_growth_rate(pooled)
    print(pooled[["Isolate", "mean(gr)", "std(gr)", "diauxie", "MSE"]].round(3).to_string(index=False))

    fig_biphasic_pooled(gp)


if __name__ == "__main__":
    main()
