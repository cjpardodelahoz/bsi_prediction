"""
amiga_exp4_plots.py — Standard AMiGA-based figure set + parameter table for
Experiment 4 (patient-1044, 10 isolates, BHI monoculture, 480 cycles @ 3-min).

Reads:
  analyses/strain_dynamics/amiga/exp4/data/Exp4.txt        (blank-subtracted OD, wells x time)
  analyses/strain_dynamics/amiga/exp4/mapping/Exp4.txt      (Well -> Isolate/Species/ST)
  analyses/strain_dynamics/amiga/exp4/derived/Exp4_gp_data.txt  (pooled GP fit: mu, mu1)

Outputs (analyses/strain_dynamics/amiga/exp4/figures/):
  exp4_raw_od.png       -- raw OD vs time, one panel per isolate (2x5 grid)
  exp4_ln_od.png        -- ln(OD/OD0) vs time
  exp4_growth_rate.png  -- d(ln OD)/dt vs time with detected phase peaks marked
  exp4_phase_parameters.csv -- one row per isolate per detected phase
"""
import os
import sys
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

_HERE = os.path.dirname(os.path.abspath(__file__))
_CUSTOM = os.path.join(_HERE, "..", "..", "..", "software", "custom")
sys.path.insert(0, _CUSTOM)
from amiga_analysis import detect_phases, estimate_od0  # noqa: E402

WD = "analyses/strain_dynamics/amiga/exp4"
FIGDIR = os.path.join(WD, "figures")

ORDER = ["CP2", "CP4", "CP6", "CP8", "CP10", "CP12", "CP14s", "CP16s", "CP14b", "CP16b"]
# not E. faecium (gray), novel ST (green), ST789 (blue)
ISO_COLOR = {
    "CP2": "#7f7f7f", "CP6": "#7f7f7f",
    "CP4": "#55A868", "CP8": "#55A868",
    "CP10": "#4C72B0", "CP12": "#4C72B0", "CP14s": "#4C72B0",
    "CP16s": "#4C72B0", "CP14b": "#4C72B0", "CP16b": "#4C72B0",
}


def load_observed():
    """Return tidy DataFrame: Isolate, Time (h), OD (mean across replicate wells)."""
    data = pd.read_csv(os.path.join(WD, "data", "Exp4.txt"), sep="\t", index_col=0)
    mapping = pd.read_csv(os.path.join(WD, "mapping", "Exp4.txt"), sep="\t", index_col=0)

    time_h = data.columns.astype(float) / 3600.0
    data.columns = time_h

    rows = []
    for isolate, sub_map in mapping.groupby("Isolate"):
        wells = sub_map.index
        sub = data.loc[wells]
        mean_od = sub.mean(axis=0)
        sd_od = sub.std(axis=0)
        rows.append(pd.DataFrame({"Isolate": isolate, "Time": time_h,
                                   "OD_mean": mean_od.values, "OD_sd": sd_od.values}))
    return pd.concat(rows, ignore_index=True)


def fig_raw_od(observed, gp):
    fig, axes = plt.subplots(2, 5, figsize=(19, 7), sharex=True, sharey=True)
    for ax, iso in zip(axes.flat, ORDER):
        obs = observed[observed.Isolate == iso].sort_values("Time")
        fit = gp[gp.Isolate == iso].sort_values("Time")

        od0 = estimate_od0(obs.Time.values, obs.OD_mean.values, fit.Time.values, fit.mu.values)
        fit_od = od0 * np.exp(fit.mu.values)

        color = ISO_COLOR[iso]
        ax.fill_between(obs.Time, obs.OD_mean - obs.OD_sd, obs.OD_mean + obs.OD_sd,
                         color=color, alpha=0.2)
        ax.plot(obs.Time, obs.OD_mean, "o", ms=2.5, color=color, alpha=0.6, label="Observed (mean \u00b1 SD)")
        ax.plot(fit.Time, fit_od, "-", lw=1.8, color="black", label="AMiGA GP fit")
        ax.set_title(iso)
        ax.axhline(0, color="gray", lw=0.5)
        if ax is axes.flat[0]:
            ax.legend(fontsize=7, loc="upper left")
    for ax in axes[-1, :]:
        ax.set_xlabel("Time (h)")
    for ax in axes[:, 0]:
        ax.set_ylabel("OD600 (blank-subtracted)")
    fig.suptitle("Experiment 4 \u2014 raw OD, pooled replicates, AMiGA GP fit overlay (patient 1044)", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    outpath = os.path.join(FIGDIR, "exp4_raw_od.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")


def fig_ln_od(observed, gp):
    fig, axes = plt.subplots(2, 5, figsize=(19, 7), sharex=True, sharey=True)
    for ax, iso in zip(axes.flat, ORDER):
        obs = observed[observed.Isolate == iso].sort_values("Time")
        fit = gp[gp.Isolate == iso].sort_values("Time")

        od0 = estimate_od0(obs.Time.values, obs.OD_mean.values, fit.Time.values, fit.mu.values)
        ln_obs = np.log(np.clip(obs.OD_mean.values, 1e-6, None) / od0)

        color = ISO_COLOR[iso]
        se = np.sqrt(fit.Sigma.values)
        ax.plot(obs.Time, ln_obs, "o", ms=2.5, color=color, alpha=0.6, label="Observed ln(OD/OD0)")
        ax.plot(fit.Time, fit.mu, "-", lw=1.8, color="black", label="AMiGA GP fit")
        ax.fill_between(fit.Time, fit.mu - se, fit.mu + se, color="black", alpha=0.15)
        ax.set_title(iso)
        ax.axhline(0, color="gray", lw=0.5)
        if ax is axes.flat[0]:
            ax.legend(fontsize=7, loc="upper left")
    for ax in axes[-1, :]:
        ax.set_xlabel("Time (h)")
    for ax in axes[:, 0]:
        ax.set_ylabel("ln(OD / OD0)")
    fig.suptitle("Experiment 4 \u2014 ln(OD/OD0), pooled replicates, AMiGA GP fit overlay (patient 1044)", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    outpath = os.path.join(FIGDIR, "exp4_ln_od.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")


def fig_growth_rate(gp):
    fig, axes = plt.subplots(2, 5, figsize=(19, 7), sharex=True, sharey=True)
    all_phases = []

    for ax, iso in zip(axes.flat, ORDER):
        fit = gp[gp.Isolate == iso].sort_values("Time")
        t, mu1 = fit.Time.values, fit.mu1.values
        se = np.sqrt(fit.Sigma1.values)

        phases = detect_phases(t, mu1)
        for k, ph in enumerate(phases, start=1):
            ph2 = dict(ph)
            ph2["Isolate"] = iso
            ph2["Phase"] = k
            all_phases.append(ph2)

        color = ISO_COLOR[iso]
        ax.plot(t, mu1, "-", lw=1.8, color=color, label="AMiGA GP growth rate")
        ax.fill_between(t, mu1 - se, mu1 + se, color=color, alpha=0.2)
        for ph in phases:
            ax.plot(ph["t_peak"], ph["mu_peak"], "o", ms=7, color="black", zorder=5)
        for ph in phases[1:]:
            ax.axvline(ph["t_start"], color="gray", ls="--", lw=1)
        ax.axhline(0, color="gray", lw=0.5)
        ax.set_title(iso)
        if ax is axes.flat[0]:
            ax.legend(fontsize=7, loc="upper right")
    for ax in axes[-1, :]:
        ax.set_xlabel("Time (h)")
    for ax in axes[:, 0]:
        ax.set_ylabel("d(ln OD)/dt (h\u207b\u00b9)")
    fig.suptitle("Experiment 4 \u2014 specific growth rate, pooled replicates, detected phases marked (patient 1044)", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.95])
    outpath = os.path.join(FIGDIR, "exp4_growth_rate.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")

    return pd.DataFrame(all_phases)[["Isolate", "Phase", "t_start", "t_end", "t_peak", "mu_peak"]]


def main():
    os.makedirs(FIGDIR, exist_ok=True)

    observed = load_observed()
    gp = pd.read_csv(os.path.join(WD, "derived", "Exp4_gp_data.txt"), sep="\t")

    fig_raw_od(observed, gp)
    fig_ln_od(observed, gp)
    params = fig_growth_rate(gp)

    outcsv = os.path.join(FIGDIR, "exp4_phase_parameters.csv")
    params.round(4).to_csv(outcsv, index=False)
    print(f"Saved {outcsv}")
    print(params.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
