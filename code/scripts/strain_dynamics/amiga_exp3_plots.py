"""
amiga_exp3_plots.py — Standard AMiGA-based figure set + parameter table for
Experiment 3 (Cerillo Duet, CP18 vs CP30 individual/co-culture).

Reads:
  analyses/strain_dynamics/amiga/exp3/data/Exp3.txt
  analyses/strain_dynamics/amiga/exp3/mapping/Exp3.txt
  analyses/strain_dynamics/amiga/exp3/derived/Exp3_gp_data.txt (pooled per Isolate x CultureType)

Outputs (analyses/strain_dynamics/amiga/exp3/figures/):
  exp3_raw_od.png       -- raw OD vs time, one panel per isolate, individual vs co-culture
  exp3_ln_od.png        -- ln(OD/OD0) vs time
  exp3_growth_rate.png  -- d(ln OD)/dt vs time with detected phase peaks marked
  exp3_phase_parameters.csv -- one row per isolate x culture-type x detected phase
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

WD = "analyses/strain_dynamics/amiga/exp3"
FIGDIR = os.path.join(WD, "figures")

ISOLATE_ORDER = ["CP18", "CP30"]
CULTURE_COLOR = {"individual": "#2166AC", "coculture": "#92C5DE"}
CULTURE_LABEL = {"individual": "individual", "coculture": "co-culture"}
ISOLATE_COLOR = {"CP18": {"individual": "#2166AC", "coculture": "#92C5DE"},
                  "CP30": {"individual": "#D6604D", "coculture": "#F4A582"}}


def load_observed():
    data = pd.read_csv(os.path.join(WD, "data", "Exp3.txt"), sep="\t", index_col=0)
    mapping = pd.read_csv(os.path.join(WD, "mapping", "Exp3.txt"), sep="\t", index_col=0)

    time_h = data.columns.astype(float) / 3600.0
    data.columns = time_h

    rows = []
    for (isolate, culture), sub_map in mapping.groupby(["Isolate", "CultureType"]):
        wells = sub_map.index
        sub = data.loc[wells]
        mean_od = sub.mean(axis=0)
        sd_od = sub.std(axis=0)
        rows.append(pd.DataFrame({"Isolate": isolate, "CultureType": culture, "Time": time_h,
                                   "OD_mean": mean_od.values, "OD_sd": sd_od.values}))
    return pd.concat(rows, ignore_index=True)


def fig_raw_od(observed, gp):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharex=True)
    for ax, iso in zip(axes, ISOLATE_ORDER):
        for culture in ["individual", "coculture"]:
            obs = observed[(observed.Isolate == iso) & (observed.CultureType == culture)].sort_values("Time")
            fit = gp[(gp.Isolate == iso) & (gp.CultureType == culture)].sort_values("Time")
            od0 = estimate_od0(obs.Time.values, obs.OD_mean.values, fit.Time.values, fit.mu.values)
            fit_od = od0 * np.exp(fit.mu.values)
            color = ISOLATE_COLOR[iso][culture]
            ax.fill_between(obs.Time, obs.OD_mean - obs.OD_sd, obs.OD_mean + obs.OD_sd,
                             color=color, alpha=0.15)
            ax.plot(obs.Time, obs.OD_mean, "o", ms=2, color=color, alpha=0.5)
            ax.plot(fit.Time, fit_od, "-", lw=2, color=color, label=CULTURE_LABEL[culture])
        ax.axhline(0, color="gray", lw=0.5)
        ax.set_title(iso)
        ax.set_xlabel("Time (h)")
        ax.legend(fontsize=8, loc="upper left")
    axes[0].set_ylabel("OD600 (blank-subtracted)")
    fig.suptitle("Experiment 3 \u2014 raw OD, individual vs co-culture, AMiGA GP fit overlay", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    outpath = os.path.join(FIGDIR, "exp3_raw_od.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")


def fig_ln_od(observed, gp):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharex=True)
    for ax, iso in zip(axes, ISOLATE_ORDER):
        for culture in ["individual", "coculture"]:
            obs = observed[(observed.Isolate == iso) & (observed.CultureType == culture)].sort_values("Time")
            fit = gp[(gp.Isolate == iso) & (gp.CultureType == culture)].sort_values("Time")
            od0 = estimate_od0(obs.Time.values, obs.OD_mean.values, fit.Time.values, fit.mu.values)
            ln_obs = np.log(np.clip(obs.OD_mean.values, 1e-6, None) / od0)
            color = ISOLATE_COLOR[iso][culture]
            se = np.sqrt(fit.Sigma.values)
            ax.plot(obs.Time, ln_obs, "o", ms=2, color=color, alpha=0.5)
            ax.plot(fit.Time, fit.mu, "-", lw=2, color=color, label=CULTURE_LABEL[culture])
            ax.fill_between(fit.Time, fit.mu - se, fit.mu + se, color=color, alpha=0.15)
        ax.axhline(0, color="gray", lw=0.5)
        ax.set_title(iso)
        ax.set_xlabel("Time (h)")
        ax.legend(fontsize=8, loc="upper left")
    axes[0].set_ylabel("ln(OD / OD0)")
    fig.suptitle("Experiment 3 \u2014 ln(OD/OD0), individual vs co-culture, AMiGA GP fit overlay", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    outpath = os.path.join(FIGDIR, "exp3_ln_od.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")


def fig_growth_rate(gp):
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharex=True)
    all_phases = []

    for ax, iso in zip(axes, ISOLATE_ORDER):
        for culture in ["individual", "coculture"]:
            sub = gp[(gp.Isolate == iso) & (gp.CultureType == culture)].sort_values("Time")
            t, mu1 = sub.Time.values, sub.mu1.values
            se = np.sqrt(sub.Sigma1.values)

            phases = detect_phases(t, mu1)
            for k, ph in enumerate(phases, start=1):
                ph2 = dict(ph)
                ph2["Isolate"] = iso
                ph2["CultureType"] = culture
                ph2["Phase"] = k
                all_phases.append(ph2)

            color = ISOLATE_COLOR[iso][culture]
            ax.plot(t, mu1, "-", lw=2, color=color, label=CULTURE_LABEL[culture])
            ax.fill_between(t, mu1 - se, mu1 + se, color=color, alpha=0.15)
            for ph in phases:
                ax.plot(ph["t_peak"], ph["mu_peak"], "o", ms=7, color="black", zorder=5)
        ax.axhline(0, color="gray", lw=0.5)
        ax.set_title(iso)
        ax.set_xlabel("Time (h)")
        ax.legend(fontsize=8, loc="upper right")
    axes[0].set_ylabel("d(ln OD)/dt (h\u207b\u00b9)")
    fig.suptitle("Experiment 3 \u2014 specific growth rate, individual vs co-culture, detected phases marked", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    outpath = os.path.join(FIGDIR, "exp3_growth_rate.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")

    return pd.DataFrame(all_phases)[["Isolate", "CultureType", "Phase", "t_start", "t_end", "t_peak", "mu_peak"]]


def main():
    os.makedirs(FIGDIR, exist_ok=True)

    observed = load_observed()
    gp = pd.read_csv(os.path.join(WD, "derived", "Exp3_gp_data.txt"), sep="\t")

    fig_raw_od(observed, gp)
    fig_ln_od(observed, gp)
    params = fig_growth_rate(gp)

    outcsv = os.path.join(FIGDIR, "exp3_phase_parameters.csv")
    params.round(4).to_csv(outcsv, index=False)
    print(f"Saved {outcsv}")
    print(params.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
