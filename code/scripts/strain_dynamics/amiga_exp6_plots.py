"""
amiga_exp6_plots.py — Standard AMiGA-based figure set + parameter table for
Experiment 6 (ampicillin dose-response, CP1/CP4/CP10, patient 1044 isolates +
ST17 reference).

Reads:
  analyses/strain_dynamics/amiga/exp6/data/Exp6.txt
  analyses/strain_dynamics/amiga/exp6/mapping/Exp6.txt
  analyses/strain_dynamics/amiga/exp6/derived/Exp6_gp_data.txt   (pooled per Isolate x Amp)

Outputs (analyses/strain_dynamics/amiga/exp6/figures/):
  exp6_raw_od.png       -- raw OD vs time, one panel per isolate, coloured by [ampicillin]
  exp6_ln_od.png        -- ln(OD/OD0) vs time, one panel per isolate
  exp6_growth_rate.png  -- d(ln OD)/dt vs time, one panel per isolate, detected phase peaks marked
  exp6_phase_parameters.csv -- one row per isolate x concentration x detected phase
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

WD = "analyses/strain_dynamics/amiga/exp6"
FIGDIR = os.path.join(WD, "figures")

ISOLATE_ORDER = ["CP1", "CP4", "CP10"]
CONC_ORDER = [1024, 512, 256, 128, 64, 32, 16, 8, 0]
CONC_COLOR = {
    1024: "#7F0000", 512: "#B50000", 256: "#E60000", 128: "#FF5500", 64: "#FF8800",
    32: "#FFAA00", 16: "#FFCC00", 8: "#FFE600", 0: "#2196F3",
}


def load_observed():
    """Return tidy DataFrame: Isolate, Amp, Time (h), OD (mean across replicate wells)."""
    data = pd.read_csv(os.path.join(WD, "data", "Exp6.txt"), sep="\t", index_col=0)
    mapping = pd.read_csv(os.path.join(WD, "mapping", "Exp6.txt"), sep="\t", index_col=0)

    time_h = data.columns.astype(float) / 3600.0
    data.columns = time_h

    rows = []
    for (isolate, amp), sub_map in mapping.groupby(["Isolate", "Amp"]):
        wells = sub_map.index
        sub = data.loc[wells]
        mean_od = sub.mean(axis=0)
        sd_od = sub.std(axis=0)
        rows.append(pd.DataFrame({"Isolate": isolate, "Amp": amp, "Time": time_h,
                                   "OD_mean": mean_od.values, "OD_sd": sd_od.values}))
    return pd.concat(rows, ignore_index=True)


def fig_raw_od(observed, gp):
    fig, axes = plt.subplots(1, 3, figsize=(16, 5), sharex=True, sharey=True)
    for ax, iso in zip(axes, ISOLATE_ORDER):
        for amp in CONC_ORDER:
            obs = observed[(observed.Isolate == iso) & (observed.Amp == amp)].sort_values("Time")
            fit = gp[(gp.Isolate == iso) & (gp.Amp == amp)].sort_values("Time")
            if obs.empty or fit.empty:
                continue
            od0 = estimate_od0(obs.Time.values, obs.OD_mean.values, fit.Time.values, fit.mu.values)
            fit_od = od0 * np.exp(fit.mu.values)
            color = CONC_COLOR[amp]
            label = f"{amp} \u00b5g/mL" if amp else "0 \u00b5g/mL (ctrl)"
            ax.plot(obs.Time, obs.OD_mean, "o", ms=2, color=color, alpha=0.5)
            ax.plot(fit.Time, fit_od, "-", lw=1.6, color=color, label=label)
        ax.axhline(0, color="gray", lw=0.5)
        ax.set_title(iso)
        ax.set_xlabel("Time (h)")
    axes[0].set_ylabel("OD600 (blank-subtracted)")
    axes[-1].legend(fontsize=7, loc="upper right", ncol=1)
    fig.suptitle("Experiment 6 \u2014 raw OD across ampicillin concentrations, AMiGA GP fit overlay", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    outpath = os.path.join(FIGDIR, "exp6_raw_od.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")


def fig_ln_od(observed, gp):
    fig, axes = plt.subplots(1, 3, figsize=(16, 5), sharex=True, sharey=True)
    for ax, iso in zip(axes, ISOLATE_ORDER):
        for amp in CONC_ORDER:
            obs = observed[(observed.Isolate == iso) & (observed.Amp == amp)].sort_values("Time")
            fit = gp[(gp.Isolate == iso) & (gp.Amp == amp)].sort_values("Time")
            if obs.empty or fit.empty:
                continue
            od0 = estimate_od0(obs.Time.values, obs.OD_mean.values, fit.Time.values, fit.mu.values)
            ln_obs = np.log(np.clip(obs.OD_mean.values, 1e-6, None) / od0)
            color = CONC_COLOR[amp]
            label = f"{amp} \u00b5g/mL" if amp else "0 \u00b5g/mL (ctrl)"
            ax.plot(obs.Time, ln_obs, "o", ms=2, color=color, alpha=0.5)
            ax.plot(fit.Time, fit.mu, "-", lw=1.6, color=color, label=label)
        ax.axhline(0, color="gray", lw=0.5)
        ax.set_title(iso)
        ax.set_xlabel("Time (h)")
    axes[0].set_ylabel("ln(OD / OD0)")
    axes[-1].legend(fontsize=7, loc="upper right", ncol=1)
    fig.suptitle("Experiment 6 \u2014 ln(OD/OD0) across ampicillin concentrations, AMiGA GP fit overlay", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    outpath = os.path.join(FIGDIR, "exp6_ln_od.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")


def fig_growth_rate(gp):
    fig, axes = plt.subplots(1, 3, figsize=(16, 5), sharex=True, sharey=True)
    all_phases = []

    for ax, iso in zip(axes, ISOLATE_ORDER):
        for amp in CONC_ORDER:
            sub = gp[(gp.Isolate == iso) & (gp.Amp == amp)].sort_values("Time")
            if sub.empty:
                continue
            t, mu1 = sub.Time.values, sub.mu1.values
            phases = detect_phases(t, mu1)
            for k, ph in enumerate(phases, start=1):
                ph2 = dict(ph)
                ph2["Isolate"] = iso
                ph2["Amp"] = amp
                ph2["Phase"] = k
                all_phases.append(ph2)

            color = CONC_COLOR[amp]
            label = f"{amp} \u00b5g/mL" if amp else "0 \u00b5g/mL (ctrl)"
            ax.plot(t, mu1, "-", lw=1.6, color=color, label=label)
            for ph in phases:
                ax.plot(ph["t_peak"], ph["mu_peak"], "o", ms=5, color="black", zorder=5)
        ax.axhline(0, color="gray", lw=0.5)
        ax.set_title(iso)
        ax.set_xlabel("Time (h)")
    axes[0].set_ylabel("d(ln OD)/dt (h\u207b\u00b9)")
    axes[-1].legend(fontsize=7, loc="upper right", ncol=1)
    fig.suptitle("Experiment 6 \u2014 specific growth rate across ampicillin concentrations, detected phases marked", fontsize=12)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    outpath = os.path.join(FIGDIR, "exp6_growth_rate.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")

    return pd.DataFrame(all_phases)[["Isolate", "Amp", "Phase", "t_start", "t_end", "t_peak", "mu_peak"]]


def main():
    os.makedirs(FIGDIR, exist_ok=True)

    observed = load_observed()
    gp = pd.read_csv(os.path.join(WD, "derived", "Exp6_gp_data.txt"), sep="\t")

    fig_raw_od(observed, gp)
    fig_ln_od(observed, gp)
    params = fig_growth_rate(gp)

    outcsv = os.path.join(FIGDIR, "exp6_phase_parameters.csv")
    params.round(4).to_csv(outcsv, index=False)
    print(f"Saved {outcsv}")
    print(params.round(3).to_string(index=False))


if __name__ == "__main__":
    main()
