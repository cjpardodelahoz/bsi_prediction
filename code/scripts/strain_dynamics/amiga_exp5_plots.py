"""
amiga_exp5_plots.py — Standard AMiGA-based figure set + parameter table for
Experiment 5 (Cerillo Duet, CP18 vs CP30 individual/co-culture, crossed with
ampicillin concentration: 0/64/128 ug/mL).

Reads:
  analyses/strain_dynamics/amiga/exp5/data/Exp5.txt
  analyses/strain_dynamics/amiga/exp5/mapping/Exp5.txt
  analyses/strain_dynamics/amiga/exp5/derived/Exp5_gp_data.txt (pooled per Isolate x CultureType x Amp)

Outputs (analyses/strain_dynamics/amiga/exp5/figures/):
  exp5_raw_od.png            -- raw OD vs time, one panel per isolate, coloured by [amp], individual (solid) vs co-culture (dashed)
  exp5_ln_od.png              -- ln(OD/OD0) vs time
  exp5_growth_rate.png        -- d(ln OD)/dt vs time with detected phase peaks marked
  exp5_phase_parameters.csv   -- one row per isolate x culture-type x amp x detected phase
  exp5_plateau_od.csv         -- one row per isolate x culture-type, one column per amp concentration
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

WD = "analyses/strain_dynamics/amiga/exp5"
FIGDIR = os.path.join(WD, "figures")

ISOLATE_ORDER = ["CP18", "CP30"]
AMP_ORDER = [0, 64, 128]
AMP_COLOR = {0: "#2166AC", 64: "#F4A582", 128: "#B2182B"}
CULTURE_ORDER = ["individual", "coculture"]
CULTURE_LINESTYLE = {"individual": "-", "coculture": "--"}
CULTURE_LABEL = {"individual": "individual", "coculture": "co-culture"}


def load_observed():
    """Return tidy DataFrame: Isolate, CultureType, Amp, Time (h), OD (mean across replicate wells)."""
    data = pd.read_csv(os.path.join(WD, "data", "Exp5.txt"), sep="\t", index_col=0)
    mapping = pd.read_csv(os.path.join(WD, "mapping", "Exp5.txt"), sep="\t", index_col=0)

    time_h = data.columns.astype(float) / 3600.0
    data.columns = time_h

    rows = []
    for (isolate, culture, amp), sub_map in mapping.groupby(["Isolate", "CultureType", "Amp"]):
        wells = sub_map.index
        sub = data.loc[wells]
        mean_od = sub.mean(axis=0)
        sd_od = sub.std(axis=0)
        rows.append(pd.DataFrame({"Isolate": isolate, "CultureType": culture, "Amp": amp, "Time": time_h,
                                   "OD_mean": mean_od.values, "OD_sd": sd_od.values}))
    return pd.concat(rows, ignore_index=True)


def _label(amp, culture):
    return f"{amp} \u00b5g/mL, {CULTURE_LABEL[culture]}"


def fig_raw_od(observed, gp):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharex=True, sharey=True)
    plateau_rows = []
    for ax, iso in zip(axes, ISOLATE_ORDER):
        for amp in AMP_ORDER:
            for culture in CULTURE_ORDER:
                obs = observed[(observed.Isolate == iso) & (observed.CultureType == culture) &
                               (observed.Amp == amp)].sort_values("Time")
                fit = gp[(gp.Isolate == iso) & (gp.CultureType == culture) & (gp.Amp == amp)].sort_values("Time")
                if obs.empty or fit.empty:
                    continue
                od0 = estimate_od0(obs.Time.values, obs.OD_mean.values, fit.Time.values, fit.mu.values)
                fit_od = od0 * np.exp(fit.mu.values)
                color = AMP_COLOR[amp]
                ls = CULTURE_LINESTYLE[culture]
                ax.plot(obs.Time, obs.OD_mean, "o", ms=2, color=color, alpha=0.4)
                ax.plot(fit.Time, fit_od, ls, lw=1.8, color=color, label=_label(amp, culture))
                plateau_rows.append({"Isolate": iso, "CultureType": culture, "Amp": amp,
                                      "plateau_OD": round(float(np.max(fit_od)), 3)})
        ax.axhline(0, color="gray", lw=0.5)
        ax.set_title(iso)
        ax.set_xlabel("Time (h)")
    axes[0].set_ylabel("OD600 (blank-subtracted)")
    axes[-1].legend(fontsize=7, loc="upper left", ncol=1)
    fig.suptitle("Experiment 5 \u2014 raw OD, individual vs co-culture across ampicillin concentrations, AMiGA GP fit overlay", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    outpath = os.path.join(FIGDIR, "exp5_raw_od.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")
    return pd.DataFrame(plateau_rows)


def fig_ln_od(observed, gp):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharex=True, sharey=True)
    for ax, iso in zip(axes, ISOLATE_ORDER):
        for amp in AMP_ORDER:
            for culture in CULTURE_ORDER:
                obs = observed[(observed.Isolate == iso) & (observed.CultureType == culture) &
                               (observed.Amp == amp)].sort_values("Time")
                fit = gp[(gp.Isolate == iso) & (gp.CultureType == culture) & (gp.Amp == amp)].sort_values("Time")
                if obs.empty or fit.empty:
                    continue
                od0 = estimate_od0(obs.Time.values, obs.OD_mean.values, fit.Time.values, fit.mu.values)
                ln_obs = np.log(np.clip(obs.OD_mean.values, 1e-6, None) / od0)
                color = AMP_COLOR[amp]
                ls = CULTURE_LINESTYLE[culture]
                ax.plot(obs.Time, ln_obs, "o", ms=2, color=color, alpha=0.4)
                ax.plot(fit.Time, fit.mu, ls, lw=1.8, color=color, label=_label(amp, culture))
        ax.axhline(0, color="gray", lw=0.5)
        ax.set_title(iso)
        ax.set_xlabel("Time (h)")
    axes[0].set_ylabel("ln(OD / OD0)")
    axes[-1].legend(fontsize=7, loc="upper left", ncol=1)
    fig.suptitle("Experiment 5 \u2014 ln(OD/OD0), individual vs co-culture across ampicillin concentrations", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    outpath = os.path.join(FIGDIR, "exp5_ln_od.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")


def fig_growth_rate(gp):
    fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharex=True, sharey=True)
    all_phases = []

    for ax, iso in zip(axes, ISOLATE_ORDER):
        for amp in AMP_ORDER:
            for culture in CULTURE_ORDER:
                sub = gp[(gp.Isolate == iso) & (gp.CultureType == culture) & (gp.Amp == amp)].sort_values("Time")
                if sub.empty:
                    continue
                t, mu1 = sub.Time.values, sub.mu1.values
                phases = detect_phases(t, mu1)
                for k, ph in enumerate(phases, start=1):
                    ph2 = dict(ph)
                    ph2["Isolate"] = iso
                    ph2["CultureType"] = culture
                    ph2["Amp"] = amp
                    ph2["Phase"] = k
                    all_phases.append(ph2)

                color = AMP_COLOR[amp]
                ls = CULTURE_LINESTYLE[culture]
                ax.plot(t, mu1, ls, lw=1.8, color=color, label=_label(amp, culture))
                for ph in phases:
                    ax.plot(ph["t_peak"], ph["mu_peak"], "o", ms=6, color="black", zorder=5)
        ax.axhline(0, color="gray", lw=0.5)
        ax.set_title(iso)
        ax.set_xlabel("Time (h)")
    axes[0].set_ylabel("d(ln OD)/dt (h\u207b\u00b9)")
    axes[-1].legend(fontsize=7, loc="upper right", ncol=1)
    fig.suptitle("Experiment 5 \u2014 specific growth rate, individual vs co-culture across ampicillin concentrations, detected phases marked", fontsize=11)
    fig.tight_layout(rect=[0, 0, 1, 0.93])
    outpath = os.path.join(FIGDIR, "exp5_growth_rate.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"Saved {outpath}")

    return pd.DataFrame(all_phases)[["Isolate", "CultureType", "Amp", "Phase", "t_start", "t_end", "t_peak", "mu_peak"]]


def main():
    os.makedirs(FIGDIR, exist_ok=True)

    observed = load_observed()
    gp = pd.read_csv(os.path.join(WD, "derived", "Exp5_gp_data.txt"), sep="\t")

    plateau = fig_raw_od(observed, gp)
    fig_ln_od(observed, gp)
    params = fig_growth_rate(gp)

    outcsv = os.path.join(FIGDIR, "exp5_phase_parameters.csv")
    params.round(4).to_csv(outcsv, index=False)
    print(f"Saved {outcsv}")
    print(params.round(3).to_string(index=False))

    plateau = plateau.sort_values(["Isolate", "CultureType", "Amp"])
    plateau_csv = os.path.join(FIGDIR, "exp5_plateau_od.csv")
    plateau.to_csv(plateau_csv, index=False)
    print(f"Saved {plateau_csv}")
    print(plateau.to_string(index=False))

    wide = plateau.pivot_table(index=["Isolate", "CultureType"], columns="Amp", values="plateau_OD")
    print("\nPlateau OD (wide):")
    print(wide.to_string())


if __name__ == "__main__":
    main()
