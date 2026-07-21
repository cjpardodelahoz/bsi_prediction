"""
Demonstrate that AMiGA's own GP-fitted derivative (mu1, from --save-gp-data
with --pool-by) can be fed into the project's existing peak/valley detection
algorithm (same logic as software/custom/biphasic_boundary.py) to independently
recover phase boundaries -- without relying on AMiGA's built-in diauxie
classifier at all.

Reads:
  analyses/strain_dynamics/amiga_test/derived/Exp1_pooled_gp_data.txt

Outputs:
  analyses/strain_dynamics/amiga_test/cp30_cp31_boundary_from_amiga_curve.png
"""
import os
import numpy as np
import pandas as pd
from scipy.signal import find_peaks
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

WD = "analyses/strain_dynamics/amiga_test"

# Custom-pipeline reference values (software/custom/biphasic_boundary.py output,
# analyses/strain_dynamics/growth_curves/Growth_curve_efaecium_20260614_ST736_biphasic_parameters.csv)
CUSTOM = {
    "CP30": {"t_break": 5.83, "mu_peak1": 0.6641, "mu_peak2": 0.1222, "t_peak2": 8.67},
    "CP31": {"t_break": 5.83, "mu_peak1": 0.7009, "mu_peak2": 0.1466, "t_peak2": 8.67},
}


def detect_on_amiga_curve(sub, prominence=0.05, distance=5):
    sub = sub.sort_values("Time")
    t, mu = sub.Time.values, sub.mu1.values
    peaks, _ = find_peaks(mu, prominence=prominence, distance=distance)
    if len(peaks) < 2:
        return None, t, mu
    p1, p2 = peaks[0], peaks[1]
    valley_idx = p1 + np.argmin(mu[p1:p2 + 1])
    return dict(t_peak1=t[p1], mu_peak1=mu[p1],
                t_break=t[valley_idx],
                t_peak2=t[p2], mu_peak2=mu[p2]), t, mu


def main():
    gp = pd.read_csv(os.path.join(WD, "derived", "Exp1_pooled_gp_data.txt"), sep="\t")

    fig, axes = plt.subplots(1, 2, figsize=(11, 4.5), sharey=True)
    print(f"{'Isolate':8}{'source':10}{'t_break':>10}{'mu_peak1':>10}{'mu_peak2':>10}{'t_peak2':>10}")

    for ax, iso in zip(axes, ["CP30", "CP31"]):
        sub = gp[gp.Isolate == iso]
        res, t, mu = detect_on_amiga_curve(sub)
        c = CUSTOM[iso]

        print(f"{iso:8}{'custom':10}{c['t_break']:>10.2f}{c['mu_peak1']:>10.3f}"
              f"{c['mu_peak2']:>10.3f}{c['t_peak2']:>10.2f}")
        print(f"{iso:8}{'AMiGA':10}{res['t_break']:>10.2f}{res['mu_peak1']:>10.3f}"
              f"{res['mu_peak2']:>10.3f}{res['t_peak2']:>10.2f}")

        ax.plot(t, mu, "-", color="#C44E52", lw=1.8, label="AMiGA pooled GP derivative (mu1)")
        ax.axvline(c["t_break"], color="black", ls="--", lw=1.4,
                   label=f"Custom pipeline t_break={c['t_break']}h")
        ax.axvline(res["t_break"], color="#2166ac", ls=":", lw=1.8,
                   label=f"Boundary detected on AMiGA curve, t_break={res['t_break']:.2f}h")
        ax.plot([res["t_peak1"], res["t_peak2"]], [res["mu_peak1"], res["mu_peak2"]],
                "o", color="#2166ac", ms=7, zorder=5)
        ax.axhline(0, color="gray", lw=0.5)
        ax.set_title(f"{iso} (ST736)")
        ax.set_xlabel("Time (h)")
        ax.legend(fontsize=7, loc="upper right")

    axes[0].set_ylabel("d(ln OD)/dt (h\u207b\u00b9)")
    fig.suptitle("Phase boundaries independently re-derived from AMiGA's fitted curve\n"
                 "using the project's own peak/valley detection algorithm (ignoring AMiGA's diauxie flag)",
                 fontsize=10)
    fig.tight_layout(rect=[0, 0, 1, 0.90])
    outpath = os.path.join(WD, "cp30_cp31_boundary_from_amiga_curve.png")
    fig.savefig(outpath, dpi=150, bbox_inches="tight")
    plt.close(fig)
    print(f"\nSaved {outpath}")


if __name__ == "__main__":
    main()
