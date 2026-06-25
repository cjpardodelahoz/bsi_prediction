"""
Compute logistic growth parameters for all three strains at each ampicillin
concentration in Experiment 2 (Growth_curve_efaecium_20260618.xlsx).
Outputs a CSV to analyses/strain_dynamics/growth_curves/
"""
import sys, numpy as np, pandas as pd
from scipy.optimize import curve_fit
sys.path.insert(0, "software/custom")
from biphasic_boundary import read_plate_data

XLSX   = "data/lab_raw/growth/Growth_curve_efaecium_20260618.xlsx"
OUTCSV = "analyses/strain_dynamics/growth_curves/Growth_curve_efaecium_20260618_dose_response_parameters.csv"

STRAINS = {
    "CP18 (ST18)":  {"B": "B", "E": "E"},
    "CP30 (ST736)": {"B": "C", "E": "F"},
    "CP1 (ST17)":   {"B": "D", "E": "G"},
}
CONCS = [("256",2),("128",3),("64",4),("32",5),("16",6),("8",7),("4",8),("2",9),("0 (ctrl)",10)]

df   = read_plate_data(XLSX)
tc   = next(c for c in df.columns if "time" in str(c).lower())
tarr = (pd.to_numeric(df[tc], errors="coerce") / 3600).values.astype(float)
wcols = [c for c in df.columns if isinstance(c, str) and len(c)>=2
         and c[0].isalpha() and any(ch.isdigit() for ch in c)]
dw = df[wcols].apply(pd.to_numeric, errors="coerce")
bp = [w for w in dw.columns if w.endswith("11")]
if bp:
    dw = dw.subtract(dw[bp].mean(axis=1), axis=0)

valid_t = np.isfinite(tarr)

def logistic4(t, K, r, lag, y0):
    return K / (1 + ((K - y0) / y0) * np.exp(-r * (t - lag)))

rows = []
for strain, rowmap in STRAINS.items():
    for conc_label, col in CONCS:
        wells = [f"{rowmap['B']}{col}", f"{rowmap['E']}{col}"]
        wok   = [w for w in wells if w in dw.columns]
        od    = dw[wok].astype(float).mean(axis=1).values
        valid = valid_t & np.isfinite(od)
        tv, ov = tarr[valid], od[valid]
        max_od = float(np.max(ov))

        try:
            K0 = ov.max(); r0 = 1.0; lag0 = 0.5; y00 = max(float(ov[0]), 0.005)
            popt, _ = curve_fit(logistic4, tv, ov, p0=[K0, r0, lag0, y00],
                                bounds=([0.001,0.001,0,0.0001],[2,10,5,1.0]),
                                maxfev=8000)
            K_fit, r_fit, lag_fit, y0_fit = popt
            mu_max = round(r_fit * (1 - y0_fit / K_fit), 3)
            r_out  = round(r_fit, 3)
            K_out  = round(K_fit, 3)
        except Exception:
            mu_max = r_out = K_out = float("nan")

        rows.append({
            "Isolate":       strain,
            "Ampicillin (µg/mL)": conc_label,
            "r (h⁻¹)":      r_out,
            "µ_max (h⁻¹)":  mu_max,
            "Max OD600":     round(max_od, 3),
        })

result = pd.DataFrame(rows)
result.to_csv(OUTCSV, index=False)
print(result.to_string(index=False))
