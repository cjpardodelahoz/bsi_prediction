"""
amiga_exp2_convert.py — Convert Experiment 2 (Growth_curve_efaecium_20260618.xlsx,
ampicillin dose-response across CP18/CP30/CP1) into AMiGA input format.

Layout: each isolate occupies two biological-replicate rows; columns 2-10 are a
2-fold ampicillin dilution series (256 -> 0 ug/mL ctrl); column 11 is the blank
(BHI only, all rows). Blank subtraction uses the mean of all column-11 wells
(matching the original custom-pipeline convention in mu_ampicillin_comparison.py).

Outputs (AMiGA project directory: analyses/strain_dynamics/amiga/exp2/):
  data/Exp2.txt      -- tab-delimited, wells x time, blank-subtracted OD
  mapping/Exp2.txt   -- tab-delimited well -> Isolate/ST/Amp metadata
"""
import sys, os
import pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
_CUSTOM = os.path.join(_HERE, "..", "..", "..", "software", "custom")
sys.path.insert(0, _CUSTOM)

from biphasic_boundary import read_plate_data   # noqa: E402
from amiga_io import write_amiga_plate, blank_mean   # noqa: E402

XLSX = "data/lab_raw/growth/Growth_curve_efaecium_20260618.xlsx"
OUTDIR = "analyses/strain_dynamics/amiga/exp2"
PLATE_ID = "Exp2"

# isolate -> (row1, row2, ST)
ISOLATES = {
    "CP18": ("B", "E", "ST18"),
    "CP30": ("C", "F", "ST736"),
    "CP1":  ("D", "G", "ST17"),
}
# column -> ampicillin concentration (ug/mL); 10 = ctrl (0 ug/mL)
COLS = {2: 256, 3: 128, 4: 64, 5: 32, 6: 16, 7: 8, 8: 4, 9: 2, 10: 0}
BLANK_COL = 11


def main():
    df = read_plate_data(XLSX)
    tc = next(c for c in df.columns if "time" in str(c).lower())
    tsec = pd.to_numeric(df[tc], errors="coerce")
    valid = tsec.notna()
    df, tsec = df.loc[valid].reset_index(drop=True), tsec.loc[valid].reset_index(drop=True)

    all_rows = [r for (r1, r2, _st) in ISOLATES.values() for r in (r1, r2)]
    blank = blank_mean(df, [f"{r}{BLANK_COL}" for r in all_rows])

    well_series, mapping_rows = {}, {}
    n = 0
    for isolate, (r1, r2, st) in ISOLATES.items():
        for r in (r1, r2):
            for col, amp in COLS.items():
                well = f"{r}{col}"
                if well not in df.columns:
                    continue
                od = pd.to_numeric(df[well], errors="coerce") - blank
                n += 1
                wid = f"A{n}"
                well_series[wid] = od.values
                mapping_rows[wid] = {"Isolate": isolate, "ST": st, "Amp": amp}

    write_amiga_plate(OUTDIR, PLATE_ID, tsec.values, well_series, mapping_rows)


if __name__ == "__main__":
    main()
