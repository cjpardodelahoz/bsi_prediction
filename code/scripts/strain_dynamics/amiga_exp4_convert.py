"""
amiga_exp4_convert.py — Convert Experiment 4 (Growth_curve_efaecium_480_20260628.xlsx,
patient 1044 isolates, BHI monoculture) into AMiGA input format.

Blank subtraction: mean of row-F wells (cols 3-11; F2 excluded as an outlier
artifact -- elevated OD at t=0), matching exp4_patient1044.py's convention.

Outputs (AMiGA project directory: analyses/strain_dynamics/amiga/exp4/):
  data/Exp4.txt      -- tab-delimited, wells x time, blank-subtracted OD
  mapping/Exp4.txt   -- tab-delimited well -> Isolate/Species/ST metadata
"""
import sys, os
import pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
_CUSTOM = os.path.join(_HERE, "..", "..", "..", "software", "custom")
sys.path.insert(0, _CUSTOM)

from biphasic_boundary import read_plate_data   # noqa: E402
from amiga_io import write_amiga_plate, blank_mean   # noqa: E402

XLSX = "data/lab_raw/growth/Growth_curve_efaecium_480_20260628.xlsx"
OUTDIR = "analyses/strain_dynamics/amiga/exp4"
PLATE_ID = "Exp4"

# isolate -> (col, species, ST)
ISOLATES = {
    "CP2":   (2,  "not E. faecium", "-"),
    "CP4":   (3,  "E. faecium",     "novel ST"),
    "CP6":   (4,  "not E. faecium", "-"),
    "CP8":   (5,  "E. faecium",     "novel ST"),
    "CP10":  (6,  "E. faecium",     "ST789"),
    "CP12":  (7,  "E. faecium",     "ST789"),
    "CP14s": (8,  "E. faecium",     "ST789"),
    "CP16s": (9,  "E. faecium",     "ST789"),
    "CP14b": (10, "E. faecium",     "ST789"),
    "CP16b": (11, "E. faecium",     "ST789"),
}
ROWS = ["B", "C", "D", "E"]
BLANK_ROW = "F"
BLANK_COLS = list(range(3, 12))  # F2 excluded


def main():
    df = read_plate_data(XLSX)
    tc = next(c for c in df.columns if "time" in str(c).lower())
    tsec = pd.to_numeric(df[tc], errors="coerce")
    valid = tsec.notna()
    df, tsec = df.loc[valid].reset_index(drop=True), tsec.loc[valid].reset_index(drop=True)

    blank = blank_mean(df, [f"{BLANK_ROW}{c}" for c in BLANK_COLS])

    well_series, mapping_rows = {}, {}
    n = 0
    for isolate, (col, species, st) in ISOLATES.items():
        for r in ROWS:
            well = f"{r}{col}"
            if well not in df.columns:
                continue
            od = pd.to_numeric(df[well], errors="coerce") - blank
            n += 1
            wid = f"A{n}"
            well_series[wid] = od.values
            mapping_rows[wid] = {"Isolate": isolate, "Species": species, "ST": st}

    write_amiga_plate(OUTDIR, PLATE_ID, tsec.values, well_series, mapping_rows)


if __name__ == "__main__":
    main()
