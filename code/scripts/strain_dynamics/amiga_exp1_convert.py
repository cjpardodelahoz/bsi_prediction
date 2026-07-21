"""
amiga_exp1_convert.py — Convert Experiment 1 (Growth_curve_efaecium_20260614.xlsx,
BHI monoculture growth of 8 patient-1179 isolates) into AMiGA input format.

Blank subtraction: mean of the four column-10 wells (C10-F10) per time point,
matching the original custom-pipeline definition of "blank-subtracted OD".

Outputs (AMiGA project directory: analyses/strain_dynamics/amiga/exp1/):
  data/Exp1.txt      -- tab-delimited, wells x time, blank-subtracted OD
  mapping/Exp1.txt   -- tab-delimited well -> Isolate/ST metadata
"""
import sys, os
import pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
_CUSTOM = os.path.join(_HERE, "..", "..", "..", "software", "custom")
sys.path.insert(0, _CUSTOM)

from biphasic_boundary import read_plate_data   # noqa: E402
from amiga_io import write_amiga_plate, blank_mean   # noqa: E402

XLSX = "data/lab_raw/growth/Growth_curve_efaecium_20260614.xlsx"
OUTDIR = "analyses/strain_dynamics/amiga/exp1"
PLATE_ID = "Exp1"

ISOLATES = {
    "CP18": (2, "ST18"),  "CP19": (3, "ST18"),  "CP20": (4, "ST18"),
    "CP21": (5, "ST18"),  "CP23": (6, "ST18"),
    "CP30": (7, "ST736"), "CP31": (8, "ST736"),
    "CP1":  (9, "ST17"),
}
ROWS = ["C", "D", "E", "F"]
BLANK_COL = 10


def main():
    df = read_plate_data(XLSX)
    tc = next(c for c in df.columns if "time" in str(c).lower())
    tsec = pd.to_numeric(df[tc], errors="coerce")
    valid = tsec.notna()
    df, tsec = df.loc[valid].reset_index(drop=True), tsec.loc[valid].reset_index(drop=True)

    blank = blank_mean(df, [f"{r}{BLANK_COL}" for r in ROWS])

    # AMiGA requires Well IDs of the form "<single uppercase letter><digits>"
    # (amiga/libs/read.py:isWellId); the real grouping metadata (Isolate, ST)
    # lives in the mapping file, so a simple sequential "A<n>" scheme is used
    # for all wells regardless of experimental layout.
    well_series, mapping_rows = {}, {}
    n = 0
    for isolate, (col, st) in ISOLATES.items():
        for r in ROWS:
            well = f"{r}{col}"
            if well not in df.columns:
                continue
            od = pd.to_numeric(df[well], errors="coerce") - blank
            n += 1
            wid = f"A{n}"
            well_series[wid] = od.values
            mapping_rows[wid] = {"Isolate": isolate, "ST": st}

    write_amiga_plate(OUTDIR, PLATE_ID, tsec.values, well_series, mapping_rows)


if __name__ == "__main__":
    main()
