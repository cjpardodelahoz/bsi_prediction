"""
amiga_exp3_convert.py — Convert Experiment 3 (Growth_curve_efaecium_20260624.xlsx,
Cerillo Duet CP18 vs CP30 co-culture) into AMiGA input format.

Reuses software/custom/cerillo_duet.py for the Cerillo->96-well coordinate
mapping and tidy data extraction. Blank subtraction uses the mean of clean
'blank_BHI' wells only (contamination wells CP18_contamination/CP30_contamination
are excluded from the blank calculation, matching exp3_coculture.py).

Only the 4 analysis conditions (CP18_individual, CP18_coculture,
CP30_individual, CP30_coculture) are written as AMiGA wells; blank and
contamination wells are used only for blank subtraction and then dropped.

Outputs (AMiGA project directory: analyses/strain_dynamics/amiga/exp3/):
  data/Exp3.txt      -- tab-delimited, wells x time, blank-subtracted OD
  mapping/Exp3.txt   -- tab-delimited well -> Isolate/CultureType metadata
"""
import sys, os
import numpy as np
import pandas as pd

_HERE = os.path.dirname(os.path.abspath(__file__))
_CUSTOM = os.path.join(_HERE, "..", "..", "..", "software", "custom")
sys.path.insert(0, _CUSTOM)

from cerillo_duet import build_layout, extract_cerillo_data   # noqa: E402
from amiga_io import write_amiga_plate   # noqa: E402

XLSX = "data/lab_raw/growth/Growth_curve_efaecium_20260624.xlsx"
OUTDIR = "analyses/strain_dynamics/amiga/exp3"
PLATE_ID = "Exp3"

LAYOUT = build_layout(
    {"A": "CP18_individual",
     "B": {1: "blank_BHI", 2: "blank_BHI", 3: "CP18_contamination"},
     "C": {1: "blank_BHI", 2: "blank_BHI", 3: "CP30_contamination"},
     "D": "CP30_individual",
     "E": "CP18_coculture",
     "F": "CP30_coculture"},
    cols=[1, 2, 3],
)

# content -> (Isolate, CultureType)
CONDITIONS = {
    "CP18_individual": ("CP18", "individual"),
    "CP18_coculture":  ("CP18", "coculture"),
    "CP30_individual": ("CP30", "individual"),
    "CP30_coculture":  ("CP30", "coculture"),
}
BLANK_CONTENTS = {"blank_BHI"}


def main():
    df = extract_cerillo_data(XLSX, LAYOUT, used_cols=[1, 2, 3])

    blank_mean = df[df.content.isin(BLANK_CONTENTS)].groupby("time_h")["OD600"].mean()
    df = df.merge(blank_mean.rename("blank"), on="time_h", how="left")
    df["OD_corr"] = df["OD600"] - df["blank"]

    time_h = np.sort(df.time_h.unique())
    time_sec = time_h * 3600.0

    well_series, mapping_rows = {}, {}
    n = 0
    for content, (isolate, culture) in CONDITIONS.items():
        sub_content = df[df.content == content]
        for well in sub_content.cerillo_well.unique():
            sub = sub_content[sub_content.cerillo_well == well].set_index("time_h")["OD_corr"]
            sub = sub.reindex(time_h)
            n += 1
            wid = f"A{n}"
            well_series[wid] = sub.values
            mapping_rows[wid] = {"Isolate": isolate, "CultureType": culture}

    write_amiga_plate(OUTDIR, PLATE_ID, time_sec, well_series, mapping_rows)


if __name__ == "__main__":
    main()
