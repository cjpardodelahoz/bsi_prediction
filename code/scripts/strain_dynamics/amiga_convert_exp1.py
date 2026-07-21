"""
Convert Experiment 1 (Growth_curve_efaecium_20260614.xlsx) into AMiGA's expected
input format, for a head-to-head comparison against the project's own
loglinear/piecewise pipeline (exp1_params.py).

Preprocessing mirrors exp1_params.py exactly: blank-subtract each isolate well
using the mean of the four column-10 blank wells (C10-F10) at each time point.
Blank wells are then dropped (not passed to AMiGA) so that both pipelines
operate on the same blank-corrected OD values -- isolating the comparison to
the *fitting method* (GP regression vs. log-linear/piecewise) rather than
differences in blank handling.

Outputs (AMiGA working directory: analyses/strain_dynamics/amiga_test/):
  data/Exp1.txt      -- tab-delimited, wells x time, blank-subtracted OD
  mapping/Exp1.txt   -- tab-delimited well -> Isolate/ST metadata
"""
import sys, os
import numpy as np
import pandas as pd

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)),
                                "..", "..", "..", "software", "custom"))
from biphasic_boundary import read_plate_data

XLSX = "data/lab_raw/growth/Growth_curve_efaecium_20260614.xlsx"
OUTDIR = "analyses/strain_dynamics/amiga_test"

ISOLATES = {
    "CP18": (2, "ST18"),
    "CP19": (3, "ST18"),
    "CP20": (4, "ST18"),
    "CP21": (5, "ST18"),
    "CP23": (6, "ST18"),
    "CP30": (7, "ST736"),
    "CP31": (8, "ST736"),
    "CP1":  (9, "ST17"),
}
ROWS = ["C", "D", "E", "F"]
BLANK_COL = 10


def main():
    df = read_plate_data(XLSX)
    tc = next(c for c in df.columns if "time" in str(c).lower())
    tsec = pd.to_numeric(df[tc], errors="coerce")
    valid_t = tsec.notna()
    df = df.loc[valid_t].reset_index(drop=True)
    tsec = tsec.loc[valid_t].reset_index(drop=True)

    blank_wells = [f"{r}{BLANK_COL}" for r in ROWS if f"{r}{BLANK_COL}" in df.columns]
    blank_mean = df[blank_wells].apply(pd.to_numeric, errors="coerce").mean(axis=1)

    rows_out = []
    well_ids = []
    for isolate, (col, st) in ISOLATES.items():
        for i, r in enumerate(ROWS, start=1):
            well = f"{r}{col}"
            if well not in df.columns:
                continue
            od = pd.to_numeric(df[well], errors="coerce") - blank_mean
            amiga_well_id = f"{chr(ord('A') + list(ISOLATES).index(isolate))}{i}"
            well_ids.append((amiga_well_id, isolate, st))
            rows_out.append(od.values)

    data = pd.DataFrame(rows_out, index=[w[0] for w in well_ids])
    # AMiGA ignores the header row of time points but expects one to be present.
    data.columns = [f"{t:.0f}" for t in tsec.values]
    data.index.name = "Well"

    os.makedirs(os.path.join(OUTDIR, "data"), exist_ok=True)
    os.makedirs(os.path.join(OUTDIR, "mapping"), exist_ok=True)
    data.to_csv(os.path.join(OUTDIR, "data", "Exp1.txt"), sep="\t")

    mapping = pd.DataFrame(
        [(w, "Exp1", isolate, st) for w, isolate, st in well_ids],
        columns=["Well", "Plate_ID", "Isolate", "ST"],
    ).set_index("Well")
    mapping.to_csv(os.path.join(OUTDIR, "mapping", "Exp1.txt"), sep="\t")

    interval = np.median(np.diff(tsec.values))
    print(f"Wrote {len(well_ids)} wells, {data.shape[1]} time points, "
          f"interval = {interval:.1f} s, duration = {tsec.values[-1]/3600:.2f} h")
    print(mapping.reset_index().to_string(index=False))


if __name__ == "__main__":
    main()
