"""
amiga_exp5_convert.py — Convert Experiment 5 (Growth_curve_efaecium_480_20260704.xlsx,
Cerillo Duet CP18 vs CP30 individual/co-culture, crossed with ampicillin
concentration) into AMiGA input format.

Reuses software/custom/cerillo_duet.py for the Cerillo->96-well coordinate
mapping and tidy data extraction (see amiga_exp3_convert.py for the simpler,
no-ampicillin version of this same plate format).

Plate layout (Cerillo rows A-F, columns 1-6):
  Row A: CP18 individual
  Row B: BHI blank
  Row C: BHI blank
  Row D: CP30 individual
  Row E: CP18 co-culture
  Row F: CP30 co-culture

Ampicillin concentration is set by Cerillo column, independent of row:
  Columns 1-2: 0 ug/mL (no ampicillin)
  Columns 3-4: 64 ug/mL
  Columns 5-6: 128 ug/mL

Well exclusions (raw-OD QC, see /tmp/exp5_qc_plots.py):
  - Blank wells B1, C1, C4 excluded from blank-mean calculation: C1 shows clear
    contamination (rises to OD ~0.75 by 24h); B1 and C4 show anomalous late-run
    noise/drift relative to the other 9 blank wells.
  - Well E1 (CP18 co-culture, 0 ug/mL) excluded entirely: shows a highly
    erratic/noisy trace for the first ~2.5h (likely a transient reader/bubble
    artifact) before settling into an otherwise-normal trajectory; excluded out
    of caution since the early time points are unreliable.

Outputs (AMiGA project directory: analyses/strain_dynamics/amiga/exp5/):
  data/Exp5.txt      -- tab-delimited, wells x time, blank-subtracted OD
  mapping/Exp5.txt   -- tab-delimited well -> Isolate/CultureType/Amp metadata
"""
import sys, os
import numpy as np

_HERE = os.path.dirname(os.path.abspath(__file__))
_CUSTOM = os.path.join(_HERE, "..", "..", "..", "software", "custom")
sys.path.insert(0, _CUSTOM)

from cerillo_duet import build_layout, extract_cerillo_data   # noqa: E402
from amiga_io import write_amiga_plate   # noqa: E402

XLSX = "data/lab_raw/growth/Growth_curve_efaecium_480_20260704.xlsx"
OUTDIR = "analyses/strain_dynamics/amiga/exp5"
PLATE_ID = "Exp5"

LAYOUT = build_layout(
    {"A": "CP18_individual",
     "B": "blank_BHI",
     "C": "blank_BHI",
     "D": "CP30_individual",
     "E": "CP18_coculture",
     "F": "CP30_coculture"},
    cols=[1, 2, 3, 4, 5, 6],
)

# Cerillo column -> ampicillin concentration (ug/mL)
COL_AMP = {1: 0, 2: 0, 3: 64, 4: 64, 5: 128, 6: 128}

# content -> (Isolate, CultureType)
CONDITIONS = {
    "CP18_individual": ("CP18", "individual"),
    "CP18_coculture":  ("CP18", "coculture"),
    "CP30_individual": ("CP30", "individual"),
    "CP30_coculture":  ("CP30", "coculture"),
}
BLANK_CONTENT = "blank_BHI"

# Wells excluded on QC grounds (see docstring above)
EXCLUDE_BLANK_WELLS = {"B1", "C1", "C4"}
EXCLUDE_ANALYSIS_WELLS = {"E1"}


def main():
    df = extract_cerillo_data(XLSX, LAYOUT, used_cols=[1, 2, 3, 4, 5, 6])

    blank_df = df[(df.content == BLANK_CONTENT) & (~df.cerillo_well.isin(EXCLUDE_BLANK_WELLS))]
    blank_mean = blank_df.groupby("time_h")["OD600"].mean()
    df = df.merge(blank_mean.rename("blank"), on="time_h", how="left")
    df["OD_corr"] = df["OD600"] - df["blank"]

    time_h = np.sort(df.time_h.unique())

    well_series, mapping_rows = {}, {}
    n = 0
    for content, (isolate, culture) in CONDITIONS.items():
        sub_content = df[df.content == content]
        for well in sorted(sub_content.cerillo_well.unique()):
            if well in EXCLUDE_ANALYSIS_WELLS:
                continue
            sub = sub_content[sub_content.cerillo_well == well]
            col = int(sub.cerillo_col.iloc[0])
            amp = COL_AMP[col]
            series = sub.set_index("time_h")["OD_corr"].reindex(time_h)
            n += 1
            wid = f"A{n}"
            well_series[wid] = series.values
            mapping_rows[wid] = {"Isolate": isolate, "CultureType": culture, "Amp": amp}

    write_amiga_plate(OUTDIR, PLATE_ID, time_h * 3600.0, well_series, mapping_rows)


if __name__ == "__main__":
    main()
