"""
amiga_io.py — Shared helpers for converting Tecan Spark plate-reader exports
into AMiGA's tab-delimited data/mapping file format.

Used by all `code/scripts/strain_dynamics/amiga_exp*.py` conversion scripts.

IMPORTANT: AMiGA's own parser (amiga/libs/read.py:isWellId) requires well
IDs of the form "<single uppercase letter><digits>" (e.g. "A1", "A147").
Anything else (multi-letter prefixes, underscores) is silently mis-parsed
and later crashes with a KeyError in trim.py. Real grouping/metadata
(Isolate, ST, concentration, condition, etc.) belongs in mapping_rows, NOT
in the well ID — callers should use a simple sequential scheme such as
"A1", "A2", ..., "A<n>" for well_series/mapping_rows keys, regardless of
the original plate layout.
"""
import os
import numpy as np
import pandas as pd


def write_amiga_plate(outdir, plate_id, time_sec, well_series, mapping_rows):
    """
    Write one AMiGA plate's data + mapping files.

    Parameters
    ----------
    outdir : str
        AMiGA project directory (must contain/receive data/ and mapping/ subfolders).
    plate_id : str
        Plate identifier; files are written as data/<plate_id>.txt and
        mapping/<plate_id>.txt.
    time_sec : 1-D array-like
        Time points in seconds (shared across all wells).
    well_series : dict
        well_id -> 1-D array-like of OD values (same length as time_sec).
    mapping_rows : dict
        well_id -> dict of metadata columns (e.g. {"Isolate": "CP18", "ST": "ST18"}).
        All wells should share the same set of metadata keys.

    Returns
    -------
    dict with n_wells, n_timepoints, interval_s, duration_h (for a quick sanity print).
    """
    os.makedirs(os.path.join(outdir, "data"), exist_ok=True)
    os.makedirs(os.path.join(outdir, "mapping"), exist_ok=True)

    time_sec = np.asarray(time_sec, dtype=float)
    well_ids = list(well_series.keys())

    data = pd.DataFrame([np.asarray(well_series[w], dtype=float) for w in well_ids],
                        index=well_ids)
    data.columns = [f"{t:.0f}" for t in time_sec]
    data.index.name = "Well"
    data.to_csv(os.path.join(outdir, "data", f"{plate_id}.txt"), sep="\t")

    meta_cols = sorted({k for w in well_ids for k in mapping_rows[w].keys()})
    mapping = pd.DataFrame(
        [[plate_id] + [mapping_rows[w].get(c) for c in meta_cols] for w in well_ids],
        index=well_ids, columns=["Plate_ID"] + meta_cols,
    )
    mapping.index.name = "Well"
    mapping.to_csv(os.path.join(outdir, "mapping", f"{plate_id}.txt"), sep="\t")

    interval = float(np.median(np.diff(time_sec)))
    info = dict(n_wells=len(well_ids), n_timepoints=len(time_sec),
                interval_s=interval, duration_h=time_sec[-1] / 3600.0)
    print(f"Wrote {plate_id}: {info['n_wells']} wells, {info['n_timepoints']} time points, "
          f"interval = {info['interval_s']:.1f} s, duration = {info['duration_h']:.2f} h")
    return info


def blank_mean(df, blank_wells):
    """Per-timepoint mean of the given blank well columns (present-in-df subset only)."""
    cols = [w for w in blank_wells if w in df.columns]
    return df[cols].apply(pd.to_numeric, errors="coerce").mean(axis=1)
