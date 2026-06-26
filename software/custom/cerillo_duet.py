"""
cerillo_duet.py — Cerillo Duet co-culture plate coordinate mapping.

The Cerillo Duet plate has the same physical footprint as a standard SBS 96-well
plate but uses a 6×6 grid (rows A–F, columns 1–6) instead of 8×12.
Adjacent row pairs (A+B, C+D, E+F) share a membrane, making each "duet" a
two-chamber unit for co-culture or matched monoculture+blank setups.

TECAN Spark / 96-well scan artifact
------------------------------------
When the TECAN is configured for a standard 96-well plate and placed over a Cerillo
Duet plate, the 9mm scan grid does not align with the Cerillo wells. The result:

  Row axis (9mm 96-well pitch vs 12.6mm Cerillo pitch):
    96-well rows C and F fall on the solid plastic rim between Cerillo row groups
    → these rows read as NaN (instrument detects out-of-range / no liquid).
    Valid 96-well rows that DO hit Cerillo well centers: A, B, D, E, G, H.

  Column axis (9mm 96-well pitch vs ~19.8mm Cerillo pitch):
    Even 96-well columns (2, 4, 6, 8, 10, 12) fall on the plastic wall between
    Cerillo wells → these columns read as aberrantly high OD (~3.5–4.0).
    Odd 96-well columns (1, 3, 5, 7, 9, 11) fall at or near Cerillo well centers.
    If only the left three Cerillo columns are filled, 96-well columns 7, 9, 11
    read as air/empty (~0.05 OD flat).

Fixed coordinate map (derived from SBS plate geometry):
    Cerillo row  A → 96-well row A  (exact, 11.24mm from top)
    Cerillo row  B → 96-well row B  (3.6mm offset)
    Cerillo row  C → 96-well row D  (1.8mm offset; 96-well C is a wall gap)
    Cerillo row  D → 96-well row E  (1.8mm offset; 96-well F is a wall gap)
    Cerillo row  E → 96-well row G  (3.6mm offset)
    Cerillo row  F → 96-well row H  (exact, 74.24mm from top)

    Cerillo col  1 → 96-well col  1  (exact, 14.38mm from left)
    Cerillo col  2 → 96-well col  3  (1.8mm offset)
    Cerillo col  3 → 96-well col  5  (3.6mm offset)
    Cerillo col  4 → 96-well col  7  (3.6mm offset)
    Cerillo col  5 → 96-well col  9  (1.8mm offset)
    Cerillo col  6 → 96-well col 11  (exact, 104.38mm from left)

Usage example
-------------
    from cerillo_duet import build_layout, extract_cerillo_data

    layout = build_layout(
        {'A': 'CP18_individual',
         'B': {1: 'blank_BHI', 2: 'blank_BHI', 3: 'CP18_contamination'},
         'C': {1: 'blank_BHI', 2: 'blank_BHI', 3: 'CP30_contamination'},
         'D': 'CP30_individual',
         'E': 'CP18_coculture',
         'F': 'CP30_coculture'},
        cols=[1, 2, 3]
    )

    df = extract_cerillo_data(
        'data/lab_raw/growth/Growth_curve_efaecium_20260624.xlsx',
        layout,
        used_cols=[1, 2, 3]
    )
"""

import pandas as pd
import numpy as np

# ---------------------------------------------------------------------------
# Fixed physical coordinate maps
# ---------------------------------------------------------------------------

CERILLO_ROW_MAP = {
    'A': 'A',
    'B': 'B',
    'C': 'D',
    'D': 'E',
    'E': 'G',
    'F': 'H',
}

CERILLO_COL_MAP = {
    1: 1,
    2: 3,
    3: 5,
    4: 7,
    5: 9,
    6: 11,
}

# 96-well rows/cols expected to be unusable due to plate geometry
_EXPECTED_NAN_ROWS = {'C', 'F'}
_EXPECTED_WALL_COLS = {2, 4, 6, 8, 10, 12}  # plastic walls, OD ~3.5–4.0 at t=0


# ---------------------------------------------------------------------------
# TECAN Spark file reader
# ---------------------------------------------------------------------------

def read_tecan_spark(xlsx_path):
    """
    Read a TECAN Spark export and return a wide-format DataFrame:
    columns are 'time_h' followed by one column per 96-well address (e.g. 'A1').

    Searches all rows for the one containing 'Cycle Nr.' to locate the data block.
    Handles the SparkControl multi-header export format.
    """
    df_raw = pd.read_excel(xlsx_path, header=None, sheet_name=0)
    hdr_row = None
    for i, row in df_raw.iterrows():
        if any('cycle nr' in str(v).lower() for v in row):
            hdr_row = i
            break
    if hdr_row is None:
        raise ValueError(
            f"Could not locate 'Cycle Nr.' header in {xlsx_path}. "
            "Is this a TECAN Spark export?"
        )

    df = pd.read_excel(xlsx_path, header=hdr_row, sheet_name=0)
    df = df[pd.to_numeric(df['Cycle Nr.'], errors='coerce').notna()].copy()

    well_cols = [
        c for c in df.columns
        if isinstance(c, str) and len(c) >= 2
        and c[0].isalpha() and any(ch.isdigit() for ch in c)
    ]
    od = df[well_cols].apply(pd.to_numeric, errors='coerce').reset_index(drop=True)
    od.insert(0, 'time_h', (df['Time [s]'].astype(float) / 3600.0).values)
    return od


# ---------------------------------------------------------------------------
# Validation
# ---------------------------------------------------------------------------

def validate_mapping(xlsx_path, warn=True):
    """
    Check that the TECAN file has the expected NaN rows and plastic-wall columns
    that indicate a Cerillo Duet plate scan.

    Returns
    -------
    (nan_rows_ok, wall_cols_ok) : (bool, bool)
    """
    od = read_tecan_spark(xlsx_path)

    # --- check NaN rows ---
    found_nan = set()
    for r in _EXPECTED_NAN_ROWS:
        wcols = [f"{r}{c}" for c in range(1, 13) if f"{r}{c}" in od.columns]
        if wcols and all(od[w].isna().all() for w in wcols):
            found_nan.add(r)
    nan_ok = found_nan == _EXPECTED_NAN_ROWS

    # --- check wall columns (median t=0 OD > 2.0 for majority of expected cols) ---
    found_wall = 0
    for c in _EXPECTED_WALL_COLS:
        wcols_c = [f"{r}{c}" for r in list('ABDEGH') if f"{r}{c}" in od.columns]
        if wcols_c:
            t0_vals = [od[w].iloc[0] for w in wcols_c
                       if not np.isnan(od[w].iloc[0])]
            if t0_vals and np.nanmedian(t0_vals) > 2.0:
                found_wall += 1
    wall_ok = found_wall >= max(1, len(_EXPECTED_WALL_COLS) // 2)

    if warn and not nan_ok:
        print(
            f"WARNING: Expected all-NaN 96-well rows {sorted(_EXPECTED_NAN_ROWS)}, "
            f"found {sorted(found_nan)}. File may not be a Cerillo Duet plate scan."
        )
    if warn and not wall_ok:
        print(
            f"WARNING: Only {found_wall}/{len(_EXPECTED_WALL_COLS)} expected plastic-wall "
            "columns show high OD. Check plate orientation or plate type."
        )
    return nan_ok, wall_ok


# ---------------------------------------------------------------------------
# Layout builder
# ---------------------------------------------------------------------------

def build_layout(row_contents, cols=None):
    """
    Build a Cerillo layout dict from a row-level specification.

    Parameters
    ----------
    row_contents : dict
        Maps Cerillo row letter → content label (str), or → dict {col: label}
        for per-well overrides within a row.
        Example:
            {'A': 'CP18_individual',
             'B': {1: 'blank_BHI', 2: 'blank_BHI', 3: 'CP18_contamination'},
             'D': 'CP30_individual'}
    cols : list of int, optional
        Cerillo column numbers to include (default: all 6).

    Returns
    -------
    dict : {cerillo_well_str: content_label_str}
        e.g. {'A1': 'CP18_individual', 'B1': 'blank_BHI', ...}
    """
    if cols is None:
        cols = list(range(1, 7))

    layout = {}
    for row, content in row_contents.items():
        for col in cols:
            well = f"{row.upper()}{col}"
            if isinstance(content, dict):
                layout[well] = content.get(col, 'unknown')
            else:
                layout[well] = content
    return layout


# ---------------------------------------------------------------------------
# Main extraction function
# ---------------------------------------------------------------------------

def extract_cerillo_data(xlsx_path, layout, used_cols=None, validate=True):
    """
    Extract OD~600~ time series for Cerillo Duet wells from a TECAN 96-format scan.

    Parameters
    ----------
    xlsx_path : str
        Path to the TECAN Spark xlsx export.
    layout : dict
        Mapping from Cerillo well address → content label string.
        Keys are like 'A1', 'B3', 'F2' (Cerillo coordinates, row A–F, col 1–6).
        Values are any label, e.g. 'CP18_individual', 'blank_BHI'.
        Build from build_layout() or supply manually.
    used_cols : list of int, optional
        Cerillo column numbers that were filled with liquid. Wells in other
        columns are skipped. Default: all columns present in layout.
    validate : bool
        Run validate_mapping() and print warnings (default True).

    Returns
    -------
    pd.DataFrame with columns:
        cerillo_well  — Cerillo coordinate (e.g. 'A1')
        well_96       — corresponding 96-well address (e.g. 'A1')
        cerillo_row   — Cerillo row letter (A–F)
        cerillo_col   — Cerillo column number (1–6)
        content       — content label from layout dict
        time_h        — time in hours
        OD600         — raw OD600 at that time point
    """
    if validate:
        validate_mapping(xlsx_path)

    od = read_tecan_spark(xlsx_path)
    t_h = od['time_h'].values
    od = od.drop(columns=['time_h'])

    all_cols_in_layout = sorted({int(w[1:]) for w in layout})
    if used_cols is None:
        used_cols = all_cols_in_layout

    records = []
    for cerillo_well, content in layout.items():
        crow = cerillo_well[0].upper()
        ccol = int(cerillo_well[1:])

        if ccol not in used_cols:
            continue
        if crow not in CERILLO_ROW_MAP:
            raise ValueError(
                f"Unknown Cerillo row '{crow}' in layout key '{cerillo_well}'. "
                "Valid rows: A–F."
            )
        if ccol not in CERILLO_COL_MAP:
            raise ValueError(
                f"Unknown Cerillo column {ccol} in layout key '{cerillo_well}'. "
                "Valid columns: 1–6."
            )

        well_96 = f"{CERILLO_ROW_MAP[crow]}{CERILLO_COL_MAP[ccol]}"

        if well_96 not in od.columns:
            if validate:
                print(f"WARNING: 96-well {well_96} (Cerillo {cerillo_well}) "
                      "not found in file — skipping.")
            continue

        for i, t in enumerate(t_h):
            v = od[well_96].iloc[i]
            records.append({
                'cerillo_well': cerillo_well,
                'well_96': well_96,
                'cerillo_row': crow,
                'cerillo_col': ccol,
                'content': content,
                'time_h': round(float(t), 4),
                'OD600': float(v) if not np.isnan(v) else np.nan,
            })

    return pd.DataFrame(records)
