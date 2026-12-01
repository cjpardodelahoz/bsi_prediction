"""
Split mimag_biosample_metadata.xlsx into chunks for separate NCBI BioSample submissions.
Adjust CHUNK_SIZE based on what NCBI's portal accepts (community-reported limit: ~1000).
"""
import openpyxl, math, os

SRC        = "document/manuscript/ncbi/mimag_biosample_metadata.xlsx"
OUT_DIR    = "document/manuscript/ncbi"
CHUNK_SIZE = 1000    # ← adjust here if NCBI accepts more or fewer per submission
HEADER_ROWS = 12

print("Loading source workbook (read-only)...")
wb_src = openpyxl.load_workbook(SRC, read_only=True, data_only=True)
ws_src = wb_src.active

all_rows = [tuple(r) for r in ws_src.iter_rows(values_only=True)]
wb_src.close()

header_vals = all_rows[:HEADER_ROWS]
data_vals   = all_rows[HEADER_ROWS:]
total_data  = len(data_vals)
n_files     = math.ceil(total_data / CHUNK_SIZE)
print(f"Total data rows: {total_data}  |  chunk size: {CHUNK_SIZE}  |  files: {n_files}")

# Load once more for column widths
wb_style = openpyxl.load_workbook(SRC)
ws_style = wb_style.active
col_widths = {col: ws_style.column_dimensions[col].width
              for col in ws_style.column_dimensions}
wb_style.close()

def write_part(out_path, chunk):
    wb = openpyxl.Workbook()
    ws = wb.active
    for col, width in col_widths.items():
        if width:
            ws.column_dimensions[col].width = width
    for row_vals in header_vals:
        ws.append(list(row_vals))
    for row_vals in chunk:
        ws.append(list(row_vals))
    wb.save(out_path)

for i in range(n_files):
    chunk = data_vals[i * CHUNK_SIZE : (i + 1) * CHUNK_SIZE]
    out_path = os.path.join(OUT_DIR, f"mimag_biosample_metadata_part{i+1:02d}.xlsx")
    print(f"  Writing part {i+1:2d} / {n_files}: {len(chunk)} rows -> {out_path}")
    write_part(out_path, chunk)

print("Done.")


