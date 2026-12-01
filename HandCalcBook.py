"""
HandCalcBook
------------
Generate a formatted hand-calculation reference workbook from SN##_AllData.xlsx
(produced by SNDataExporter).

Output: SN##_HandCalc.xlsx  (saved in the same folder as the input file)

One sheet per energy, containing:
  1. Reference constants  (dmax, DR_90_10, DR_100_10, CF)
  2. Scp vs FS            (from OutputFactors tab, square fields)
  3. PDD table — 90 SSD  (depth x FS, normalized to 100% at dmax)
  4. PDD table — 100 SSD (depth x FS, if data present)
  5. TMR table            (derived from 100 SSD PDD)
  6. OAR table            (largest-FS profiles, symmetric R x depth)
  7. MU formula summary
"""

import os
import re
import tkinter as tk
from tkinter import filedialog, messagebox, ttk

import numpy as np
import pandas as pd
from openpyxl import Workbook
from openpyxl.styles import Font, PatternFill, Alignment, Border, Side
from openpyxl.utils import get_column_letter

# ── Reference constants ───────────────────────────────────────────────────────

ENERGIES = ['6X', '10X', '15X', '6FFF', '8FFF', '10FFF']

DMAX_CM = {
    '6X': 1.5, '10X': 2.4, '15X': 3.0,
    '6FFF': 1.4, '8FFF': 1.9, '10FFF': 2.2,
}

DR_90_10_VAL = {   # cGy/MU at 90 SSD, 10 cm depth, 10.5×10.5 field
    '6X': 0.796, '10X': 0.886, '15X': 0.922,
    '6FFF': 0.757, '8FFF': 0.818, '10FFF': 0.841,
}

DR_100_10_VAL = {  # cGy/MU at 100 SSD, 10 cm depth, 10.5×10.5 field
    '6X': 0.665, '10X': 0.736, '15X': 0.765,
    '6FFF': 0.634, '8FFF': 0.682, '10FFF': 0.701,
}

REF_FS      = 10.5   # reference field size (cm)
CALIB_DEPTH = 10.0   # reference depth for DR values (cm)

# Pion depth-correction factor at d=10 cm, ref field.
# Value = Pion(10 cm) / Pion(dmax) from PionCalculator CF report (normalized at dmax).
# Key = (energy, ssd_cm).  Default 1.000 = no correction.
# FFF beams need separate 90/100 SSD values because dose rate (and therefore Pion(dmax))
# differs between SSDs.  Flat beams can share a single value or stay at 1.000.
PION_CF10 = {
    ('6X',    90): 1.000, ('6X',   100): 1.000,
    ('10X',   90): 1.000, ('10X',  100): 1.000,
    ('15X',   90): 1.000, ('15X',  100): 1.000,
    ('6FFF',  90): 0.998, ('6FFF', 100): 0.999,
    ('8FFF',  90): 0.995, ('8FFF', 100): 0.997,
    ('10FFF', 90): 0.994, ('10FFF',100): 0.996,
}

TABLE_DEPTHS = [0.0, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0,
                7.0, 8.0, 9.0, 10.0, 12.0, 15.0, 20.0, 25.0, 30.0]

OAR_R_GRID = list(range(0, 16))   # R = 0…15 cm in 1-cm steps

# ── Colour tokens ─────────────────────────────────────────────────────────────

C_TITLE   = "1F3864"   # dark navy
C_SEC     = "2F5496"   # medium blue
C_HDR     = "BDD7EE"   # light blue
C_ALT     = "F2F2F2"   # light grey
C_WARN    = "FFF2CC"   # pale yellow (derived values)
C_WHITE   = "FFFFFF"
C_BLACK   = "000000"

thin = Side(style='thin')
BORDER_ALL = Border(left=thin, right=thin, top=thin, bottom=thin)

# ── Helpers ───────────────────────────────────────────────────────────────────

def _fill(hex_color):
    return PatternFill("solid", fgColor=hex_color)


def _font(bold=False, color=C_BLACK, size=10, italic=False):
    return Font(bold=bold, color=color, size=size, italic=italic)


def _align(h='center', v='center', wrap=False):
    return Alignment(horizontal=h, vertical=v, wrap_text=wrap)


def _write(ws, row, col, value, fill=None, font=None, align=None,
           border=None, num_fmt=None):
    cell = ws.cell(row=row, column=col, value=value)
    if fill   is not None: cell.fill      = fill
    if font   is not None: cell.font      = font
    if align  is not None: cell.alignment = align
    if border is not None: cell.border    = border
    if num_fmt is not None: cell.number_format = num_fmt
    return cell


def _merge_title(ws, row, col_start, col_end, text, bg=C_TITLE):
    ws.merge_cells(start_row=row, start_column=col_start,
                   end_row=row, end_column=col_end)
    _write(ws, row, col_start, text,
           fill=_fill(bg),
           font=_font(bold=True, color=C_WHITE, size=12),
           align=_align())


def _section_title(ws, row, col_start, col_end, text):
    ws.merge_cells(start_row=row, start_column=col_start,
                   end_row=row, end_column=col_end)
    _write(ws, row, col_start, text,
           fill=_fill(C_SEC),
           font=_font(bold=True, color=C_WHITE, size=10),
           align=_align(h='left'))


def _safe_interp(xq, xd, yd):
    """Interpolate; NaN for out-of-range queries."""
    xq = np.asarray(xq, dtype=float)
    xd = np.asarray(xd, dtype=float)
    yd = np.asarray(yd, dtype=float)
    result = np.interp(xq, xd, yd)
    result[(xq < xd.min()) | (xq > xd.max())] = np.nan
    return result


# ── Data extraction ───────────────────────────────────────────────────────────

_TAB_RE = re.compile(
    r'^(6X|10X|15X|6FFF|8FFF|10FFF)[_\s](\d+)\s*SSD$', re.IGNORECASE)


def _load_alldata(path, log_cb=None):
    """Return {(energy, ssd): DataFrame} for PDD/Profile tabs, and OF DataFrame."""
    def _log(msg):
        if log_cb:
            log_cb(msg)

    xl = pd.ExcelFile(path)
    _log(f"  Tabs found: {xl.sheet_names}")

    data_tabs = {}
    for name in xl.sheet_names:
        m = _TAB_RE.match(str(name).strip())
        if m:
            energy = m.group(1).upper()
            ssd    = int(m.group(2))
            df     = xl.parse(name)
            _log(f"  Matched tab '{name}' → ({energy}, {ssd})  "
                 f"rows={len(df)}  cols={list(df.columns)}")
            data_tabs[(energy, ssd)] = df
        else:
            _log(f"  Skipped tab '{name}' (no energy/SSD match)")

    of_df = None
    if 'OutputFactors' in xl.sheet_names:
        of_df = xl.parse('OutputFactors')
        _log(f"  OutputFactors: {len(of_df)} rows, cols={list(of_df.columns)}")

    return data_tabs, of_df


def _apply_pion_correction(depths, norm, energy, ssd):
    """Apply depth-dependent Pion correction to a normalized PDD array.

    Uses CF(10cm) = Pion(10cm)/Pion(dmax) from PION_CF10.  Fits the linear Pion model
    Pion(d) = Pion(dmax) × [CF(10) + (1-CF(10)) × PDD_scan(d)/PDD_scan(10)]
    to build CF(d) at every depth, then multiplies norm by CF(d).
    """
    cf10 = PION_CF10.get((energy, ssd), 1.0)
    if cf10 == 1.0:
        return norm
    pdd10 = float(np.interp(10.0, depths, norm))   # % — use scan as first-order approx
    pdd10_frac = pdd10 / 100.0
    if abs(cf10 - pdd10_frac) < 1e-10:
        return norm
    # Solve: CF(10) = [1 + k × pdd10_frac] / (1 + k)  →  k = (1 - CF10) / (CF10 - pdd10_frac)
    k = (1.0 - cf10) / (cf10 - pdd10_frac)
    cf_d = (1.0 + k * norm / 100.0) / (1.0 + k)
    return norm * cf_d


def _extract_pdd(df, energy, ssd, log_cb=None):
    """Return normalized PDD DataFrame (TABLE_DEPTHS x FS), 100% at dmax."""
    def _log(msg):
        if log_cb:
            log_cb(msg)

    if 'Axis' not in df.columns:
        _log(f"    [PDD] no 'Axis' column — cols present: {list(df.columns)}")
        return None

    pdd_rows = df[df['Axis'].astype(str).str.upper() == 'Z'].copy()
    _log(f"    [PDD] Axis='Z' rows: {len(pdd_rows)} of {len(df)}")
    if pdd_rows.empty:
        axis_vals = df['Axis'].dropna().unique().tolist()
        _log(f"    [PDD] Axis values in data: {axis_vals}")
        return None

    if 'FS' not in pdd_rows.columns:
        _log(f"    [PDD] no 'FS' column — cols: {list(pdd_rows.columns)}")
        return None
    if 'Pos' not in pdd_rows.columns or 'Dose' not in pdd_rows.columns:
        _log(f"    [PDD] missing Pos or Dose column — cols: {list(pdd_rows.columns)}")
        return None

    dmax_val = DMAX_CM[energy]
    fs_vals  = sorted(pdd_rows['FS'].dropna().unique())
    _log(f"    [PDD] FS values found: {fs_vals}")

    out = {}
    for fs in fs_vals:
        grp    = pdd_rows[pdd_rows['FS'] == fs]
        depths = grp['Pos'].astype(float).values    # Pos = depth along beam axis for Z scans
        doses  = grp['Dose'].astype(float).values
        valid  = ~(np.isnan(depths) | np.isnan(doses))
        depths, doses = depths[valid], doses[valid]
        if len(depths) < 2:
            _log(f"    [PDD] FS={fs}: too few valid points ({len(depths)})")
            continue
        idx    = np.argsort(depths)
        depths, doses = depths[idx], doses[idx]
        _log(f"    [PDD] FS={fs}: {len(depths)} pts, "
             f"depth range [{depths[0]:.1f}, {depths[-1]:.1f}], "
             f"dose range [{doses.min():.4f}, {doses.max():.4f}]")
        d_at_dmax = float(np.interp(dmax_val, depths, doses))
        if d_at_dmax <= 0:
            _log(f"    [PDD] FS={fs}: dose at dmax={dmax_val} is {d_at_dmax:.4f} — skipping")
            continue
        norm = doses / d_at_dmax * 100.0
        norm = _apply_pion_correction(depths, norm, energy, ssd)
        interp_vals = _safe_interp(TABLE_DEPTHS, depths, norm)
        out[float(fs)] = interp_vals

    if not out:
        _log(f"    [PDD] no usable field sizes found")
        return None
    df_out = pd.DataFrame(out, index=TABLE_DEPTHS)
    df_out.index.name = 'Depth (cm)'
    return df_out.sort_index(axis=1)


def _get_ref_pdd10(data_tabs, energy, ssd):
    """Return PDD at 10 cm depth, reference field size, from water phantom scan.

    Uses Pos (depth along beam axis) for Z-axis scans, normalised to 100% at dmax.
    Returns percentage (float) or None if data unavailable.
    """
    key = (energy, ssd)
    if key not in data_tabs or energy not in DMAX_CM:
        return None
    df = data_tabs[key]
    if 'Axis' not in df.columns:
        return None
    pdd_rows = df[df['Axis'].astype(str).str.upper() == 'Z'].copy()
    if pdd_rows.empty:
        return None
    for col in ('FS', 'Pos', 'Dose'):
        if col not in pdd_rows.columns:
            return None
        pdd_rows[col] = pd.to_numeric(pdd_rows[col], errors='coerce')
    pdd_rows = pdd_rows.dropna(subset=['FS', 'Pos', 'Dose'])
    if pdd_rows.empty:
        return None
    fs_vals     = pdd_rows['FS'].unique()
    closest_fs  = min(fs_vals, key=lambda x: abs(float(x) - REF_FS))
    if abs(float(closest_fs) - REF_FS) > 1.0:
        return None
    grp    = pdd_rows[np.isclose(pdd_rows['FS'].astype(float), float(closest_fs), atol=0.1)]
    depths = grp['Pos'].astype(float).values
    doses  = grp['Dose'].astype(float).values
    if len(depths) < 3:
        return None
    idx    = np.argsort(depths)
    depths, doses = depths[idx], doses[idx]
    dmax_val  = DMAX_CM[energy]
    d_at_dmax = float(np.interp(dmax_val, depths, doses))
    if d_at_dmax <= 0:
        return None
    norm = doses / d_at_dmax * 100.0
    norm = _apply_pion_correction(depths, norm, energy, ssd)
    return float(np.interp(10.0, depths, norm))


def _compute_tmr(pdd_100_df, energy):
    """TMR(d, r) = PDD(d,r)/100 * (100+d)^2 / (100+dmax)^2."""
    dmax_val  = DMAX_CM[energy]
    denom_sq  = (100.0 + dmax_val) ** 2
    tmr = pdd_100_df.copy()
    for d in tmr.index:
        tmr.loc[d] = pdd_100_df.loc[d] / 100.0 * (100.0 + d) ** 2 / denom_sq
    return tmr


def _extract_scp(of_df, energy):
    """Return Series(FS -> Scp) for square fields of this energy."""
    if of_df is None:
        return None
    sub = of_df[of_df['Energy'].astype(str).str.upper() == energy.upper()].copy()
    if sub.empty:
        return None
    sub['FS_X'] = pd.to_numeric(sub['FS_X'], errors='coerce')
    sub['FS_Y'] = pd.to_numeric(sub['FS_Y'], errors='coerce')
    sq = sub[np.abs(sub['FS_X'] - sub['FS_Y']) <= 0.6].copy()
    if sq.empty:
        return None
    result = sq.groupby('FS_X')['Scp'].mean().sort_index()
    result.index.name = 'FS'
    return result


def _extract_oar(df, energy, oar_ssd=90):
    """Extract OAR table from largest-FS profiles at the given SSD.

    Returns (oar_df, largest_fs) where oar_df has index = R (cm) and
    columns = measured depths.  Values are symmetric-averaged, normalized
    to 1.000 at R=0.
    """
    prof_rows = df[df['Axis'].astype(str).str.upper() != 'Z'].copy()
    if prof_rows.empty:
        return None, None

    prof_rows['FS']  = pd.to_numeric(prof_rows['FS'],  errors='coerce')
    prof_rows['Pos'] = pd.to_numeric(prof_rows['Pos'], errors='coerce')
    prof_rows['Depth']= pd.to_numeric(prof_rows['Depth'], errors='coerce')
    prof_rows['Dose'] = pd.to_numeric(prof_rows['Dose'], errors='coerce')
    prof_rows = prof_rows.dropna(subset=['FS', 'Pos', 'Depth', 'Dose'])

    if prof_rows.empty:
        return None, None

    max_fs = prof_rows['FS'].max()
    large  = prof_rows[np.isclose(prof_rows['FS'], max_fs, atol=0.6)]

    # Process each (depth, axis) combination independently, then average across axes
    per_axis = {}   # {(depth, axis): [oar_vals]}
    for (depth, axis), grp in large.groupby(['Depth', 'Axis']):
        pos  = grp['Pos'].values
        dose = grp['Dose'].values
        idx  = np.argsort(pos)
        pos, dose = pos[idx], dose[idx]

        if pos.min() >= 0 or pos.max() <= 0:
            continue   # scan doesn't cross the axis

        pos_range   = min(pos.max(), -pos.min())
        r_max_avail = int(pos_range)
        r_query     = [r for r in OAR_R_GRID if r <= r_max_avail]
        if not r_query:
            continue

        # Symmetric average first, then normalize to R=0
        sym = []
        for r in r_query:
            d_pos = float(np.interp( r, pos, dose))
            d_neg = float(np.interp(-r, pos, dose))
            sym.append((d_pos + d_neg) / 2.0)

        cax = sym[0]   # symmetric average at R=0
        if cax <= 0:
            continue

        per_axis[(float(depth), str(axis))] = [v / cax for v in sym]

    # Average X and Y (or whichever axes are available) for each depth
    depths_all = sorted({d for d, _ in per_axis.keys()})
    oar_by_depth = {}
    for depth in depths_all:
        curves = [v for (d, _), v in per_axis.items() if d == depth]
        if not curves:
            continue
        min_len = min(len(c) for c in curves)
        avg = [sum(c[i] for c in curves) / len(curves) for i in range(min_len)]
        oar_by_depth[depth] = avg

    if not oar_by_depth:
        return None, None

    # Align all depths to same R grid (shortest common)
    min_len = min(len(v) for v in oar_by_depth.values())
    r_index = OAR_R_GRID[:min_len]
    trimmed = {d: v[:min_len] for d, v in oar_by_depth.items()}
    oar_df  = pd.DataFrame(trimmed, index=r_index)
    oar_df.index.name = 'R (cm)'
    return oar_df.sort_index(axis=1), max_fs


# ── Excel sheet builder ───────────────────────────────────────────────────────

def _write_constants_block(ws, energy, row):
    dmax     = DMAX_CM[energy]
    dr90     = DR_90_10_VAL[energy]
    dr100    = DR_100_10_VAL[energy]
    cf       = (100.0 + dmax) ** 2 / 100.0 ** 2

    _section_title(ws, row, 1, 8, "Reference Constants")
    row += 1

    labels   = ["Energy", "dmax (cm)", "DR_90_10 (cGy/MU)",
                "DR_100_10 (cGy/MU)", "CF = (100+dₘₐₓ)²/100²",
                "Ref FS (cm)", "Calib SSD", "Calib Depth (cm)"]
    values   = [energy, dmax, dr90, dr100, round(cf, 4),
                REF_FS, 100, CALIB_DEPTH]
    fmts     = [None, "0.0", "0.000", "0.000", "0.0000",
                "0.0", "0", "0.0"]

    for c, (lbl, val, fmt) in enumerate(zip(labels, values, fmts), start=1):
        _write(ws, row,     c, lbl,
               fill=_fill(C_HDR), font=_font(bold=True),
               align=_align(), border=BORDER_ALL)
        _write(ws, row + 1, c, val,
               fill=_fill(C_WHITE), font=_font(),
               align=_align(), border=BORDER_ALL, num_fmt=fmt)

    return row + 3   # blank line after


def _write_scp_block(ws, scp, row):
    if scp is None or scp.empty:
        return row

    fs_vals = scp.index.tolist()
    n_cols  = len(fs_vals)

    _section_title(ws, row, 1, n_cols + 1, "Scp (Output Factor)  —  measured at 90 SSD, 10 cm depth, square fields")
    row += 1

    _write(ws, row, 1, "FS (cm)", fill=_fill(C_HDR),
           font=_font(bold=True), align=_align(), border=BORDER_ALL)
    for c, fs in enumerate(fs_vals, start=2):
        _write(ws, row, c, fs, fill=_fill(C_HDR),
               font=_font(bold=True), align=_align(),
               border=BORDER_ALL, num_fmt="0.0")

    row += 1
    _write(ws, row, 1, "Scp", fill=_fill(C_WHITE),
           font=_font(), align=_align(), border=BORDER_ALL)
    for c, fs in enumerate(fs_vals, start=2):
        _write(ws, row, c, round(float(scp[fs]), 4),
               fill=_fill(C_WHITE), font=_font(),
               align=_align(), border=BORDER_ALL, num_fmt="0.0000")

    return row + 2


def _write_pdd_block(ws, label, pdd_df, row):
    if pdd_df is None or pdd_df.empty:
        return row

    fs_cols = pdd_df.columns.tolist()
    n_fs    = len(fs_cols)
    total_w = n_fs + 1

    _section_title(ws, row, 1, total_w, label)
    row += 1

    _write(ws, row, 1, "Depth (cm)", fill=_fill(C_HDR),
           font=_font(bold=True), align=_align(), border=BORDER_ALL)
    for c, fs in enumerate(fs_cols, start=2):
        _write(ws, row, c, fs, fill=_fill(C_HDR),
               font=_font(bold=True), align=_align(),
               border=BORDER_ALL, num_fmt="0.0")
    row += 1

    for i, depth in enumerate(pdd_df.index):
        bg = C_WHITE if i % 2 == 0 else C_ALT
        _write(ws, row, 1, depth, fill=_fill(bg),
               font=_font(), align=_align(), border=BORDER_ALL, num_fmt="0.0")
        for c, fs in enumerate(fs_cols, start=2):
            val = pdd_df.at[depth, fs]
            cell_val = round(float(val), 1) if not np.isnan(val) else None
            _write(ws, row, c, cell_val, fill=_fill(bg),
                   font=_font(), align=_align(), border=BORDER_ALL, num_fmt="0.0")
        row += 1

    return row + 1


def _write_tmr_block(ws, tmr_df, row):
    if tmr_df is None or tmr_df.empty:
        return row

    fs_cols = tmr_df.columns.tolist()
    n_fs    = len(fs_cols)
    total_w = n_fs + 1

    _section_title(ws, row, 1, total_w, "TMR Table  —  derived from 100 SSD PDD:  TMR(d,r) = PDD(d,r)/100 · (100+d)² / (100+dₘₐₓ)²")
    row += 1

    _write(ws, row, 1, "Depth (cm)", fill=_fill(C_HDR),
           font=_font(bold=True), align=_align(), border=BORDER_ALL)
    for c, fs in enumerate(fs_cols, start=2):
        _write(ws, row, c, fs, fill=_fill(C_HDR),
               font=_font(bold=True), align=_align(),
               border=BORDER_ALL, num_fmt="0.0")
    row += 1

    for i, depth in enumerate(tmr_df.index):
        bg = C_WARN if i % 2 == 0 else "FFF8DC"
        _write(ws, row, 1, depth, fill=_fill(bg),
               font=_font(), align=_align(), border=BORDER_ALL, num_fmt="0.0")
        for c, fs in enumerate(fs_cols, start=2):
            val = tmr_df.at[depth, fs]
            cell_val = round(float(val), 4) if not np.isnan(val) else None
            _write(ws, row, c, cell_val, fill=_fill(bg),
                   font=_font(), align=_align(), border=BORDER_ALL, num_fmt="0.0000")
        row += 1

    return row + 1


def _write_oar_block(ws, oar_df, largest_fs, row):
    if oar_df is None or oar_df.empty:
        return row

    depths  = oar_df.columns.tolist()
    n_d     = len(depths)
    total_w = n_d + 1
    fs_label = f"{largest_fs:.0f}×{largest_fs:.0f}" if largest_fs is not None else "largest"

    _section_title(ws, row, 1, total_w,
                   f"OAR Table  —  {fs_label} cm field, symmetric-averaged  (normalized to 1.000 at R=0)")
    row += 1

    _write(ws, row, 1, "R (cm)", fill=_fill(C_HDR),
           font=_font(bold=True), align=_align(), border=BORDER_ALL)
    for c, d in enumerate(depths, start=2):
        _write(ws, row, c, f"d={d:.1f}cm", fill=_fill(C_HDR),
               font=_font(bold=True), align=_align(), border=BORDER_ALL)
    row += 1

    for i, r_val in enumerate(oar_df.index):
        bg = C_WHITE if i % 2 == 0 else C_ALT
        _write(ws, row, 1, r_val, fill=_fill(bg),
               font=_font(), align=_align(), border=BORDER_ALL, num_fmt="0")
        for c, d in enumerate(depths, start=2):
            val = oar_df.at[r_val, d]
            cell_val = round(float(val), 3) if not np.isnan(val) else None
            _write(ws, row, c, cell_val, fill=_fill(bg),
                   font=_font(), align=_align(), border=BORDER_ALL, num_fmt="0.000")
        row += 1

    return row + 1


def _write_mu_formulas(ws, energy, row):
    dmax  = DMAX_CM[energy]
    dr90  = DR_90_10_VAL[energy]
    dr100 = DR_100_10_VAL[energy]
    cf    = round((100.0 + dmax) ** 2 / 10000.0, 4)

    _section_title(ws, row, 1, 10, "MU Calculation Formulas")
    row += 1

    lines = [
        ("Calibration basis:",
         f"1 cGy/MU at dmax ({dmax} cm), 100 SSD, {REF_FS}×{REF_FS} field"),
        ("", ""),
        ("90 SSD (SSD technique):",
         f"MU = D [cGy] / (DR_90_10 × Scp(FS) × PDD(d,FS,90)/PDD({CALIB_DEPTH:.0f},{REF_FS},90) × OAR(R,d))"),
        ("", f"  DR_90_10 = {dr90:.3f} cGy/MU"),
        ("", ""),
        ("100 SSD (SSD technique):",
         f"MU = D [cGy] / (DR_100_10 × Scp(FS) × PDD(d,FS,100)/PDD({CALIB_DEPTH:.0f},{REF_FS},100) × OAR(R,d))"),
        ("", f"  DR_100_10 = {dr100:.3f} cGy/MU"),
        ("", ""),
        ("Isocentric (SAD technique):",
         f"MU = D [cGy] / (DR_100_10 × CF × Scp(FS_d) × TMR(d,FS_d) × OAR(R,d))"),
        ("", f"  CF = (100 + dmax)² / 100² = {cf:.4f}"),
        ("", ""),
        ("Notes:",
         "• FS_d = field size at depth (project to isocenter)"),
        ("",
         "• Scp measured at 90 SSD, 10 cm depth; used as f(FS) only"),
        ("",
         "• OAR = 1.000 on central axis (R=0); apply only for off-axis points"),
        ("",
         "• PDD tables normalized to 100% at dmax per energy"),
    ]

    for lbl, text in lines:
        _write(ws, row, 1, lbl,
               fill=_fill(C_HDR), font=_font(bold=True),
               align=_align(h='right'), border=BORDER_ALL)
        ws.merge_cells(start_row=row, start_column=2,
                       end_row=row, end_column=10)
        _write(ws, row, 2, text,
               fill=_fill(C_WHITE), font=_font(italic=bool(lbl)),
               align=_align(h='left'), border=BORDER_ALL)
        row += 1

    return row


def _write_derivation_sheet(wb, log_cb, pdd_ref=None, effective_pion=None):
    ws = wb.create_sheet(title="Derivation", index=0)
    W  = 11  # total columns

    def eq_row(row, label, equation, bold=True, bg=C_WHITE):
        """Short label in col A, equation spanning cols B–W."""
        lb = C_HDR if label.strip() else bg
        _write(ws, row, 1, label, fill=_fill(lb),
               font=_font(bold=True), align=_align(h='right'), border=BORDER_ALL)
        ws.merge_cells(start_row=row, start_column=2, end_row=row, end_column=W)
        _write(ws, row, 2, equation, fill=_fill(bg),
               font=_font(bold=bold, size=11 if bold else 10),
               align=_align(h='left'), border=BORDER_ALL)
        ws.row_dimensions[row].height = 20
        return row + 1

    def def_row(row, term, definition):
        """Definition table: term | description."""
        _write(ws, row, 1, term, fill=_fill(C_ALT),
               font=_font(bold=True, italic=True),
               align=_align(h='center'), border=BORDER_ALL)
        ws.merge_cells(start_row=row, start_column=2, end_row=row, end_column=W)
        _write(ws, row, 2, definition, fill=_fill(C_WHITE),
               font=_font(), align=_align(h='left'), border=BORDER_ALL)
        return row + 1

    def blank(row):
        ws.row_dimensions[row].height = 7
        return row + 1

    # ── Title ─────────────────────────────────────────────────────────────────
    _merge_title(ws, 1, 1, W, "MU Calculation — Derivation")
    row = 3

    # ── Calibration ───────────────────────────────────────────────────────────
    _section_title(ws, row, 1, W, "Calibration")
    row += 1
    row = eq_row(row, "Condition:",
                 "1 MU  =  1 cGy   at   dmax,   SSD = 100 cm,   FS = 10.5×10.5 cm²")
    row = eq_row(row, "Implies:",
                 "Scp(10.5) ≡ 1.0000   and   PDD(dmax) ≡ 100 %   by definition",
                 bold=False)
    row = blank(row)

    # ── Dose Rate Formula ─────────────────────────────────────────────────────
    _section_title(ws, row, 1, W, "Dose Rate Formula")
    row += 1
    row = eq_row(row, "DR  =",
                 "Scp(FS)  ×  PDD(d, FS, SSD) / 100  ×  (100 + dmax)²  /  (SSD + dmax)²")
    row = blank(row)
    row = def_row(row, "Scp(FS)",
                  "Output factor at field size FS.    Scp(10.5) ≡ 1.0 (calibration field).   From OF table.")
    row = def_row(row, "PDD / 100",
                  "Fractional depth dose (100 % at dmax by definition).   From PDD table.")
    row = def_row(row, "ISF term",
                  "(100 + dmax)² / (SSD + dmax)²  — inverse-square correction relative to calibration SSD = 100.")
    row = def_row(row, "OAR(R, d)",
                  "Off-axis ratio at radial distance R and depth d.   OAR = 1.000 on central axis.   From OAR table.")
    row = def_row(row, "Pion(d)",
                  "Ion recombination correction factor.   Pion > 1; increases with dose per pulse (∝ dose rate). "
                  "Water phantom PDD scans are raw chamber readings normalized at dmax.   "
                  "If Pion is not depth-corrected, the scan records "
                  "PDD_scan(d) = PDD_true(d) × Pion(dmax) / Pion(d).   "
                  "Because Pion(dmax) > Pion(10 cm), PDD_scan overestimates PDD_true at depth — "
                  "especially for FFF beams (higher dose per pulse).   "
                  "PION_CF10 in HandCalcBook.py stores CF(10 cm) = Pion(10 cm) / Pion(dmax) per (energy, SSD) "
                  "as measured by PionCalculator (two-voltage CF report at d = 10 cm).  "
                  "These values parameterize a linear Pion model applied at every depth during PDD extraction.")
    row = blank(row)

    # ── Reference DR values ───────────────────────────────────────────────────
    _section_title(ws, row, 1, W,
                   "Reference Dose Rates   (Scp = 1.0,  ref field = 10.5×10.5)")
    row += 1
    row = eq_row(row, "DR_90_10  =",
                 "PDD(10, ref, 90SSD) / 100  ×  (100 + dmax)²  /  (90 + dmax)²")
    row = eq_row(row, "DR_100_10  =",
                 "PDD(10, ref, 100SSD) / 100  ×  1.0   "
                 "[ ISF = (100+dmax)²/(100+dmax)² = 1 at 100 SSD ]",
                 bold=False)
    row = blank(row)
    row = eq_row(row, "⇒ PDD(10,ref,90SSD)  =",
                 "DR_90_10 × 100 × (90 + dmax)² / (100 + dmax)²",   bold=False)
    row = eq_row(row, "⇒ PDD(10,ref,100SSD)  =",
                 "DR_100_10 × 100",   bold=False)
    row = blank(row)

    # ── Consistency table ─────────────────────────────────────────────────────
    _section_title(ws, row, 1, W, "Consistency Verification")
    row += 1

    # Sub-header row — colour-coded groups
    C_GRP_REF  = "2F5496"   # dark blue  — reference values
    C_GRP_PDD  = "375623"   # dark green — PDD from scan
    C_GRP_DER  = "7030A0"   # purple     — derived calibration
    C_GRP_RES  = "843C0C"   # dark amber — residuals
    sub_groups = [
        (1,  2,  "",                                  C_SEC),
        (3,  5,  "Reference conditions  (measured)",  C_GRP_REF),
        (6,  7,  "PDD at 10 cm, ref field\n(water phantom scan — independent of DR)", C_GRP_PDD),
        (8,  9,  "Calibration derived back from DR\n(should = 1.0000 cGy/MU)",        C_GRP_DER),
        (10, 11, "Residual from 1.0000\n(%)",         C_GRP_RES),
    ]
    for c1, c2, label, bg_hex in sub_groups:
        ws.merge_cells(start_row=row, start_column=c1, end_row=row, end_column=c2)
        _write(ws, row, c1, label,
               fill=_fill(bg_hex), font=_font(bold=True, color="FFFFFF", size=9),
               align=_align(wrap=True), border=BORDER_ALL)
    ws.row_dimensions[row].height = 32
    row += 1

    hdrs = [
        "Energy",
        "dmax\n(cm)",
        "Cal\n1.0000 cGy/MU\n100SSD, dmax",
        "DR_100_10\nmeasured\n[cGy/MU]",
        "DR_90_10\nmeasured\n[cGy/MU]",
        "PDD_100\n[%]",
        "PDD_90\n[%]",
        "Cal from\nDR_100_10\n= DR×100 / PDD",
        "Cal from\nDR_90_10\n= DR×100 / (PDD×ISF)",
        "Δ 100SSD\n(%)",
        "Δ 90SSD\n(%)",
    ]
    for c, h in enumerate(hdrs, start=1):
        _write(ws, row, c, h, fill=_fill(C_HDR), font=_font(bold=True, size=9),
               align=_align(wrap=True), border=BORDER_ALL)
    ws.row_dimensions[row].height = 48
    row += 1

    C_BACKCALC = "FFF2CC"   # yellow  — PDD back-calculated (circular, not independent)
    C_RES_GOOD = "C6EFCE"   # green   — |residual| ≤ 0.5 %
    C_RES_WARN = "FFEB9C"   # amber   — 0.5 % < |residual| ≤ 1.0 %
    C_RES_BAD  = "FFC7CE"   # red     — |residual| > 1.0 %

    def _res_color(r):
        return C_RES_GOOD if abs(r) <= 0.5 else (C_RES_WARN if abs(r) <= 1.0 else C_RES_BAD)

    for i, energy in enumerate(ENERGIES):
        dmax  = DMAX_CM[energy]
        dr100 = DR_100_10_VAL[energy]
        dr90  = DR_90_10_VAL[energy]
        # ISF: DR_90_10 = Cal × PDD_90/100 × (100+dmax)²/(90+dmax)²
        isf = (100.0 + dmax)**2 / (90.0 + dmax)**2

        # PDD at 10 cm from water phantom scan (independent of DR measurements)
        ref_pair   = pdd_ref.get(energy, (None, None)) if pdd_ref else (None, None)
        p100_scan  = ref_pair[0]
        p90_scan   = ref_pair[1]
        p100_bc    = p100_scan is None   # True → back-calculated, check is circular
        p90_bc     = p90_scan  is None
        p100 = p100_scan if p100_scan is not None else dr100 * 100.0
        p90  = p90_scan  if p90_scan  is not None else dr90  * 100.0 / isf

        # Back-derive calibration from each measured DR via the scan PDD
        cal_from_100 = dr100 * 100.0 / p100
        cal_from_90  = dr90  * 100.0 / (p90 * isf)
        res100 = (cal_from_100 - 1.0) * 100.0
        res90  = (cal_from_90  - 1.0) * 100.0

        bg = C_WHITE if i % 2 == 0 else C_ALT
        p100_bg = C_BACKCALC if p100_bc else bg
        p90_bg  = C_BACKCALC if p90_bc  else bg
        d100_bg = C_BACKCALC if p100_bc else "DEEAF1"
        d90_bg  = C_BACKCALC if p90_bc  else "DEEAF1"
        r100_bg = C_BACKCALC if p100_bc else _res_color(res100)
        r90_bg  = C_BACKCALC if p90_bc  else _res_color(res90)

        row_data = [
            (energy,                None,      bg),
            (dmax,                  "0.0",     bg),
            (1.0000,                "0.0000",  bg),
            (dr100,                 "0.0000",  bg),
            (dr90,                  "0.0000",  bg),
            (round(p100, 4),        "0.0000",  p100_bg),
            (round(p90,  4),        "0.0000",  p90_bg),
            (round(cal_from_100,4), "0.0000",  d100_bg),
            (round(cal_from_90, 4), "0.0000",  d90_bg),
            (round(res100, 3),      "0.000",   r100_bg),
            (round(res90,  3),      "0.000",   r90_bg),
        ]
        for c, (v, fmt, cell_bg) in enumerate(row_data, start=1):
            _write(ws, row, c, v, fill=_fill(cell_bg), font=_font(),
                   align=_align(), border=BORDER_ALL, num_fmt=fmt)
        row += 1

    row += 1
    ws.merge_cells(start_row=row, start_column=1, end_row=row, end_column=W)
    _write(ws, row, 1,
           "PDD values in cols 6–7 come from water phantom scans — independent of the ion chamber DR "
           "measurements in cols 4–5. Cols 8–9 derive the assumed calibration back from each measured DR: "
           "if DR and PDD are both correct, both return exactly 1.0000 cGy/MU. "
           "Residual ≤ 0.5 % (green) = excellent; ≤ 1.0 % (amber) = acceptable; > 1.0 % (red) = investigate.\n"
           "Expected systematic offset: if the PDD scans were NOT corrected for Pion depth dependence, "
           "the scan overestimates PDD(10 cm) because the normalization point (dmax) has higher dose rate → "
           "larger Pion. This makes the back-derived Cal slightly < 1.000 (small NEGATIVE residual, ~−0.3 % for X, "
           "~−0.5 % or more for FFF). A residual in this range is expected physics, not a measurement error. "
           "Yellow cells indicate PDD was back-calculated from DR (scan data unavailable) — "
           "that row's check is circular and proves nothing.",
           fill=_fill(C_WHITE), font=_font(italic=True, size=9),
           align=_align(h='left', wrap=True), border=BORDER_ALL)
    ws.row_dimensions[row].height = 48
    row += 1

    row = blank(row)

    # ── MU Formulas ───────────────────────────────────────────────────────────
    _section_title(ws, row, 1, W, "MU Formulas     [ MU  =  D (cGy) / DR ]")
    row += 1
    row = eq_row(row, "90 SSD:",
                 "MU  =  D  /  [ DR_90_10  ×  Scp(FS)  ×  PDD(d,FS,90)/PDD(10,ref,90)  ×  OAR(R,d) ]")
    row = eq_row(row, "100 SSD:",
                 "MU  =  D  /  [ DR_100_10  ×  Scp(FS)  ×  PDD(d,FS,100)/PDD(10,ref,100)  ×  OAR(R,d) ]")
    row = eq_row(row, "Isocentric:",
                 "MU  =  D  /  [ DR_100_10  ×  CF  ×  Scp(FS_d)  ×  TMR(d,FS_d)  ×  OAR(R,d) ]")
    row = blank(row)
    row = def_row(row, "CF",
                  "(100 + dmax)² / 100²    (corrects free-air distance from calibration geometry to isocenter)")
    row = def_row(row, "TMR(d, FS)",
                  "PDD(d, FS, 100SSD) / 100  ×  (100 + d)²  /  (100 + dmax)²   — from TMR table")
    row = def_row(row, "PDD(10,ref,SSD)",
                  "PDD at 10 cm, ref field (10.5×10.5), from the per-energy PDD table")

    row = blank(row)

    # ── Pion correction table ─────────────────────────────────────────────────
    _section_title(ws, row, 1, W,
                   "Pion Correction Factors   [ edit yellow cells, then re-run to apply ]")
    row += 1

    ws.merge_cells(start_row=row, start_column=1, end_row=row, end_column=W)
    _write(ws, row, 1,
           "CF(10 cm) = Pion(10 cm) / Pion(dmax)  from PionCalculator CF report (normalized at dmax).  "
           "1.000 = no correction.  Edit the yellow cells and re-run HandCalcBook to apply.",
           fill=_fill(C_WHITE), font=_font(italic=True, size=9),
           align=_align(h='left', wrap=True), border=BORDER_ALL)
    ws.row_dimensions[row].height = 24
    row += 1

    pion_hdrs = ["Energy", "SSD (cm)", "CF at 10 cm\n= Pion(10)/Pion(dmax)",
                 "Notes"]
    for c, h in enumerate(pion_hdrs, start=1):
        _write(ws, row, c, h, fill=_fill(C_HDR), font=_font(bold=True, size=9),
               align=_align(wrap=True), border=BORDER_ALL)
    ws.row_dimensions[row].height = 32
    row += 1

    C_EDIT = "FFFF99"
    ordered_keys = [(e, s) for e in ENERGIES for s in (90, 100)]
    for i, key in enumerate(ordered_keys):
        energy_k, ssd_k = key
        cf = effective_pion.get(key, 1.0) if effective_pion else PION_CF10.get(key, 1.0)
        bg = C_WHITE if i % 2 == 0 else C_ALT
        note = "1.000 = no correction" if cf == 1.0 else "measured"
        _write(ws, row, 1, energy_k, fill=_fill(bg),   font=_font(bold=True), align=_align(), border=BORDER_ALL)
        _write(ws, row, 2, ssd_k,    fill=_fill(bg),   font=_font(),          align=_align(), border=BORDER_ALL, num_fmt="0")
        _write(ws, row, 3, cf,       fill=_fill(C_EDIT),font=_font(bold=True),align=_align(), border=BORDER_ALL, num_fmt="0.000")
        _write(ws, row, 4, note,     fill=_fill(bg),   font=_font(italic=True, size=9), align=_align(h='left'), border=BORDER_ALL)
        row += 1

    row = blank(row)

    # ── Column widths ──────────────────────────────────────────────────────────
    col_widths = [24, 8, 13, 13, 13, 15, 15, 16, 16, 11, 11]
    for col_idx, w in enumerate(col_widths, start=1):
        ws.column_dimensions[get_column_letter(col_idx)].width = w

    log_cb("  Derivation sheet: done")


def _append_to_data_sheet(wb, energy, pdd_90, pdd_100, tmr, scp, oar_df):
    """Write machine-readable data for this energy into the hidden _Data sheet."""
    if '_Data' not in wb.sheetnames:
        ws = wb.create_sheet(title='_Data')
        ws.append(['Type', 'Energy', 'Param1', 'Param2', 'Value'])
        ws.sheet_state = 'hidden'
    else:
        ws = wb['_Data']

    dmax  = DMAX_CM.get(energy, 1.5)
    dr90  = DR_90_10_VAL.get(energy)
    dr100 = DR_100_10_VAL.get(energy)
    cf    = round((100.0 + dmax) ** 2 / 100.0 ** 2, 6)

    for key, val in [('dmax', dmax), ('DR_90_10', dr90), ('DR_100_10', dr100), ('CF', cf)]:
        ws.append(['CONST', energy, key, None, val])

    if scp is not None:
        for fs_val in scp.index:
            ws.append(['SCP', energy, float(fs_val), None, float(scp[fs_val])])

    for tag, df_obj in [('PDD90', pdd_90), ('PDD100', pdd_100), ('TMR', tmr)]:
        if df_obj is None:
            continue
        for depth in df_obj.index:
            for fs_val in df_obj.columns:
                ws.append([tag, energy, float(fs_val), float(depth), float(df_obj.loc[depth, fs_val])])

    if oar_df is not None:
        for r_val in oar_df.index:
            for dep_val in oar_df.columns:
                ws.append(['OAR', energy, float(r_val), float(dep_val), float(oar_df.loc[r_val, dep_val])])


def _build_energy_sheet(wb, energy, data_tabs, of_df, log_cb):
    ws = wb.create_sheet(title=energy)

    # Find available SSD tabs for this energy
    ssd_90_df  = data_tabs.get((energy, 90))
    ssd_100_df = data_tabs.get((energy, 100))

    # --- Extract data ---
    pdd_90  = _extract_pdd(ssd_90_df,  energy,  90, log_cb) if ssd_90_df  is not None else None
    pdd_100 = _extract_pdd(ssd_100_df, energy, 100, log_cb) if ssd_100_df is not None else None
    tmr     = _compute_tmr(pdd_100, energy) if pdd_100 is not None else None
    scp     = _extract_scp(of_df, energy)
    oar_df, largest_fs = _extract_oar(ssd_90_df, energy) if ssd_90_df is not None else (None, None)

    if pdd_90 is None and pdd_100 is None:
        log_cb(f"  {energy}: no PDD data found — skipping sheet")
        wb.remove(ws)
        return

    # --- Title ---
    _merge_title(ws, 1, 1, 10, f"{energy}  —  Hand Calculation Reference")

    row = 3
    row = _write_constants_block(ws, energy, row)
    row = _write_scp_block(ws, scp, row)
    row = _write_pdd_block(ws, "PDD Table — 90 SSD  (normalized to 100% at dmax)", pdd_90, row)
    row = _write_pdd_block(ws, "PDD Table — 100 SSD  (normalized to 100% at dmax)", pdd_100, row)
    row = _write_tmr_block(ws, tmr, row)
    row = _write_oar_block(ws, oar_df, largest_fs, row)
    _write_mu_formulas(ws, energy, row)
    _append_to_data_sheet(wb, energy, pdd_90, pdd_100, tmr, scp, oar_df)

    # --- Column widths ---
    ws.column_dimensions['A'].width = 14
    for col in range(2, 25):
        ws.column_dimensions[get_column_letter(col)].width = 8

    ws.freeze_panes = 'B4'
    log_cb(f"  {energy}: done")


def _read_pion_from_existing(out_path):
    """Read PION_CF10 values from the Pion table on the Derivation sheet of an existing HandCalc.xlsx.

    Scans col A for energy names, reads SSD from col B and CF from col C.
    """
    if not os.path.exists(out_path):
        return {}
    try:
        from openpyxl import load_workbook as _lb
        wb = _lb(out_path, read_only=True, data_only=True)
        if 'Derivation' not in wb.sheetnames:
            return {}
        ws = wb['Derivation']
        result = {}
        for row in ws.iter_rows(values_only=True):
            if row[0] is None or not isinstance(row[0], str):
                continue
            energy = row[0].strip()
            if energy not in ENERGIES:
                continue
            try:
                ssd = int(row[1])
                cf  = float(row[2])
            except (TypeError, ValueError, IndexError):
                continue
            if ssd in (90, 100) and 0.9 <= cf <= 1.1:
                result[(energy, ssd)] = cf
        return result
    except Exception:
        return {}


def build_workbook(alldata_path, log_cb):
    log_cb(f"Loading {os.path.basename(alldata_path)} …")
    data_tabs, of_df = _load_alldata(alldata_path, log_cb)

    if not data_tabs:
        raise RuntimeError("No energy/SSD tabs found in the input file.")

    energies_found = sorted({e for (e, _) in data_tabs.keys()},
                            key=lambda x: ENERGIES.index(x) if x in ENERGIES else 99)
    log_cb(f"Energies found: {', '.join(energies_found)}")

    sn_match  = re.match(r'(SN\w+)_AllData', os.path.basename(alldata_path), re.IGNORECASE)
    sn_prefix = sn_match.group(1) if sn_match else "SN_Unknown"
    out_path  = os.path.join(os.path.dirname(alldata_path), f"{sn_prefix}_HandCalc.xlsx")

    # Load any user-edited Pion values from an existing HandCalc.xlsx, then override the global.
    effective_pion = dict(PION_CF10)
    existing_pion  = _read_pion_from_existing(out_path)
    if existing_pion:
        effective_pion.update(existing_pion)
        log_cb(f"  Loaded {len(existing_pion)} Pion value(s) from existing {os.path.basename(out_path)}")
    PION_CF10.update(effective_pion)   # apply for this run

    wb = Workbook()
    wb.remove(wb.active)   # remove default blank sheet

    # Extract PDD(10 cm, ref field) from water phantom scans for the consistency check.
    # These are independent of the ion chamber DR measurements, making the check non-circular.
    pdd_ref = {}
    for energy in ENERGIES:
        p100 = _get_ref_pdd10(data_tabs, energy, 100)
        p90  = _get_ref_pdd10(data_tabs, energy, 90)
        if p100 is not None or p90 is not None:
            pdd_ref[energy] = (p100, p90)
            log_cb(f"  PDD ref {energy}: 100SSD={p100:.4f}%" + (f", 90SSD={p90:.4f}%" if p90 else ", 90SSD=N/A"))

    _write_derivation_sheet(wb, log_cb, pdd_ref, effective_pion)

    for energy in energies_found:
        _build_energy_sheet(wb, energy, data_tabs, of_df, log_cb)

    wb.save(out_path)
    log_cb(f"\nSaved: {out_path}")
    return out_path


# ── GUI ───────────────────────────────────────────────────────────────────────

def _run_gui():
    root = tk.Tk()
    root.title("HandCalcBook v1.0")

    main = ttk.Frame(root, padding=10)
    main.grid(row=0, column=0, sticky="nsew")

    path_var = tk.StringVar()

    def browse():
        p = filedialog.askopenfilename(
            title="Select SN##_AllData.xlsx",
            filetypes=[("Excel workbook", "*.xlsx"), ("All files", "*.*")],
        )
        if p:
            path_var.set(p)

    def log(msg):
        output.insert(tk.END, str(msg) + "\n")
        output.see(tk.END)
        output.update_idletasks()

    def run():
        p = path_var.get().strip()
        if not os.path.isfile(p):
            messagebox.showerror("Error", "Select a valid AllData .xlsx file first.")
            return
        output.delete("1.0", tk.END)
        try:
            out = build_workbook(p, log)
        except Exception as exc:
            messagebox.showerror("Error", str(exc))
            log(f"[ERROR] {exc}")
            return
        messagebox.showinfo("Done", f"Saved:\n{out}")

    # Row 0: file picker
    ttk.Label(main, text="AllData file:").grid(row=0, column=0, sticky="w")
    ttk.Entry(main, textvariable=path_var, width=70).grid(row=0, column=1, padx=5)
    ttk.Button(main, text="Browse…", command=browse).grid(row=0, column=2)
    ttk.Button(main, text="Build",   command=run).grid(row=0, column=3, padx=4)

    # Row 1: log
    output = tk.Text(main, height=20, width=100, wrap='none', font=('Courier', 9))
    output.grid(row=1, column=0, columnspan=4, pady=(10, 0))

    root.mainloop()


if __name__ == '__main__':
    _run_gui()
