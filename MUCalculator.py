"""
MUCalculator.py
MU calculator that reads from an SN##_HandCalc.xlsx file (_Data sheet).

Usage:
    conda run -n <env> python MUCalculator.py
"""

import os
import numpy as np
import pandas as pd
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
from scipy.interpolate import RegularGridInterpolator

REF_FS    = 10.5   # reference field size (cm) used in PDD ratio
REF_DEPTH = 10.0   # reference depth (cm)


class HandCalcData:
    """Loads and interpolates data from the hidden _Data sheet in HandCalc.xlsx."""

    def __init__(self, path):
        df = pd.read_excel(path, sheet_name='_Data')
        df.columns = ['Type', 'Energy', 'Param1', 'Param2', 'Value']
        self.energies = sorted(df['Energy'].dropna().unique().tolist())
        self._d = {}
        for energy in self.energies:
            self._d[energy] = self._build(df[df['Energy'] == energy].copy())

    def _build(self, df):
        d = {}

        # Constants — Param1 is a string key ('dmax', 'DR_90_10', etc.)
        for _, row in df[df['Type'] == 'CONST'].iterrows():
            d[str(row['Param1'])] = float(row['Value'])

        # Scp — Param1=FS (float)
        scp = df[df['Type'] == 'SCP'].copy()
        scp['Param1'] = pd.to_numeric(scp['Param1'], errors='coerce')
        scp = scp.dropna(subset=['Param1', 'Value']).sort_values('Param1')
        d['_scp_fs']  = scp['Param1'].values.astype(float)
        d['_scp_val'] = scp['Value'].values.astype(float)

        # PDD90, PDD100, TMR — Param1=FS, Param2=depth
        for tag in ('PDD90', 'PDD100', 'TMR'):
            sub = df[df['Type'] == tag].copy()
            if sub.empty:
                d[tag] = None
                continue
            sub['Param1'] = pd.to_numeric(sub['Param1'], errors='coerce')  # FS
            sub['Param2'] = pd.to_numeric(sub['Param2'], errors='coerce')  # depth
            sub = sub.dropna(subset=['Param1', 'Param2', 'Value'])
            pivot = sub.pivot_table(index='Param2', columns='Param1',
                                    values='Value', aggfunc='mean')
            pivot = pivot.sort_index().sort_index(axis=1)
            depths = pivot.index.values.astype(float)
            fs_arr = pivot.columns.values.astype(float)
            grid   = pivot.values.astype(float)
            d[tag] = RegularGridInterpolator(
                (depths, fs_arr), grid,
                method='linear', bounds_error=False, fill_value=None
            )

        # OAR — Param1=R, Param2=depth
        oar = df[df['Type'] == 'OAR'].copy()
        if not oar.empty:
            oar['Param1'] = pd.to_numeric(oar['Param1'], errors='coerce')  # R
            oar['Param2'] = pd.to_numeric(oar['Param2'], errors='coerce')  # depth
            oar = oar.dropna(subset=['Param1', 'Param2', 'Value'])
            pivot = oar.pivot_table(index='Param1', columns='Param2',
                                    values='Value', aggfunc='mean')
            pivot = pivot.sort_index().sort_index(axis=1)
            r_arr  = pivot.index.values.astype(float)
            depths = pivot.columns.values.astype(float)
            grid   = pivot.values.astype(float)
            d['OAR'] = RegularGridInterpolator(
                (r_arr, depths), grid,
                method='linear', bounds_error=False, fill_value=None
            )
        else:
            d['OAR'] = None

        return d

    def calc_mu(self, energy, technique, dose, fs, depth, r_off):
        """
        Returns dict with 'mu' and all intermediate factors.

        technique: '90 SSD' | '100 SSD' | 'Isocentric'
        """
        d = self._d[energy]
        dmax  = d.get('dmax', 1.5)
        dr90  = d.get('DR_90_10')
        dr100 = d.get('DR_100_10')
        cf    = d.get('CF', round((100.0 + dmax) ** 2 / 1e4, 6))

        # Scp(FS) — 1D linear interpolation
        scp = float(np.interp(fs, d['_scp_fs'], d['_scp_val']))

        # OAR(|R|, depth)
        if d['OAR'] is not None:
            oar = float(d['OAR']([[abs(r_off), depth]])[0])
            oar = max(oar, 0.001)
        else:
            oar = 1.0

        result = {'scp': scp, 'oar': oar}

        if technique in ('90 SSD', '100 SSD'):
            pdd_key = 'PDD90' if technique == '90 SSD' else 'PDD100'
            dr = dr90 if technique == '90 SSD' else dr100
            if dr is None:
                raise ValueError(f"No DR value for {technique} / {energy}")
            interp = d.get(pdd_key)
            if interp is None:
                raise ValueError(f"No {pdd_key} data for {energy}")
            pdd_d   = float(interp([[depth, fs]])[0])
            pdd_ref = float(interp([[REF_DEPTH, REF_FS]])[0])
            if pdd_ref == 0:
                raise ValueError("PDD reference is zero — check data")
            pdd_ratio = pdd_d / pdd_ref
            mu = dose / (dr * scp * pdd_ratio * oar)
            result.update({
                'dr': dr, 'pdd_d': pdd_d, 'pdd_ref': pdd_ref,
                'pdd_ratio': pdd_ratio, 'mu': mu
            })

        elif technique == 'Isocentric':
            if dr100 is None:
                raise ValueError(f"No DR_100_10 for {energy}")
            interp = d.get('TMR')
            if interp is None:
                raise ValueError(f"No TMR data for {energy}")
            tmr = float(interp([[depth, fs]])[0])
            mu  = dose / (dr100 * cf * scp * tmr * oar)
            result.update({'dr': dr100, 'cf': cf, 'tmr': tmr, 'mu': mu})

        else:
            raise ValueError(f"Unknown technique: {technique!r}")

        return result


# ── GUI ───────────────────────────────────────────────────────────────────────

TECHNIQUES = ['90 SSD', '100 SSD', 'Isocentric']

LABEL_WIDTH = 16
ENTRY_WIDTH = 12

BG_RESULT  = '#f0f4ff'
FG_MU      = '#1a3a8c'


def _run_gui():
    root = tk.Tk()
    root.title("MU Calculator")
    root.resizable(False, False)

    hcdata = [None]  # mutable ref

    pad = {'padx': 6, 'pady': 4}

    # ── File selection ────────────────────────────────────────────────────────
    file_frm = ttk.LabelFrame(root, text="HandCalc File", padding=8)
    file_frm.grid(row=0, column=0, columnspan=2, sticky='ew', padx=12, pady=(10, 4))

    file_var = tk.StringVar()
    status_var = tk.StringVar(value="No file loaded.")

    ttk.Entry(file_frm, textvariable=file_var, width=52, state='readonly').grid(
        row=0, column=0, sticky='ew', padx=(0, 6))
    file_frm.columnconfigure(0, weight=1)

    energy_var    = tk.StringVar()
    technique_var = tk.StringVar(value='Isocentric')
    energy_cb     = None  # filled after widget creation

    def browse():
        p = filedialog.askopenfilename(
            title="Select HandCalc.xlsx",
            filetypes=[("Excel workbook", "*.xlsx"), ("All files", "*.*")]
        )
        if not p:
            return
        file_var.set(p)
        try:
            hcdata[0] = HandCalcData(p)
            energy_cb['values'] = hcdata[0].energies
            if hcdata[0].energies:
                energy_var.set(hcdata[0].energies[0])
            status_var.set(
                f"Loaded  {os.path.basename(p)}  ·  "
                f"{len(hcdata[0].energies)} energies: {', '.join(hcdata[0].energies)}"
            )
        except Exception as ex:
            msg = str(ex)
            if '_Data' in msg:
                msg = ("No '_Data' sheet found in this file.\n\n"
                       "Re-run HandCalcBook.py to regenerate the HandCalc.xlsx "
                       "with the machine-readable data sheet included.")
            messagebox.showerror("Load error", msg)
            status_var.set("Error loading file.")

    ttk.Button(file_frm, text="Browse…", command=browse).grid(row=0, column=1)

    ttk.Label(file_frm, textvariable=status_var, foreground='gray').grid(
        row=1, column=0, columnspan=2, sticky='w', pady=(4, 0))

    # ── Inputs ────────────────────────────────────────────────────────────────
    inp_frm = ttk.LabelFrame(root, text="Inputs", padding=8)
    inp_frm.grid(row=1, column=0, sticky='nsew', padx=12, pady=4)

    def _lbl(frm, text, r, c):
        ttk.Label(frm, text=text, width=LABEL_WIDTH, anchor='e').grid(
            row=r, column=c, sticky='e', **pad)

    def _ent(frm, var, r, c):
        ttk.Entry(frm, textvariable=var, width=ENTRY_WIDTH).grid(
            row=r, column=c, sticky='w', **pad)

    _lbl(inp_frm, "Energy:",     0, 0)
    energy_cb = ttk.Combobox(inp_frm, textvariable=energy_var,
                              state='readonly', width=ENTRY_WIDTH - 2)
    energy_cb.grid(row=0, column=1, sticky='w', **pad)

    _lbl(inp_frm, "Technique:",  1, 0)
    ttk.Combobox(inp_frm, textvariable=technique_var,
                 values=TECHNIQUES, state='readonly',
                 width=ENTRY_WIDTH - 2).grid(row=1, column=1, sticky='w', **pad)

    dose_var  = tk.StringVar(value='200')
    fs_var    = tk.StringVar(value='10.5')
    depth_var = tk.StringVar(value='10.0')
    r_var     = tk.StringVar(value='0.0')

    _lbl(inp_frm, "Dose (cGy):",     2, 0);  _ent(inp_frm, dose_var,  2, 1)
    _lbl(inp_frm, "FS (cm):",         3, 0);  _ent(inp_frm, fs_var,    3, 1)
    _lbl(inp_frm, "Depth (cm):",      4, 0);  _ent(inp_frm, depth_var, 4, 1)
    _lbl(inp_frm, "Off-axis R (cm):", 5, 0);  _ent(inp_frm, r_var,     5, 1)

    # ── Results ───────────────────────────────────────────────────────────────
    res_frm = ttk.LabelFrame(root, text="Result", padding=8)
    res_frm.grid(row=1, column=1, sticky='nsew', padx=(0, 12), pady=4)

    mu_var     = tk.StringVar(value="—")
    detail_var = tk.StringVar(value="")

    ttk.Label(res_frm, text="MU", font=('TkDefaultFont', 10, 'bold')).pack(anchor='w')
    ttk.Label(res_frm, textvariable=mu_var,
              font=('TkDefaultFont', 28, 'bold'),
              foreground=FG_MU, width=10, anchor='center').pack(pady=(0, 6))
    ttk.Separator(res_frm, orient='horizontal').pack(fill='x', pady=4)
    ttk.Label(res_frm, textvariable=detail_var,
              justify='left', font=('TkFixedFont', 9)).pack(anchor='w')

    # ── Calculate ─────────────────────────────────────────────────────────────
    def calculate():
        hcd = hcdata[0]
        if hcd is None:
            messagebox.showwarning("No data", "Load a HandCalc.xlsx file first.")
            return
        try:
            energy    = energy_var.get()
            technique = technique_var.get()
            dose      = float(dose_var.get())
            fs        = float(fs_var.get())
            depth     = float(depth_var.get())
            r_off     = float(r_var.get())
        except ValueError as e:
            messagebox.showerror("Input error", f"Invalid input: {e}")
            return

        try:
            res = hcd.calc_mu(energy, technique, dose, fs, depth, r_off)
        except Exception as e:
            messagebox.showerror("Calculation error", str(e))
            return

        mu_var.set(f"{res['mu']:.1f}")

        lines = [
            f"  DR              = {res['dr']:.4f} cGy/MU",
            f"  Scp({fs:.2g})       = {res['scp']:.4f}",
        ]
        if 'cf' in res:
            lines += [
                f"  CF              = {res['cf']:.4f}",
                f"  TMR({depth:.4g},{fs:.4g})  = {res['tmr']:.4f}",
            ]
        else:
            lines += [
                f"  PDD({depth:.4g},{fs:.4g})  = {res['pdd_d']:.2f} %",
                f"  PDD({REF_DEPTH:.4g},{REF_FS:.4g})  = {res['pdd_ref']:.2f} %",
                f"  PDD ratio       = {res['pdd_ratio']:.4f}",
            ]
        lines.append(f"  OAR(R={r_off:.4g})     = {res['oar']:.4f}")

        detail_var.set("\n".join(lines))

    btn_frm = ttk.Frame(root)
    btn_frm.grid(row=2, column=0, columnspan=2, pady=(4, 12))
    ttk.Button(btn_frm, text="  Calculate MU  ", command=calculate,
               style='Accent.TButton').pack()

    # bind Enter key
    root.bind('<Return>', lambda _: calculate())

    root.mainloop()


if __name__ == '__main__':
    _run_gui()
