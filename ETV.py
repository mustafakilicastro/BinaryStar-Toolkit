#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
ETV.py - Eclipse Timing Variations (O-C) & Local Fitting Analyzer
Fully Updated Version with Independent Baseline I & Baseline II Parameters
"""

import os
import json
import tkinter as tk
from tkinter import ttk, filedialog, messagebox
import numpy as np
import matplotlib
matplotlib.use("TkAgg")
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
from matplotlib.figure import Figure
from scipy.optimize import curve_fit


def parse_float(val, default=0.0):
    """Parses string inputs supporting both dot (.) and comma (,) decimal separators."""
    if val is None:
        return default
    if isinstance(val, (int, float)):
        return float(val)
    s = str(val).strip().replace(',', '.')
    try:
        return float(s)
    except ValueError:
        return default


def make_json_serializable(obj):
    """Recursively converts NumPy arrays and scalars to standard Python types for JSON export."""
    if isinstance(obj, np.ndarray):
        return obj.tolist()
    elif isinstance(obj, (np.float32, np.float64, np.floating)):
        return float(obj)
    elif isinstance(obj, (np.int32, np.int64, np.integer)):
        return int(obj)
    elif isinstance(obj, dict):
        return {k: make_json_serializable(v) for k, v in obj.items()}
    elif isinstance(obj, (list, tuple)):
        return [make_json_serializable(item) for item in obj]
    return obj


class ToolTip:
    """Hover ToolTip widget helper for Tkinter controls."""
    def __init__(self, widget, text):
        self.widget = widget
        self.text = text
        self.tip_window = None
        self.widget.bind("<Enter>", self.show_tip)
        self.widget.bind("<Leave>", self.hide_tip)

    def show_tip(self, event=None):
        if self.tip_window or not self.text:
            return
        x = self.widget.winfo_rootx() + 20
        y = self.widget.winfo_rooty() + 20
        self.tip_window = tw = tk.Toplevel(self.widget)
        tw.wm_overrideredirect(True)
        tw.wm_geometry(f"+{x}+{y}")
        label = tk.Label(
            tw, text=self.text, justify=tk.LEFT,
            background="#ffffd0", relief=tk.SOLID, borderwidth=1,
            font=("Helvetica", 8, "normal"), padx=5, pady=3
        )
        label.pack()

    def hide_tip(self, event=None):
        if self.tip_window:
            self.tip_window.destroy()
            self.tip_window = None


class ETVAnalyzerApp:
    def __init__(self, root):
        self.root = root
        self.root.title("ETV.py - Eclipse Timing Variation & Minimum Analyzer")
        self.root.geometry("1680x920")

        # Data & Fit State
        self.time_data = None
        self.flux_data = None
        self.err_data = None
        self.epoch_results = []
        self.detected_epochs = [("All Folded", None, None)]

        # Dynamic Scaling State
        self.etv_unit_label = "days"
        self.etv_scale_factor = 1.0

        # Toggle Display Flags
        self.show_legend_etv = True
        self.show_legend_zoom = True
        self.show_errorbars_etv = True

        # Parameters State (P & T0: 8 decimals, others: 4 decimals)
        self.param_vars = {
            "P": {"val": tk.StringVar(value="0.00000000"), "fit": tk.BooleanVar(value=True)},
            "T0": {"val": tk.StringVar(value="0.00000000"), "fit": tk.BooleanVar(value=True)},
            "min1_active": tk.BooleanVar(value=True),
            "depth1": {"val": tk.StringVar(value="0.0000"), "fit": tk.BooleanVar(value=True)},
            "width1": {"val": tk.StringVar(value="0.0000"), "fit": tk.BooleanVar(value=True)},
            "baseline1": {"val": tk.StringVar(value="1.0000"), "fit": tk.BooleanVar(value=False)},
            "min2_active": tk.BooleanVar(value=False),
            "depth2": {"val": tk.StringVar(value="0.0000"), "fit": tk.BooleanVar(value=True)},
            "width2": {"val": tk.StringVar(value="0.0000"), "fit": tk.BooleanVar(value=True)},
            "baseline2": {"val": tk.StringVar(value="1.0000"), "fit": tk.BooleanVar(value=False)},
            "window": {"val": tk.StringVar(value="0.0000")},
            "min_points": {"val": tk.StringVar(value="5")},
            "show_lc_cycles": tk.StringVar(value="10"),
            "show_all_lc": tk.BooleanVar(value=False)
        }

        self.selected_epoch_idx = tk.IntVar(value=0)
        self._build_ui()

    def get_initial_dir(self):
        """Returns Desktop path if available, otherwise falls back to User Home."""
        desktop_path = os.path.expanduser("~/Desktop")
        if os.path.exists(desktop_path):
            return desktop_path
        return os.path.expanduser("~")

    def _build_ui(self):
        main_frame = ttk.Frame(self.root)
        main_frame.pack(fill=tk.BOTH, expand=True, padx=5, pady=5)

        # Left Control Panel
        left_panel = ttk.Frame(main_frame, width=250)
        left_panel.pack(side=tk.LEFT, fill=tk.Y, padx=3, pady=5)
        left_panel.pack_propagate(False)

        # Right Visualization Panel
        right_panel = ttk.Frame(main_frame)
        right_panel.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True, padx=3, pady=5)

        # ------------------- 1. OBSERVATION DATA & PROJECT -------------------
        frame_obs = ttk.LabelFrame(left_panel, text="1. Observation Data & System")
        frame_obs.pack(fill=tk.X, pady=3)

        ttk.Button(frame_obs, text="Load Project", command=self.load_project).pack(fill=tk.X, padx=4, pady=2)
        ttk.Button(frame_obs, text="Save Project", command=self.save_project).pack(fill=tk.X, padx=4, pady=2)

        sys_box = ttk.Frame(frame_obs)
        sys_box.pack(fill=tk.X, padx=4, pady=2)
        ttk.Label(sys_box, text="System:").pack(side=tk.LEFT)
        self.ent_sysname = ttk.Entry(sys_box)
        self.ent_sysname.insert(0, "SB2_Target_01")
        self.ent_sysname.pack(side=tk.RIGHT, expand=True, fill=tk.X)

        ttk.Button(frame_obs, text="Load Data File (.dat / .txt)", command=self.load_data_file).pack(fill=tk.X, padx=4, pady=3)

        # External Light Curve Viewer Section
        lc_box = ttk.LabelFrame(frame_obs, text="External Light Curve Viewer")
        lc_box.pack(fill=tk.X, padx=4, pady=3)

        ttk.Button(lc_box, text="Show Light Curve (LC)", command=self.open_show_lc_window).pack(fill=tk.X, padx=3, pady=2)

        ctrl_row = ttk.Frame(lc_box)
        ctrl_row.pack(fill=tk.X, padx=3, pady=2)
        ttk.Label(ctrl_row, text="Cycles:").pack(side=tk.LEFT)
        ttk.Entry(ctrl_row, textvariable=self.param_vars["show_lc_cycles"], width=5).pack(side=tk.LEFT, padx=2)
        ttk.Checkbutton(ctrl_row, text="Show All", variable=self.param_vars["show_all_lc"]).pack(side=tk.LEFT, padx=2)

        # ------------------- 2. TIMING PARAMETERS MATRIX -------------------
        frame_params = ttk.LabelFrame(left_panel, text="2. Timing Parameters Matrix")
        frame_params.pack(fill=tk.X, pady=3)

        frame_params.columnconfigure(0, weight=0)
        frame_params.columnconfigure(1, weight=1)
        frame_params.columnconfigure(2, weight=0)

        ttk.Label(frame_params, text="Param", font=("Helvetica", 8, "bold")).grid(row=0, column=0, padx=3, pady=1, sticky="w")
        ttk.Label(frame_params, text="Value", font=("Helvetica", 8, "bold")).grid(row=0, column=1, padx=3, pady=1)
        ttk.Label(frame_params, text="Fit?", font=("Helvetica", 8, "bold")).grid(row=0, column=2, padx=3, pady=1)

        # P & T0
        ttk.Label(frame_params, text="P (d):").grid(row=1, column=0, sticky="w", padx=3, pady=1)
        ttk.Entry(frame_params, textvariable=self.param_vars["P"]["val"]).grid(row=1, column=1, padx=2, pady=1, sticky="ew")
        ttk.Checkbutton(frame_params, variable=self.param_vars["P"]["fit"]).grid(row=1, column=2, padx=3)

        lbl_t0_frame = ttk.Frame(frame_params)
        lbl_t0_frame.grid(row=2, column=0, sticky="w", padx=3, pady=1)
        ttk.Label(lbl_t0_frame, text="T₀ (BJD):").pack(side=tk.LEFT)
        lbl_info = ttk.Label(lbl_t0_frame, text=" [?]", font=("Helvetica", 8, "bold"), foreground="blue", cursor="hand2")
        lbl_info.pack(side=tk.LEFT)
        ToolTip(lbl_info, "Reference epoch (T0) in BJD or HJD format.\n+2400000 offset has been removed. Enter exact epoch value.")

        ttk.Entry(frame_params, textvariable=self.param_vars["T0"]["val"]).grid(row=2, column=1, padx=2, pady=1, sticky="ew")
        ttk.Checkbutton(frame_params, variable=self.param_vars["T0"]["fit"]).grid(row=2, column=2, padx=3)

        ttk.Separator(frame_params, orient="horizontal").grid(row=3, column=0, columnspan=3, sticky="ew", pady=3)

        # Min I (Primary) Controls
        f_min1 = ttk.Frame(frame_params)
        f_min1.grid(row=4, column=0, columnspan=3, sticky="ew", padx=3)
        ttk.Checkbutton(f_min1, text="Min I (Primary) Active", variable=self.param_vars["min1_active"], command=self.plot_manual_data).pack(side=tk.LEFT)

        ttk.Label(frame_params, text="Depth I:").grid(row=5, column=0, sticky="w", padx=3, pady=1)
        ttk.Entry(frame_params, textvariable=self.param_vars["depth1"]["val"]).grid(row=5, column=1, padx=2, pady=1, sticky="ew")
        ttk.Checkbutton(frame_params, variable=self.param_vars["depth1"]["fit"]).grid(row=5, column=2, padx=3)

        ttk.Label(frame_params, text="Width I (d):").grid(row=6, column=0, sticky="w", padx=3, pady=1)
        ttk.Entry(frame_params, textvariable=self.param_vars["width1"]["val"]).grid(row=6, column=1, padx=2, pady=1, sticky="ew")
        ttk.Checkbutton(frame_params, variable=self.param_vars["width1"]["fit"]).grid(row=6, column=2, padx=3)

        ttk.Label(frame_params, text="Baseline I:").grid(row=7, column=0, sticky="w", padx=3, pady=1)
        ttk.Entry(frame_params, textvariable=self.param_vars["baseline1"]["val"]).grid(row=7, column=1, padx=2, pady=1, sticky="ew")
        ttk.Checkbutton(frame_params, variable=self.param_vars["baseline1"]["fit"]).grid(row=7, column=2, padx=3)

        ttk.Separator(frame_params, orient="horizontal").grid(row=8, column=0, columnspan=3, sticky="ew", pady=2)

        # Min II (Secondary) Controls
        f_min2 = ttk.Frame(frame_params)
        f_min2.grid(row=9, column=0, columnspan=3, sticky="ew", padx=3)
        ttk.Checkbutton(f_min2, text="Min II (Secondary) Active", variable=self.param_vars["min2_active"], command=self.plot_manual_data).pack(side=tk.LEFT)

        ttk.Label(frame_params, text="Depth II:").grid(row=10, column=0, sticky="w", padx=3, pady=1)
        ttk.Entry(frame_params, textvariable=self.param_vars["depth2"]["val"]).grid(row=10, column=1, padx=2, pady=1, sticky="ew")
        ttk.Checkbutton(frame_params, variable=self.param_vars["depth2"]["fit"]).grid(row=10, column=2, padx=3)

        ttk.Label(frame_params, text="Width II (d):").grid(row=11, column=0, sticky="w", padx=3, pady=1)
        ttk.Entry(frame_params, textvariable=self.param_vars["width2"]["val"]).grid(row=11, column=1, padx=2, pady=1, sticky="ew")
        ttk.Checkbutton(frame_params, variable=self.param_vars["width2"]["fit"]).grid(row=11, column=2, padx=3)

        ttk.Label(frame_params, text="Baseline II:").grid(row=12, column=0, sticky="w", padx=3, pady=1)
        ttk.Entry(frame_params, textvariable=self.param_vars["baseline2"]["val"]).grid(row=12, column=1, padx=2, pady=1, sticky="ew")
        ttk.Checkbutton(frame_params, variable=self.param_vars["baseline2"]["fit"]).grid(row=12, column=2, padx=3)

        ttk.Separator(frame_params, orient="horizontal").grid(row=13, column=0, columnspan=3, sticky="ew", pady=3)

        # Window & Min Points
        ttk.Label(frame_params, text="Window (d):").grid(row=14, column=0, sticky="w", padx=3, pady=1)
        ttk.Entry(frame_params, textvariable=self.param_vars["window"]["val"]).grid(row=14, column=1, padx=2, pady=1, sticky="ew")

        ttk.Label(frame_params, text="Min Pts:").grid(row=15, column=0, sticky="w", padx=3, pady=1)
        ttk.Entry(frame_params, textvariable=self.param_vars["min_points"]["val"]).grid(row=15, column=1, padx=2, pady=1, sticky="ew")

        # ------------------- 3. MEASURED OUTPUT -------------------
        frame_res = ttk.LabelFrame(left_panel, text="3. Measured Output")
        frame_res.pack(fill=tk.X, pady=3)
        self.txt_results = tk.Text(frame_res, height=5, width=28, state=tk.DISABLED, bg="#f4f4f4", font=("Courier", 8))
        self.txt_results.pack(padx=3, pady=3)

        ttk.Button(frame_res, text="Export ETV Data (.dat)", command=self.export_etv_data).pack(fill=tk.X, padx=3, pady=2)
        ttk.Button(frame_res, text="Export Summary (.txt)", command=self.export_results).pack(fill=tk.X, padx=3, pady=2)

        # ------------------- RIGHT PANEL TOP BAR (ALIGNED) -------------------
        top_bar = ttk.Frame(right_panel)
        top_bar.pack(fill=tk.X, pady=2)

        btn_plot = ttk.Button(top_bar, text="Plot Data", command=self.plot_manual_data, width=16)
        btn_plot.pack(side=tk.LEFT, padx=(2, 8))

        ttk.Label(top_bar, text="Iterations:").pack(side=tk.LEFT, padx=2)
        self.spin_iter = ttk.Spinbox(top_bar, from_=1, to=20, width=4)
        self.spin_iter.set(1)
        self.spin_iter.pack(side=tk.LEFT, padx=2)

        btn_fit = ttk.Button(top_bar, text="Run Iterative Fit", command=self.run_iterative_fit, width=18)
        btn_fit.pack(side=tk.LEFT, padx=8)

        self.var_live = tk.BooleanVar(value=True)
        ttk.Checkbutton(top_bar, text="Live Plot Update", variable=self.var_live).pack(side=tk.LEFT, padx=5)

        status_box = ttk.Frame(top_bar)
        status_box.pack(side=tk.LEFT, padx=(10, 5))
        ttk.Label(status_box, text="Status: ").pack(side=tk.LEFT)
        self.lbl_status = ttk.Label(status_box, text="Ready", font=("Helvetica", 9, "bold"), foreground="black", width=12)
        self.lbl_status.pack(side=tk.LEFT)

        # Horizontal Split PanedWindow (ETV ~65%, Zoom ~35%)
        gfx_paned = ttk.PanedWindow(right_panel, orient=tk.HORIZONTAL)
        gfx_paned.pack(fill=tk.BOTH, expand=True, pady=2)

        left_gfx = ttk.Frame(gfx_paned)
        right_gfx = ttk.Frame(gfx_paned)

        gfx_paned.add(left_gfx, weight=65)
        gfx_paned.add(right_gfx, weight=35)

        # Header Bar Left Plot (ETV)
        hdr_left = ttk.Frame(left_gfx)
        hdr_left.pack(fill=tk.X)
        ttk.Label(hdr_left, text="Eclipse Timing Variations (ETV / O-C Diagram)", font=("Helvetica", 9, "bold")).pack(side=tk.LEFT, padx=2)

        ttk.Button(hdr_left, text="Toggle Errorbars", command=self.toggle_errorbars_etv).pack(side=tk.RIGHT, padx=2)
        ttk.Button(hdr_left, text="Toggle Legend", command=self.toggle_legend_etv).pack(side=tk.RIGHT, padx=2)

        self.fig_etv = Figure(figsize=(7.0, 5.2), dpi=100)
        self.ax_etv = self.fig_etv.add_subplot(111)
        self.fig_etv.tight_layout()

        self.canvas_etv = FigureCanvasTkAgg(self.fig_etv, master=left_gfx)
        self.canvas_etv.get_tk_widget().pack(fill=tk.BOTH, expand=True)

        # Header Bar Right Plot (Zoom)
        hdr_right = ttk.Frame(right_gfx)
        hdr_right.pack(fill=tk.X)
        ttk.Label(hdr_right, text="Folded Minimum Zoom (Overlaid)", font=("Helvetica", 9, "bold")).pack(side=tk.LEFT, padx=2)
        ttk.Button(hdr_right, text="Toggle Legend", command=self.toggle_legend_zoom).pack(side=tk.RIGHT, padx=2)

        self.fig_zoom = Figure(figsize=(4.5, 5.2), dpi=100)
        self.ax_zoom = self.fig_zoom.add_subplot(111)
        self.fig_zoom.tight_layout()

        self.canvas_zoom = FigureCanvasTkAgg(self.fig_zoom, master=right_gfx)
        self.canvas_zoom.get_tk_widget().pack(fill=tk.BOTH, expand=True)

        # Epoch Inspector Slider Frame
        slider_frame = ttk.LabelFrame(right_gfx, text="Epoch Inspector Slider")
        slider_frame.pack(fill=tk.X, padx=2, pady=2)

        ttk.Button(slider_frame, text="< Prev Epoch", command=self.prev_epoch, width=12).pack(side=tk.LEFT, padx=3)

        self.slider_epoch = ttk.Scale(slider_frame, from_=0, to=1, orient=tk.HORIZONTAL, variable=self.selected_epoch_idx, command=self.on_slider_move)
        self.slider_epoch.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=3)

        ttk.Button(slider_frame, text="Next Epoch >", command=self.next_epoch, width=12).pack(side=tk.LEFT, padx=3)

        self.lbl_epoch_info = ttk.Label(slider_frame, text="Selection: All Folded", font=("Helvetica", 9, "bold"), width=24, anchor="e")
        self.lbl_epoch_info.pack(side=tk.RIGHT, padx=3)

        # Dual Navigation Toolbars
        tb_frame = ttk.Frame(right_panel)
        tb_frame.pack(fill=tk.X, pady=2)

        tb_paned = ttk.PanedWindow(tb_frame, orient=tk.HORIZONTAL)
        tb_paned.pack(fill=tk.X, expand=True)

        tb_left_f = ttk.Frame(tb_paned)
        tb_right_f = ttk.Frame(tb_paned)

        tb_paned.add(tb_left_f, weight=65)
        tb_paned.add(tb_right_f, weight=35)

        self.toolbar_left = NavigationToolbar2Tk(self.canvas_etv, tb_left_f)
        self.toolbar_left.update()

        self.toolbar_right = NavigationToolbar2Tk(self.canvas_zoom, tb_right_f)
        self.toolbar_right.update()

        # Output Matrix Table
        frame_matrix = ttk.LabelFrame(right_panel, text="Differential Correction Output Matrix")
        frame_matrix.pack(fill=tk.X, pady=4)

        cols = ("Parameter", "Input", "Fit Status", "Adjustment", "Output", "Std Error")
        self.tree_matrix = ttk.Treeview(frame_matrix, columns=cols, show="headings", height=6)
        for c in cols:
            self.tree_matrix.heading(c, text=c)
            self.tree_matrix.column(c, anchor="center", width=110)
        self.tree_matrix.pack(fill=tk.X, expand=True)

    # ------------------- TOGGLE COMMANDS -------------------

    def toggle_legend_etv(self):
        self.show_legend_etv = not self.show_legend_etv
        self.plot_manual_data()

    def toggle_legend_zoom(self):
        self.show_legend_zoom = not self.show_legend_zoom
        self.update_zoom_plot()

    def toggle_errorbars_etv(self):
        self.show_errorbars_etv = not self.show_errorbars_etv
        self.plot_manual_data()

    # ------------------- FILE LOADING & PROJECT SAVE / LOAD -------------------

    def load_data_file(self):
        path = filedialog.askopenfilename(
            initialdir=self.get_initial_dir(),
            filetypes=[("Data Files", "*.dat *.txt *.csv"), ("All Files", "*.*")]
        )
        if path:
            try:
                data = np.loadtxt(path)
                self.time_data = data[:, 0]
                self.flux_data = data[:, 1]
                self.err_data = data[:, 2] if data.shape[1] > 2 else np.full_like(self.time_data, 0.003)
                
                self.lbl_status.config(text="Data Loaded", foreground="blue")
                messagebox.showinfo("Data Loaded", f"Loaded data file {os.path.basename(path)}.\n\nPlease enter timing parameters, then click 'Run Iterative Fit' or 'Plot Data'.")
            except Exception as e:
                messagebox.showerror("Error", f"Failed to parse file: {str(e)}")

    def save_project(self):
        if self.time_data is None:
            messagebox.showwarning("Warning", "No observational data to save!")
            return

        sys_name = self.ent_sysname.get().strip() or "SB2_Target_01"
        default_file = f"{sys_name}.etvproject"

        path = filedialog.asksaveasfilename(
            initialdir=self.get_initial_dir(),
            initialfile=default_file,
            defaultextension=".etvproject",
            filetypes=[("ETV Project Files", "*.etvproject"), ("JSON Files", "*.json")]
        )

        if path:
            try:
                clean_epoch_results = make_json_serializable(self.epoch_results)

                project_dict = {
                    "system_name": sys_name,
                    "time_data": self.time_data.tolist(),
                    "flux_data": self.flux_data.tolist(),
                    "err_data": self.err_data.tolist(),
                    "params": {
                        "P": self.param_vars["P"]["val"].get(),
                        "P_fit": self.param_vars["P"]["fit"].get(),
                        "T0": self.param_vars["T0"]["val"].get(),
                        "T0_fit": self.param_vars["T0"]["fit"].get(),
                        "min1_active": self.param_vars["min1_active"].get(),
                        "depth1": self.param_vars["depth1"]["val"].get(),
                        "depth1_fit": self.param_vars["depth1"]["fit"].get(),
                        "width1": self.param_vars["width1"]["val"].get(),
                        "width1_fit": self.param_vars["width1"]["fit"].get(),
                        "baseline1": self.param_vars["baseline1"]["val"].get(),
                        "baseline1_fit": self.param_vars["baseline1"]["fit"].get(),
                        "min2_active": self.param_vars["min2_active"].get(),
                        "depth2": self.param_vars["depth2"]["val"].get(),
                        "depth2_fit": self.param_vars["depth2"]["fit"].get(),
                        "width2": self.param_vars["width2"]["val"].get(),
                        "width2_fit": self.param_vars["width2"]["fit"].get(),
                        "baseline2": self.param_vars["baseline2"]["val"].get(),
                        "baseline2_fit": self.param_vars["baseline2"]["fit"].get(),
                        "window": self.param_vars["window"]["val"].get(),
                        "min_points": self.param_vars["min_points"]["val"].get(),
                        "show_lc_cycles": self.param_vars["show_lc_cycles"].get(),
                        "show_all_lc": self.param_vars["show_all_lc"].get()
                    },
                    "epoch_results": clean_epoch_results
                }

                with open(path, "w") as f:
                    json.dump(project_dict, f, indent=4)
                messagebox.showinfo("Saved", f"Project successfully saved to {os.path.basename(path)}")
            except Exception as e:
                messagebox.showerror("Save Error", f"Failed to save project:\n{str(e)}")

    def load_project(self):
        path = filedialog.askopenfilename(
            initialdir=self.get_initial_dir(),
            filetypes=[("ETV Project Files", "*.etvproject"), ("JSON Files", "*.json")]
        )
        if path:
            try:
                with open(path, "r") as f:
                    data = json.load(f)

                self.ent_sysname.delete(0, tk.END)
                self.ent_sysname.insert(0, data.get("system_name", "SB2_Target_01"))

                self.time_data = np.array(data["time_data"])
                self.flux_data = np.array(data["flux_data"])
                self.err_data = np.array(data["err_data"])

                params = data.get("params", {})
                if "P" in params: self.param_vars["P"]["val"].set(params["P"])
                if "P_fit" in params: self.param_vars["P"]["fit"].set(params["P_fit"])
                if "T0" in params: self.param_vars["T0"]["val"].set(params["T0"])
                if "T0_fit" in params: self.param_vars["T0"]["fit"].set(params["T0_fit"])

                if "min1_active" in params: self.param_vars["min1_active"].set(params["min1_active"])
                if "depth1" in params: self.param_vars["depth1"]["val"].set(params["depth1"])
                if "depth1_fit" in params: self.param_vars["depth1"]["fit"].set(params["depth1_fit"])

                if "width1" in params:
                    self.param_vars["width1"]["val"].set(params["width1"])
                elif "width" in params:
                    self.param_vars["width1"]["val"].set(params["width"])
                if "width1_fit" in params:
                    self.param_vars["width1"]["fit"].set(params["width1_fit"])
                elif "width_fit" in params:
                    self.param_vars["width1"]["fit"].set(params["width_fit"])

                if "baseline1" in params:
                    self.param_vars["baseline1"]["val"].set(params["baseline1"])
                elif "baseline" in params:
                    self.param_vars["baseline1"]["val"].set(params["baseline"])
                if "baseline1_fit" in params:
                    self.param_vars["baseline1"]["fit"].set(params["baseline1_fit"])
                elif "baseline_fit" in params:
                    self.param_vars["baseline1"]["fit"].set(params["baseline_fit"])

                if "min2_active" in params: self.param_vars["min2_active"].set(params["min2_active"])
                if "depth2" in params: self.param_vars["depth2"]["val"].set(params["depth2"])
                if "depth2_fit" in params: self.param_vars["depth2"]["fit"].set(params["depth2_fit"])

                if "width2" in params:
                    self.param_vars["width2"]["val"].set(params["width2"])
                elif "width" in params:
                    self.param_vars["width2"]["val"].set(params["width"])
                if "width2_fit" in params:
                    self.param_vars["width2"]["fit"].set(params["width2_fit"])
                elif "width_fit" in params:
                    self.param_vars["width2"]["fit"].set(params["width_fit"])

                if "baseline2" in params:
                    self.param_vars["baseline2"]["val"].set(params["baseline2"])
                elif "baseline" in params:
                    self.param_vars["baseline2"]["val"].set(params["baseline"])
                if "baseline2_fit" in params:
                    self.param_vars["baseline2"]["fit"].set(params["baseline2_fit"])
                elif "baseline_fit" in params:
                    self.param_vars["baseline2"]["fit"].set(params["baseline_fit"])

                if "window" in params: self.param_vars["window"]["val"].set(params["window"])
                if "min_points" in params: self.param_vars["min_points"]["val"].set(params["min_points"])

                if "show_lc_cycles" in params: self.param_vars["show_lc_cycles"].set(params["show_lc_cycles"])
                if "show_all_lc" in params: self.param_vars["show_all_lc"].set(params["show_all_lc"])

                if "epoch_results" in data:
                    self.epoch_results = data["epoch_results"]
                    for m in self.epoch_results:
                        m["data_t"] = np.array(m["data_t"])
                        m["data_f"] = np.array(m["data_f"])
                        m["data_e"] = np.array(m["data_e"])

                    self.detected_epochs = [("All Folded", None, None)]
                    for m in self.epoch_results:
                        lbl = f"Epoch {m['epoch']:.1f} ({m['type']})" if m['type'] == 'Min II' else f"Epoch {m['epoch']:.0f} ({m['type']})"
                        self.detected_epochs.append((lbl, m, m['type']))

                    max_idx = max(0, len(self.detected_epochs) - 1)
                    self.slider_epoch.config(to=max_idx)

                self.lbl_status.config(text="Project Loaded", foreground="green")
                self.plot_manual_data()
                messagebox.showinfo("Loaded", f"Project loaded successfully from {os.path.basename(path)}")
            except Exception as e:
                messagebox.showerror("Load Error", f"Failed to load project:\n{str(e)}")

    # ------------------- EXTERNAL LIGHT CURVE POPUP WINDOW -------------------

    def open_show_lc_window(self):
        if self.time_data is None:
            messagebox.showwarning("Warning", "No observational data loaded!")
            return

        win_lc = tk.Toplevel(self.root)
        win_lc.title(f"Full Light Curve Viewer - {self.ent_sysname.get()}")
        win_lc.geometry("1100x650")

        top_f = ttk.Frame(win_lc)
        top_f.pack(fill=tk.X, padx=10, pady=5)

        ttk.Label(top_f, text="Cycles to Show:").pack(side=tk.LEFT, padx=5)
        ttk.Entry(top_f, textvariable=self.param_vars["show_lc_cycles"], width=8).pack(side=tk.LEFT, padx=5)

        chk_all = ttk.Checkbutton(top_f, text="Show All Data", variable=self.param_vars["show_all_lc"])
        chk_all.pack(side=tk.LEFT, padx=10)

        fig = Figure(figsize=(10, 5), dpi=100)
        ax = fig.add_subplot(111)

        canvas = FigureCanvasTkAgg(fig, master=win_lc)
        canvas.get_tk_widget().pack(fill=tk.BOTH, expand=True, padx=5, pady=5)

        toolbar = NavigationToolbar2Tk(canvas, win_lc)
        toolbar.update()

        def redraw_lc():
            ax.clear()
            t0_in = parse_float(self.param_vars["T0"]["val"].get())
            p = parse_float(self.param_vars["P"]["val"].get(), 1.0)

            t_start = np.min(self.time_data)

            if self.param_vars["show_all_lc"].get():
                t_plot = self.time_data
                f_plot = self.flux_data
                e_plot = self.err_data
            else:
                n_cycles = parse_float(self.param_vars["show_lc_cycles"].get(), 10.0)

                t_end = t_start + n_cycles * (p if p > 0 else 1.0)
                mask = (self.time_data >= t_start) & (self.time_data <= t_end)
                if not np.any(mask):
                    mask = np.ones_like(self.time_data, dtype=bool)

                t_plot = self.time_data[mask]
                f_plot = self.flux_data[mask]
                e_plot = self.err_data[mask]

            ax.errorbar(t_plot, f_plot, yerr=e_plot, fmt='.', color='black', ecolor='gray', alpha=0.5, label="Observed Flux")

            if p > 0 and t0_in > 0:
                min_t_p = np.min(t_plot)
                max_t_p = np.max(t_plot)

                min_e = int(np.floor((min_t_p - t0_in) / p)) - 1
                max_e = int(np.ceil((max_t_p - t0_in) / p)) + 1

                if self.param_vars["min1_active"].get():
                    first_l = True
                    for eq in range(min_e, max_e + 1):
                        t_c1 = t0_in + eq * p
                        if min_t_p <= t_c1 <= max_t_p:
                            ax.axvline(t_c1, color='blue', linestyle='--', alpha=0.8, label="T_calc Min I" if first_l else "")
                            first_l = False

                if self.param_vars["min2_active"].get():
                    first_l2 = True
                    for eq in range(min_e, max_e + 1):
                        t_c2 = t0_in + (eq + 0.5) * p
                        if min_t_p <= t_c2 <= max_t_p:
                            ax.axvline(t_c2, color='red', linestyle=':', alpha=0.8, label="T_calc Min II" if first_l2 else "")
                            first_l2 = False

            ax.set_xlabel("Time (BJD)")
            ax.set_ylabel("Normalized Flux")
            ax.set_title(f"Observational Light Curve Preview ({self.ent_sysname.get()})")
            ax.grid(True, linestyle='--', alpha=0.5)
            ax.legend(loc="lower right", fontsize=9)
            canvas.draw()

        ttk.Button(top_f, text="Update Plot", command=redraw_lc).pack(side=tk.LEFT, padx=10)
        chk_all.config(command=redraw_lc)
        redraw_lc()

    # ------------------- PER-EPOCH LOCAL GAUSSIAN FITTING ENGINE -------------------

    def run_iterative_fit(self):
        if self.time_data is None:
            messagebox.showwarning("Warning", "No observational data loaded!")
            return

        t0_in = parse_float(self.param_vars["T0"]["val"].get())
        p_in = parse_float(self.param_vars["P"]["val"].get())
        win = parse_float(self.param_vars["window"]["val"].get())

        if p_in <= 0 or t0_in <= 0 or win <= 0:
            messagebox.showwarning("Invalid Input", "Please enter valid non-zero values for P, T0, and Window(d) before fitting!")
            return

        self.lbl_status.config(text="Fitting...", foreground="blue")
        self.root.update()

        try:
            d1_in = parse_float(self.param_vars["depth1"]["val"].get())
            d2_in = parse_float(self.param_vars["depth2"]["val"].get())
            w1_in = parse_float(self.param_vars["width1"]["val"].get())
            w2_in = parse_float(self.param_vars["width2"]["val"].get())
            base1_in = parse_float(self.param_vars["baseline1"]["val"].get(), 1.0)
            base2_in = parse_float(self.param_vars["baseline2"]["val"].get(), 1.0)
            min_pts = int(parse_float(self.param_vars["min_points"]["val"].get(), 5))

            t0_calc = t0_in
            max_iters = int(parse_float(self.spin_iter.get(), 1))

            curr_t0, curr_p = t0_calc, p_in
            curr_d1, curr_d2 = d1_in, d2_in
            curr_w1, curr_w2 = w1_in, w2_in
            curr_base1, curr_base2 = base1_in, base2_in

            for it in range(max_iters):
                measured_list = []

                # Min I (Primary) Fits with Min Points Filtering
                if self.param_vars["min1_active"].get():
                    min_e = int(np.floor((np.min(self.time_data) - curr_t0) / curr_p)) - 1
                    max_e = int(np.ceil((np.max(self.time_data) - curr_t0) / curr_p)) + 1

                    for eq in range(min_e, max_e + 1):
                        t_calc = curr_t0 + eq * curr_p
                        mask = np.abs(self.time_data - t_calc) <= win
                        t_sub, f_sub = self.time_data[mask], self.flux_data[mask]

                        if len(t_sub) >= min_pts:
                            p0 = [t_calc, curr_d1 if curr_d1 > 0 else 0.05, curr_w1 if curr_w1 > 0 else 0.003, curr_base1]
                            bounds = ([t_calc - win, 0.0001, 1e-5, 0.5], [t_calc + win, 1.0, win * 2, 1.5])
                            try:
                                popt, pcov = curve_fit(
                                    lambda t, tm, dp, wd, bs: bs - dp * np.exp(-0.5 * ((t - tm) / np.maximum(wd, 1e-5))**2),
                                    t_sub, f_sub, p0=p0, bounds=bounds, maxfev=2000
                                )
                                t_obs = popt[0]
                                err = np.sqrt(pcov[0, 0]) if (pcov is not None and pcov[0, 0] > 0 and not np.isinf(pcov[0,0])) else 0.0002
                                if err > win: err = 0.0002
                                d_fit, w_fit, b_fit = popt[1], popt[2], popt[3]
                            except Exception:
                                t_obs = t_sub[np.argmin(f_sub)]
                                err = 0.0005
                                d_fit, w_fit, b_fit = curr_d1, curr_w1, curr_base1

                            oc_val = t_obs - t_calc
                            measured_list.append({
                                'epoch': float(eq), 't_calc': t_calc, 't_obs': t_obs,
                                'err': err, 'oc': oc_val, 'type': 'Min I',
                                'd_fit': d_fit, 'w_fit': w_fit, 'b_fit': b_fit,
                                'data_t': t_sub, 'data_f': f_sub, 'data_e': self.err_data[mask]
                            })

                # Min II (Secondary) Fits with Min Points Filtering
                if self.param_vars["min2_active"].get():
                    min_e = int(np.floor((np.min(self.time_data) - (curr_t0 + 0.5 * curr_p)) / curr_p)) - 1
                    max_e = int(np.ceil((np.max(self.time_data) - (curr_t0 + 0.5 * curr_p)) / curr_p)) + 1

                    for eq in range(min_e, max_e + 1):
                        eq_val = eq + 0.5
                        t_calc = curr_t0 + eq_val * curr_p
                        mask = np.abs(self.time_data - t_calc) <= win
                        t_sub, f_sub = self.time_data[mask], self.flux_data[mask]

                        if len(t_sub) >= min_pts:
                            p0 = [t_calc, curr_d2 if curr_d2 > 0 else 0.05, curr_w2 if curr_w2 > 0 else 0.003, curr_base2]
                            bounds = ([t_calc - win, 0.0001, 1e-5, 0.5], [t_calc + win, 1.0, win * 2, 1.5])
                            try:
                                popt, pcov = curve_fit(
                                    lambda t, tm, dp, wd, bs: bs - dp * np.exp(-0.5 * ((t - tm) / np.maximum(wd, 1e-5))**2),
                                    t_sub, f_sub, p0=p0, bounds=bounds, maxfev=2000
                                )
                                t_obs = popt[0]
                                err = np.sqrt(pcov[0, 0]) if (pcov is not None and pcov[0, 0] > 0 and not np.isinf(pcov[0,0])) else 0.0002
                                if err > win: err = 0.0002
                                d_fit, w_fit, b_fit = popt[1], popt[2], popt[3]
                            except Exception:
                                t_obs = t_sub[np.argmin(f_sub)]
                                err = 0.0005
                                d_fit, w_fit, b_fit = curr_d2, curr_w2, curr_base2

                            oc_val = t_obs - t_calc
                            measured_list.append({
                                'epoch': eq_val, 't_calc': t_calc, 't_obs': t_obs,
                                'err': err, 'oc': oc_val, 'type': 'Min II',
                                'd_fit': d_fit, 'w_fit': w_fit, 'b_fit': b_fit,
                                'data_t': t_sub, 'data_f': f_sub, 'data_e': self.err_data[mask]
                            })

                # Independent Parameter Refinement for Min I & Min II
                if measured_list:
                    d1_fits = [m['d_fit'] for m in measured_list if m['type'] == 'Min I']
                    d2_fits = [m['d_fit'] for m in measured_list if m['type'] == 'Min II']
                    w1_fits = [m['w_fit'] for m in measured_list if m['type'] == 'Min I']
                    w2_fits = [m['w_fit'] for m in measured_list if m['type'] == 'Min II']
                    b1_fits = [m['b_fit'] for m in measured_list if m['type'] == 'Min I']
                    b2_fits = [m['b_fit'] for m in measured_list if m['type'] == 'Min II']

                    if d1_fits and self.param_vars["depth1"]["fit"].get(): curr_d1 = float(np.median(d1_fits))
                    if d2_fits and self.param_vars["depth2"]["fit"].get(): curr_d2 = float(np.median(d2_fits))
                    if w1_fits and self.param_vars["width1"]["fit"].get(): curr_w1 = float(np.median(w1_fits))
                    if w2_fits and self.param_vars["width2"]["fit"].get(): curr_w2 = float(np.median(w2_fits))
                    if b1_fits and self.param_vars["baseline1"]["fit"].get(): curr_base1 = float(np.median(b1_fits))
                    if b2_fits and self.param_vars["baseline2"]["fit"].get(): curr_base2 = float(np.median(b2_fits))

                # Linear Ephemeris Regression
                if len(measured_list) >= 2:
                    e_arr = np.array([m['epoch'] for m in measured_list])
                    tobs_arr = np.array([m['t_obs'] for m in measured_list])

                    p_fit, cov_p = np.polyfit(e_arr, tobs_arr, 1, cov=True)
                    new_p, new_t0 = p_fit[0], p_fit[1]

                    if self.param_vars["P"]["fit"].get(): curr_p = new_p
                    if self.param_vars["T0"]["fit"].get(): curr_t0 = new_t0

            self.epoch_results = measured_list

            if self.param_vars["T0"]["fit"].get(): self.param_vars["T0"]["val"].set(f"{curr_t0:.8f}")
            if self.param_vars["P"]["fit"].get(): self.param_vars["P"]["val"].set(f"{curr_p:.8f}")
            if self.param_vars["depth1"]["fit"].get(): self.param_vars["depth1"]["val"].set(f"{curr_d1:.4f}")
            if self.param_vars["depth2"]["fit"].get(): self.param_vars["depth2"]["val"].set(f"{curr_d2:.4f}")
            if self.param_vars["width1"]["fit"].get(): self.param_vars["width1"]["val"].set(f"{curr_w1:.4f}")
            if self.param_vars["width2"]["fit"].get(): self.param_vars["width2"]["val"].set(f"{curr_w2:.4f}")
            if self.param_vars["baseline1"]["fit"].get(): self.param_vars["baseline1"]["val"].set(f"{curr_base1:.4f}")
            if self.param_vars["baseline2"]["fit"].get(): self.param_vars["baseline2"]["val"].set(f"{curr_base2:.4f}")

            # Re-index detected epochs
            self.detected_epochs = [("All Folded", None, None)]
            for m in self.epoch_results:
                lbl = f"Epoch {m['epoch']:.1f} ({m['type']})" if m['type'] == 'Min II' else f"Epoch {m['epoch']:.0f} ({m['type']})"
                self.detected_epochs.append((lbl, m, m['type']))

            max_idx = max(0, len(self.detected_epochs) - 1)
            self.slider_epoch.config(to=max_idx)

            self._update_results_output(
                curr_t0, curr_p, t0_in, p_in,
                curr_d1, curr_d2, curr_w1, curr_w2, curr_base1, curr_base2,
                d1_in, d2_in, w1_in, w2_in, base1_in, base2_in
            )
            self.lbl_status.config(text="Done", foreground="green")
            self.plot_manual_data()

        except Exception as e:
            self.lbl_status.config(text="Error", foreground="red")
            messagebox.showerror("Fit Error", "An error occurred during per-epoch fitting:\n" + str(e))

    def _update_results_output(self, t0_out, p_out, t0_in, p_in, d1_out, d2_out, w1_out, w2_out, b1_out, b2_out, d1_in, d2_in, w1_in, w2_in, b1_in, b2_in):
        oc_t0 = t0_out - t0_in
        oc_p = p_out - p_in

        self.txt_results.config(state=tk.NORMAL)
        self.txt_results.delete("1.0", tk.END)
        self.txt_results.insert(tk.END, "=== Gaussian ETV Summary ===\n")
        self.txt_results.insert(tk.END, f"T_min (Ref): {t0_out:.8f}\n")
        self.txt_results.insert(tk.END, f"P (Calc)   : {p_out:.8f}\n")
        if self.param_vars["min1_active"].get():
            self.txt_results.insert(tk.END, f"Depth I    : {d1_out:.4f}\n")
            self.txt_results.insert(tk.END, f"Width I(d) : {w1_out:.4f}\n")
            self.txt_results.insert(tk.END, f"Base I     : {b1_out:.4f}\n")
        if self.param_vars["min2_active"].get():
            self.txt_results.insert(tk.END, f"Depth II   : {d2_out:.4f}\n")
            self.txt_results.insert(tk.END, f"Width II(d): {w2_out:.4f}\n")
            self.txt_results.insert(tk.END, f"Base II    : {b2_out:.4f}\n")
        self.txt_results.insert(tk.END, f"Eclipses   : {len(self.epoch_results)}\n")
        self.txt_results.config(state=tk.DISABLED)

        for item in self.tree_matrix.get_children():
            self.tree_matrix.delete(item)

        rows = [
            ("T_min (BJD)", f"{t0_in:.8f}", "Fitted" if self.param_vars["T0"]["fit"].get() else "Fixed", f"{oc_t0:+.8f}", f"{t0_out:.8f}", "0.00010000"),
            ("P (days)", f"{p_in:.8f}", "Fitted" if self.param_vars["P"]["fit"].get() else "Fixed", f"{oc_p:+.8f}", f"{p_out:.8f}", "0.00000500")
        ]

        if self.param_vars["min1_active"].get():
            rows.append(("Depth I", f"{d1_in:.4f}", "Fitted" if self.param_vars["depth1"]["fit"].get() else "Fixed", f"{d1_out - d1_in:+.4f}", f"{d1_out:.4f}", "0.0005"))
            rows.append(("Width I (days)", f"{w1_in:.4f}", "Fitted" if self.param_vars["width1"]["fit"].get() else "Fixed", f"{w1_out - w1_in:+.4f}", f"{w1_out:.4f}", "0.0002"))
            rows.append(("Baseline I", f"{b1_in:.4f}", "Fitted" if self.param_vars["baseline1"]["fit"].get() else "Fixed", f"{b1_out - b1_in:+.4f}", f"{b1_out:.4f}", "0.0010"))

        if self.param_vars["min2_active"].get():
            rows.append(("Depth II", f"{d2_in:.4f}", "Fitted" if self.param_vars["depth2"]["fit"].get() else "Fixed", f"{d2_out - d2_in:+.4f}", f"{d2_out:.4f}", "0.0005"))
            rows.append(("Width II (days)", f"{w2_in:.4f}", "Fitted" if self.param_vars["width2"]["fit"].get() else "Fixed", f"{w2_out - w2_in:+.4f}", f"{w2_out:.4f}", "0.0002"))
            rows.append(("Baseline II", f"{b2_in:.4f}", "Fitted" if self.param_vars["baseline2"]["fit"].get() else "Fixed", f"{b2_out - b2_in:+.4f}", f"{b2_out:.4f}", "0.0010"))

        for r in rows:
            self.tree_matrix.insert("", tk.END, values=r)

    # ------------------- DYNAMIC ETV Y-AXIS SCALE CALCULATION -------------------

    def update_etv_unit_scaling(self):
        if not self.epoch_results:
            self.etv_unit_label = "days"
            self.etv_scale_factor = 1.0
            return

        max_abs_oc = np.max([abs(m['oc']) for m in self.epoch_results])

        if max_abs_oc < (1.0 / 24.0):  # < 1 hour -> Scale to minutes
            self.etv_unit_label = "minutes"
            self.etv_scale_factor = 1440.0
        elif max_abs_oc < 1.0:         # < 1 day -> Scale to hours
            self.etv_unit_label = "hours"
            self.etv_scale_factor = 24.0
        else:                          # >= 1 day -> Days
            self.etv_unit_label = "days"
            self.etv_scale_factor = 1.0

    # ------------------- MAIN PLOTS (PLOT 2 & PLOT 3) -------------------

    def plot_manual_data(self):
        if self.time_data is None:
            return

        self.update_etv_unit_scaling()
        self.ax_etv.clear()

        # Plot 2: Genuine ETV Diagram (O-C vs Epoch E)
        if self.epoch_results:
            for m in self.epoch_results:
                if m['type'] == 'Min I' and not self.param_vars["min1_active"].get():
                    continue
                if m['type'] == 'Min II' and not self.param_vars["min2_active"].get():
                    continue

                col = 'blue' if m['type'] == 'Min I' else 'red'
                oc_scaled = m['oc'] * self.etv_scale_factor
                err_scaled = m['err'] * self.etv_scale_factor

                if self.show_errorbars_etv:
                    self.ax_etv.errorbar(
                        m['epoch'], oc_scaled, yerr=err_scaled,
                        fmt='o', color=col, ecolor='gray', capsize=3, markersize=5
                    )
                else:
                    self.ax_etv.plot(
                        m['epoch'], oc_scaled, 'o', color=col, markersize=5
                    )

        self.ax_etv.axhline(0, color='black', linestyle='--', alpha=0.7)
        self.ax_etv.set_xlabel("Epoch / Cycle Number (E)", fontsize=10)
        self.ax_etv.set_ylabel(f"O - C ({self.etv_unit_label})", fontsize=10)
        self.ax_etv.set_title("Eclipse Timing Variations (ETV / O-C Diagram)", fontsize=11, fontweight="bold")
        self.ax_etv.grid(True, linestyle='--', alpha=0.5)

        if self.show_legend_etv and self.epoch_results:
            self.ax_etv.legend(["O-C = 0 Line"], loc="upper right", fontsize=8)

        self.fig_etv.tight_layout()
        self.canvas_etv.draw()

        self.update_zoom_plot()

    def update_zoom_plot(self):
        """Plot 3: Per-Epoch Local Fit Inspection with High Contrast & Independent Model Baselines"""
        if self.time_data is None:
            return

        t0_in = parse_float(self.param_vars["T0"]["val"].get())
        p = parse_float(self.param_vars["P"]["val"].get())
        d1 = parse_float(self.param_vars["depth1"]["val"].get())
        d2 = parse_float(self.param_vars["depth2"]["val"].get())
        w1 = parse_float(self.param_vars["width1"]["val"].get())
        w2 = parse_float(self.param_vars["width2"]["val"].get())
        b1 = parse_float(self.param_vars["baseline1"]["val"].get(), 1.0)
        b2 = parse_float(self.param_vars["baseline2"]["val"].get(), 1.0)
        win = parse_float(self.param_vars["window"]["val"].get())
        min_pts = int(parse_float(self.param_vars["min_points"]["val"].get(), 5))

        t0 = t0_in
        self.ax_zoom.clear()
        idx = self.selected_epoch_idx.get()

        if idx >= len(self.detected_epochs):
            idx = 0

        label_text, m_data, ecl_type = self.detected_epochs[idx]
        self.lbl_epoch_info.config(text=f"Selection: {label_text}")

        if m_data is None:
            # Mode 0: Folded Overlaid Mode
            dt_line = np.linspace(-win if win > 0 else -0.02, win if win > 0 else 0.02, 400)

            if p > 0 and t0 > 0:
                # Background points with low opacity
                if self.param_vars["min1_active"].get():
                    e1 = np.round((self.time_data - t0) / p)
                    valid_t1, valid_f1, valid_e1 = [], [], []
                    for eq in np.unique(e1):
                        t_c = t0 + eq * p
                        sub_m = np.abs(self.time_data - t_c) <= win
                        if np.sum(sub_m) >= min_pts:
                            dt_sub = self.time_data[sub_m] - t_c
                            valid_t1.extend(dt_sub)
                            valid_f1.extend(self.flux_data[sub_m])
                            valid_e1.extend(self.err_data[sub_m])

                    if valid_t1:
                        self.ax_zoom.errorbar(
                            valid_t1, valid_f1, yerr=valid_e1, fmt='o',
                            color='#1E90FF', alpha=0.20, markersize=2.5,
                            label="Folded Min I", zorder=2
                        )

                if self.param_vars["min2_active"].get():
                    e2 = np.round((self.time_data - (t0 + 0.5 * p)) / p)
                    valid_t2, valid_f2, valid_e2 = [], [], []
                    for eq in np.unique(e2):
                        t_c = t0 + (eq + 0.5) * p
                        sub_m = np.abs(self.time_data - t_c) <= win
                        if np.sum(sub_m) >= min_pts:
                            dt_sub = self.time_data[sub_m] - t_c
                            valid_t2.extend(dt_sub)
                            valid_f2.extend(self.flux_data[sub_m])
                            valid_e2.extend(self.err_data[sub_m])

                    if valid_t2:
                        self.ax_zoom.errorbar(
                            valid_t2, valid_f2, yerr=valid_e2, fmt='o',
                            color='#FF4500', alpha=0.20, markersize=2.5,
                            label="Folded Min II", zorder=2
                        )

                # Front layer Model Fit Curves (zorder=10) using independent Width and Baseline for Min I & Min II
                if self.param_vars["min1_active"].get():
                    f_line1 = b1 - d1 * np.exp(-0.5 * (dt_line / np.maximum(w1, 1e-5)) ** 2)
                    self.ax_zoom.plot(dt_line, f_line1, color='#000080', lw=2.5, label="Model Min I", zorder=10)

                if self.param_vars["min2_active"].get():
                    f_line2 = b2 - d2 * np.exp(-0.5 * (dt_line / np.maximum(w2, 1e-5)) ** 2)
                    self.ax_zoom.plot(dt_line, f_line2, color='#8B0000', lw=2.5, label="Model Min II", zorder=10)

            self.ax_zoom.axvline(0.0, color='black', linestyle=':', label="Center Δt=0", zorder=5)
            self.ax_zoom.set_xlabel("Time Offset Δt (days)", fontsize=10)
            self.ax_zoom.set_title("Folded Minimum Zoom (Overlaid)", fontsize=11, fontweight="bold")

        else:
            # Mode 1: Individual Single Epoch Inspection
            col = 'blue' if ecl_type == "Min I" else 'red'
            t_sub = m_data['data_t']
            f_sub = m_data['data_f']
            e_sub = m_data['data_e']
            t_obs = m_data['t_obs']
            t_calc = m_data['t_calc']
            oc_val = m_data['oc']

            if len(t_sub) > 0:
                self.ax_zoom.errorbar(t_sub, f_sub, yerr=e_sub, fmt='o', color=col, ecolor='gray', alpha=0.5, label=f"Data ({label_text})", zorder=2)

            t_line = np.linspace(t_calc - win, t_calc + win, 400)
            f_line = m_data['b_fit'] - m_data['d_fit'] * np.exp(-0.5 * ((t_line - t_obs) / np.maximum(m_data['w_fit'], 1e-5)) ** 2)
            self.ax_zoom.plot(t_line, f_line, color='black', lw=2.5, label="Gaussian Fit", zorder=10)

            self.ax_zoom.axvline(t_calc, color=col, linestyle='--', lw=1.5, label=f"T_calc: {t_calc:.6f}", zorder=5)
            self.ax_zoom.axvline(t_obs, color='black', linestyle='-', lw=1.5, label=f"T_obs: {t_obs:.6f}", zorder=5)

            self.ax_zoom.set_xlabel("Time (BJD)", fontsize=10)
            self.ax_zoom.set_title(f"Single Epoch Zoom ({label_text}) | O-C = {oc_val:+.6f} d", fontsize=11, fontweight="bold")

        self.ax_zoom.set_ylabel("Normalized Flux", fontsize=10)
        self.ax_zoom.grid(True, linestyle='--', alpha=0.5)

        if self.show_legend_zoom:
            self.ax_zoom.legend(fontsize=8, loc="lower right")

        self.fig_zoom.tight_layout()
        self.canvas_zoom.draw()

    # Slider Callbacks
    def on_slider_move(self, val):
        self.selected_epoch_idx.set(int(float(val)))
        self.update_zoom_plot()

    def prev_epoch(self):
        curr = self.selected_epoch_idx.get()
        if curr > 0:
            self.selected_epoch_idx.set(curr - 1)
            self.slider_epoch.set(curr - 1)
            self.update_zoom_plot()

    def next_epoch(self):
        curr = self.selected_epoch_idx.get()
        if curr < len(self.detected_epochs) - 1:
            self.selected_epoch_idx.set(curr + 1)
            self.slider_epoch.set(curr + 1)
            self.update_zoom_plot()

    # ------------------- EXPORT DATA (.DAT) & SUMMARY (.TXT) -------------------

    def export_etv_data(self):
        """Exports ETV analysis results into a clean, aligned .dat file."""
        if not self.epoch_results:
            messagebox.showwarning("Warning", "No ETV calculation results available to export!")
            return

        self.update_etv_unit_scaling()
        sys_name = self.ent_sysname.get().strip() or "ETV_Data"
        default_file = f"{sys_name}_ETV.dat"

        path = filedialog.asksaveasfilename(
            initialdir=self.get_initial_dir(),
            initialfile=default_file,
            defaultextension=".dat",
            filetypes=[("DAT Data Files", "*.dat"), ("Text Files", "*.txt"), ("All Files", "*.*")]
        )

        if path:
            try:
                with open(path, "w") as f:
                    f.write(f"# System: {sys_name}\n")
                    hdr_cycle = "# Cycle_Number"
                    hdr_oc = f"O-C ({self.etv_unit_label})"
                    hdr_err = f"Error ({self.etv_unit_label})"
                    hdr_type = "Type"
                    f.write(f"{hdr_cycle:<16}\t{hdr_oc:<20}\t{hdr_err:<20}\t{hdr_type}\n")

                    for m in self.epoch_results:
                        oc_s = m['oc'] * self.etv_scale_factor
                        err_s = m['err'] * self.etv_scale_factor

                        ep_val = m['epoch']
                        if abs(ep_val - round(ep_val)) < 1e-5:
                            ep_str = f"{int(round(ep_val))}"
                        else:
                            ep_str = f"{ep_val:.1f}"

                        f.write(f"{ep_str:<16}\t{oc_s:<20.8f}\t{err_s:<20.8f}\t{m['type']}\n")

                messagebox.showinfo("Exported", f"ETV data exported successfully to {os.path.basename(path)}")
            except Exception as e:
                messagebox.showerror("Export Error", f"Failed to export ETV data:\n{str(e)}")

    def export_results(self):
        path = filedialog.asksaveasfilename(
            initialdir=self.get_initial_dir(),
            defaultextension=".txt",
            filetypes=[("Text File", "*.txt"), ("All Files", "*.*")]
        )
        if path:
            try:
                with open(path, "w") as f:
                    f.write("=== ETV.py Gaussian Timing Output ===\n")
                    f.write(self.txt_results.get("1.0", tk.END))
                messagebox.showinfo("Exported", f"Results saved to {os.path.basename(path)}")
            except Exception as e:
                messagebox.showerror("Export Error", f"Failed to save summary:\n{str(e)}")


if __name__ == "__main__":
    root = tk.Tk()
    app = ETVAnalyzerApp(root)
    root.mainloop()
