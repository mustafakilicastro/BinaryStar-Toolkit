import os
import glob
import zipfile
import math
import json
import tkinter as tk
from tkinter import ttk, messagebox, filedialog
import matplotlib.pyplot as plt
import matplotlib.patheffects as path_effects
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk

# Standard Matplotlib configuration
plt.style.use('default')

class ToolTip:
    """Hover Tooltip helper to display ZIP & file info on mouse enter."""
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
            tw, text=self.text, justify='left',
            background="#ffffd0", foreground="#000000", relief='solid', borderwidth=1,
            font=("Consolas", 8, "normal"), padx=6, pady=4
        )
        label.pack(ipadx=1)

    def hide_tip(self, event=None):
        tw = self.tip_window
        self.tip_window = None
        if tw:
            tw.destroy()


class ChecklistFrame(ttk.Frame):
    """Scrollable checkbutton list widget replacing standard Listbox with Hover Tooltips."""
    def __init__(self, parent, bg="#ffffff", on_toggle=None):
        super().__init__(parent)
        self.on_toggle = on_toggle
        self.canvas = tk.Canvas(self, bg=bg, highlightthickness=1, highlightbackground="#cccccc", bd=0)
        self.scrollbar = ttk.Scrollbar(self, orient="vertical", command=self.canvas.yview)
        self.scrollable_frame = ttk.Frame(self.canvas, style="TFrame")

        self.scrollable_frame.bind(
            "<Configure>",
            lambda e: self.canvas.configure(scrollregion=self.canvas.bbox("all"))
        )

        self.canvas_window = self.canvas.create_window((0, 0), window=self.scrollable_frame, anchor="nw")
        self.canvas.configure(yscrollcommand=self.scrollbar.set)

        self.canvas.bind('<Configure>', self._on_canvas_configure)

        self.canvas.pack(side="left", fill="both", expand=True)
        self.scrollbar.pack(side="right", fill="y")

        self.items = [] # Stores dicts: {'text': str, 'path': str, 'var': BooleanVar, 'chk': Checkbutton}

    def _on_canvas_configure(self, event):
        self.canvas.itemconfig(self.canvas_window, width=event.width)

    def _handle_toggle(self):
        if self.on_toggle:
            self.on_toggle()

    def clear(self):
        for item in self.items:
            item['chk'].destroy()
        self.items.clear()

    def add_item(self, text, path, tooltip_text="", checked=True):
        var = tk.BooleanVar(value=checked)
        chk = tk.Checkbutton(
            self.scrollable_frame, text=text, variable=var,
            bg="#ffffff", fg="#000000", activebackground="#ffffff", activeforeground="#000000",
            font=("Consolas", 8), anchor="w", justify="left",
            command=self._handle_toggle
        )
        chk.pack(fill="x", anchor="w", padx=2, pady=1)
        
        if tooltip_text:
            ToolTip(chk, tooltip_text)

        self.items.append({'text': text, 'path': path, 'var': var, 'chk': chk})

    def get_checked_paths(self):
        return [item['path'] for item in self.items if item['var'].get()]

    def set_checked_states(self, checked_paths):
        for item in self.items:
            item['var'].set(item['path'] in checked_paths)
        self._handle_toggle()


class AstroApp(tk.Tk):
    def __init__(self):
        super().__init__()
        self.title("MIST GUI")
        self.geometry("1240x880")

        # Directory paths
        self.base_dir = os.path.dirname(os.path.abspath(__file__))
        self.data_dir = os.path.join(self.base_dir, "DATA")
        self.graph_dir = os.path.join(self.base_dir, "GRAPH")
        os.makedirs(self.graph_dir, exist_ok=True)

        # In-Memory Cache: unique_key -> text content of file
        self.file_contents = {}
        # File Metadata Dictionary: unique_key -> {'mass_str': ..., 'feh': ..., 'afe': ..., 'vcrit': ..., 'ages_str': ...}
        self.file_metadata = {}

        # Plot Control Variables
        self.var_show_evo = tk.BooleanVar(value=True)
        self.var_show_iso = tk.BooleanVar(value=True)

        # Phase Control Variables
        self.var_phase_prems = tk.BooleanVar(value=True) # Phase -1
        self.var_phase_ms = tk.BooleanVar(value=True)    # Phase 0
        self.var_phase_rgb = tk.BooleanVar(value=True)   # Phase 2
        self.var_phase_hb = tk.BooleanVar(value=True)    # Phase 3
        self.var_phase_agb = tk.BooleanVar(value=True)   # Phase 4 & 5
        self.var_phase_pnwd = tk.BooleanVar(value=True)  # Phase 6

        # Standard Theme Configuration
        self._setup_standard_theme()

        # Notebook (Main Container & Tab Management)
        self.notebook = ttk.Notebook(self, style="TNotebook")
        self.notebook.pack(fill="both", expand=True, padx=5, pady=5)

        # Right Block Header: System Name placed on the top-right of the tab bar
        sys_name_frame = ttk.Frame(self.notebook, style="TFrame")
        sys_name_frame.place(relx=1.0, x=-8, y=3, anchor="ne")

        ttk.Label(sys_name_frame, text="System Name:", font=("Consolas", 10, "bold"), foreground="#005a9e").pack(side=tk.LEFT, padx=(0, 6))
        self.entry_sys_name = self._create_custom_entry(sys_name_frame)
        self.entry_sys_name.pack(side=tk.LEFT, padx=(0, 2))
        self.entry_sys_name.insert(0, "KIC 9881258")
        self.entry_sys_name.config(width=16)

        # Tab Frames
        self.tab_system = ttk.Frame(self.notebook, style="TFrame")
        self.tab_hr = ttk.Frame(self.notebook, style="TFrame")
        self.tab_kiel = ttk.Frame(self.notebook, style="TFrame")
        self.tab_mr = ttk.Frame(self.notebook, style="TFrame")

        self.notebook.add(self.tab_system, text="System")
        self.notebook.add(self.tab_hr, text="HR")
        self.notebook.add(self.tab_kiel, text="Kiel")
        self.notebook.add(self.tab_mr, text="M-R")

        self.entries = {}
        self.param_labels = {}

        self.create_system_tab()
        self.create_hr_tab()
        self.create_kiel_tab()
        self.create_mr_tab()

        # Initial Auto-Scan of DATA directory
        self.check_and_process_data()

    def _setup_standard_theme(self):
        style = ttk.Style()
        style.theme_use("default")

        bg_std = "#f0f0f0"
        bg_panel = "#ffffff"
        fg_dark = "#000000"
        accent = "#007acc"

        self.configure(bg=bg_std)
        style.configure(".", background=bg_std, foreground=fg_dark)
        style.configure("TFrame", background=bg_std)
        style.configure("TNotebook", background=bg_std, borderwidth=0)
        
        # Uniform Tab Sizing
        style.configure("TNotebook.Tab", background="#e1e1e1", foreground=fg_dark, padding=[24, 6], font=("Consolas", 10, "bold"))
        style.map("TNotebook.Tab", background=[("selected", accent)], foreground=[("selected", "#ffffff")])

        style.configure("TLabelframe", background=bg_panel, bordercolor="#cccccc", relief="solid", borderwidth=1)
        style.configure("TLabelframe.Label", background=bg_panel, foreground="#005a9e", font=("Consolas", 10, "bold"))
        style.configure("TLabel", background=bg_panel, foreground=fg_dark, font=("Consolas", 9))

        style.configure("TButton", background="#e1e1e1", foreground=fg_dark, borderwidth=1, focuscolor="none", font=("Consolas", 9, "bold"))
        style.map("TButton", background=[("active", accent), ("hover", accent)], foreground=[("active", "#ffffff")])

    def create_system_tab(self):
        self.tab_system.columnconfigure(0, weight=1)
        self.tab_system.columnconfigure(1, weight=1)
        
        # Grid Row Configuration
        self.tab_system.rowconfigure(0, weight=3)  # Primary & Secondary Star Box
        self.tab_system.rowconfigure(1, weight=0)  # Buttons
        self.tab_system.rowconfigure(2, weight=2)  # File Lists
        self.tab_system.rowconfigure(3, weight=0)  # Evolution Track Phase Control
        self.tab_system.rowconfigure(4, weight=0)  # Parameters

        # 1. Primary Star (Left) & Secondary Star (Right)
        primary_box = ttk.LabelFrame(self.tab_system, text="Primary Star", padding=12)
        primary_box.grid(row=0, column=0, sticky="nsew", padx=5, pady=5)

        primary_params = [
            ("T1 [K]:", "T1"),
            ("log(L1 / L☉):", "logL1"),
            ("log(ρ1) [cgs]:", "logg1"),
            ("M1 [M☉]:", "M1"),
            ("R1 [R☉]:", "R1")
        ]
        self._build_input_rows(primary_box, primary_params)

        secondary_box = ttk.LabelFrame(self.tab_system, text="Secondary Star", padding=12)
        secondary_box.grid(row=0, column=1, sticky="nsew", padx=5, pady=5)

        secondary_params = [
            ("T2 [K]:", "T2"),
            ("log(L2 / L☉):", "logL2"),
            ("log(ρ2) [cgs]:", "logg2"),
            ("M2 [M☉]:", "M2"),
            ("R2 [R☉]:", "R2")
        ]
        self._build_input_rows(secondary_box, secondary_params)

        # 2. Buttons: Select File | Check Files | Load Project | Save (.mistgui)
        btn_frame = ttk.Frame(self.tab_system)
        btn_frame.grid(row=1, column=0, columnspan=2, sticky="ew", padx=5, pady=4)
        btn_frame.columnconfigure(0, weight=1)
        btn_frame.columnconfigure(1, weight=1)
        btn_frame.columnconfigure(2, weight=1)
        btn_frame.columnconfigure(3, weight=1)

        btn_select = ttk.Button(btn_frame, text="Select File", command=self.btn_action_select_file)
        btn_select.grid(row=0, column=0, sticky="ew", padx=(0, 2))

        btn_check = ttk.Button(btn_frame, text="Check Files", command=self.check_and_process_data)
        btn_check.grid(row=0, column=1, sticky="ew", padx=2)

        btn_load = ttk.Button(btn_frame, text="Load Project", command=self.btn_action_load)
        btn_load.grid(row=0, column=2, sticky="ew", padx=2)

        btn_save = ttk.Button(btn_frame, text="Save (.mistgui)", command=self.btn_action_save)
        btn_save.grid(row=0, column=3, sticky="ew", padx=(2, 0))

        # 3. Evolution Track Checklists & Isochrone Checklist
        box_evo = ttk.LabelFrame(self.tab_system, text="Evolution Track (MIST)", padding=5)
        box_evo.grid(row=2, column=0, sticky="nsew", padx=(5, 2), pady=4)

        chk_evo = self._create_custom_checkbutton(box_evo, "Show on Plot", self.var_show_evo)
        chk_evo.pack(anchor="w", padx=5, pady=(0, 2))

        evo_split_frame = ttk.Frame(box_evo, style="TFrame")
        evo_split_frame.pack(fill="both", expand=True)
        evo_split_frame.columnconfigure(0, weight=1)
        evo_split_frame.columnconfigure(1, weight=1)
        evo_split_frame.rowconfigure(0, weight=1)

        box_primary_track = ttk.LabelFrame(evo_split_frame, text="Primary Star Track", padding=3)
        box_primary_track.grid(row=0, column=0, sticky="nsew", padx=(0, 2))

        self.list_eep_primary = ChecklistFrame(box_primary_track, on_toggle=self.update_parameters_display)
        self.list_eep_primary.pack(fill="both", expand=True)

        box_secondary_track = ttk.LabelFrame(evo_split_frame, text="Secondary Star Track", padding=3)
        box_secondary_track.grid(row=0, column=1, sticky="nsew", padx=(2, 0))

        self.list_eep_secondary = ChecklistFrame(box_secondary_track, on_toggle=self.update_parameters_display)
        self.list_eep_secondary.pack(fill="both", expand=True)

        # Isochrone Frame (Right)
        box_iso = ttk.LabelFrame(self.tab_system, text="Isochrone (MIST)", padding=5)
        box_iso.grid(row=2, column=1, sticky="nsew", padx=(2, 5), pady=4)

        chk_iso = self._create_custom_checkbutton(box_iso, "Show on Plot", self.var_show_iso)
        chk_iso.pack(anchor="w", padx=5, pady=(0, 2))

        self.list_iso = ChecklistFrame(box_iso, on_toggle=self.update_parameters_display)
        self.list_iso.pack(fill="both", expand=True)

        # 4. Evolution Track Phase Control
        box_phase = ttk.LabelFrame(self.tab_system, text="Evolution Track Phase Control", padding=8)
        box_phase.grid(row=3, column=0, columnspan=2, sticky="nsew", padx=5, pady=4)

        phase_checks = [
            ("Pre-MS (Phase -1)", self.var_phase_prems),
            ("MS (Phase 0)", self.var_phase_ms),
            ("RGB (Phase 2)", self.var_phase_rgb),
            ("HB (Phase 3)", self.var_phase_hb),
            ("AGB (Phase 4,5)", self.var_phase_agb),
            ("PN+WD (Phase 6)", self.var_phase_pnwd)
        ]

        for idx, (p_text, p_var) in enumerate(phase_checks):
            box_phase.columnconfigure(idx, weight=1)
            chk = self._create_custom_checkbutton(box_phase, p_text, p_var)
            chk.grid(row=0, column=idx, sticky="w", padx=4)

        # 5. Parameters Section
        box_params = ttk.LabelFrame(self.tab_system, text="Parameters", padding=8)
        box_params.grid(row=4, column=0, columnspan=2, sticky="nsew", padx=5, pady=(4, 6))

        param_names = ["[Fe/H]", "[a/Fe]", "v/vcrit"]
        for idx, p_name in enumerate(param_names):
            box_params.columnconfigure(idx, weight=1)
            ttk.Label(box_params, text=p_name, font=("Consolas", 9, "bold"), foreground="#005a9e").grid(row=0, column=idx, sticky="n")
            lbl_val = ttk.Label(box_params, text="-", font=("Consolas", 9))
            lbl_val.grid(row=1, column=idx, sticky="n", pady=(2, 0))
            self.param_labels[p_name] = lbl_val

    def _create_custom_checkbutton(self, parent, text, variable):
        return tk.Checkbutton(
            parent,
            text=text,
            variable=variable,
            bg="#ffffff",
            fg="#000000",
            selectcolor="#ffffff",
            activebackground="#ffffff",
            activeforeground="#000000",
            font=("Consolas", 9, "bold"),
            bd=0
        )

    def _create_custom_entry(self, parent):
        return tk.Entry(
            parent, 
            bg="#ffffff", 
            fg="#000000", 
            insertbackground="black", 
            relief="solid", 
            bd=1,
            highlightthickness=1, 
            highlightbackground="#cccccc"
        )

    def _build_input_rows(self, parent, params):
        for idx, (label_text, key) in enumerate(params):
            parent.rowconfigure(idx, weight=1)
            ttk.Label(parent, text=label_text).grid(row=idx, column=0, sticky="w", padx=(5, 2), pady=4)
            entry_val = self._create_custom_entry(parent)
            entry_val.grid(row=idx, column=1, sticky="ew", padx=(0, 5), pady=4)
            self.entries[key] = entry_val

            ttk.Label(parent, text="+/- :").grid(row=idx, column=2, sticky="w", padx=(5, 2), pady=4)
            entry_err = self._create_custom_entry(parent)
            entry_err.grid(row=idx, column=3, sticky="ew", padx=(0, 5), pady=4)
            self.entries[f"{key}_err"] = entry_err

            parent.columnconfigure(1, weight=1)
            parent.columnconfigure(3, weight=1)

    # --- Header Metadata Parser from String Content ---

    def parse_content_metadata(self, text_content):
        """Parse initial_mass, [Fe/H], [a/Fe], v/vcrit, and ages directly from file string."""
        mass_str = ""
        feh = "-"
        afe = "-"
        vcrit = "-"
        ages = []

        lines = text_content.splitlines()
        header_lines = [l for l in lines if l.strip().startswith('#')]

        for i, line in enumerate(header_lines[:40]):
            clean = line.replace('#', '').strip()

            # Extract Initial Mass
            if 'initial_mass' in clean:
                parts = clean.split()
                for idx, p in enumerate(parts):
                    if 'initial_mass' in p and idx + 1 < len(parts):
                        try:
                            val = float(parts[idx+1])
                            mass_str = f"{val:.2f} M☉"
                        except ValueError: pass
                if not mass_str and i + 1 < len(header_lines):
                    next_parts = header_lines[i+1].replace('#', '').strip().split()
                    if next_parts:
                        try:
                            val = float(next_parts[0])
                            mass_str = f"{val:.2f} M☉"
                        except ValueError: pass

            # Extract key=val pairs
            if '=' in clean:
                for eq_part in clean.split(';'):
                    if '=' in eq_part:
                        k, v = eq_part.split('=', 1)
                        k = k.strip()
                        v_parts = v.strip().split()
                        v_val = v_parts[0] if v_parts else ""
                        if k in ['[Fe/H]', 'Fe/H', 'Fe_H', 'feh', '[Fe/H]init']:
                            feh = v_val
                        elif k in ['[a/Fe]', 'a/Fe', 'aFe', 'afe', '[a/Fe]init']:
                            afe = v_val
                        elif k in ['v/vcrit', 'v_vcrit', 'vcrit']:
                            vcrit = v_val

            # Table Header pairs
            keys = clean.split()
            if any(k in keys for k in ['Yinit', 'Zinit', '[Fe/H]', 'Fe/H', 'v/vcrit', 'v_vcrit']):
                if i + 1 < len(header_lines):
                    vals = header_lines[i+1].replace('#', '').strip().split()
                    if len(keys) == len(vals):
                        for k, v in zip(keys, vals):
                            if k in ['[Fe/H]', 'Fe/H', 'Fe_H', '[Fe/H]init', 'feh']:
                                feh = v
                            elif k in ['[a/Fe]', 'a/Fe', 'aFe', '[a/Fe]init', 'afe']:
                                afe = v
                            elif k in ['v/vcrit', 'v_vcrit', 'vcrit']:
                                vcrit = v

        # Fallback for EEP mass if missing
        if not mass_str:
            for i, line in enumerate(lines[:30]):
                if 'initial_mass' in line:
                    for next_line in lines[i+1:i+5]:
                        if next_line.strip().startswith('#'):
                            parts = next_line.replace('#', '').strip().split()
                            if parts:
                                try:
                                    val = float(parts[0])
                                    mass_str = f"{val:.2f} M☉"
                                    break
                                except ValueError: pass

        # Extract Ages for Isochrones
        for line in lines:
            line_s = line.strip()
            if not line_s or line_s.startswith('#'):
                continue
            parts = line_s.split()
            if len(parts) >= 2:
                try:
                    val = float(parts[1])
                    if 5.0 <= val <= 11.0:
                        gyr = 10 ** (val - 9.0)
                        age_str = f"{int(round(gyr))} Gyr" if abs(gyr - round(gyr)) < 0.05 else f"{gyr:.1f} Gyr"
                        if age_str not in ages:
                            ages.append(age_str)
                except ValueError:
                    pass

        return {
            'mass_str': mass_str,
            'feh': feh,
            'afe': afe,
            'vcrit': vcrit,
            'ages_str': ", ".join(ages) if ages else ""
        }

    # --- JKTABSDIM .txt File Parsing ---

    def btn_action_select_file(self):
        file_path = filedialog.askopenfilename(
            title="Select .txt Output File",
            filetypes=[("Text Files", "*.txt"), ("All Files", "*.*")]
        )
        if not file_path:
            return

        mapping = {
            "Mass 1": ("M1", "M1_err"),
            "Mass 2": ("M2", "M2_err"),
            "Radius 1": ("R1", "R1_err"),
            "Radius 2": ("R2", "R2_err"),
            "log(g1)": ("logg1", "logg1_err"),
            "log(g2)": ("logg2", "logg2_err"),
            "log(L) 1": ("logL1", "logL1_err"),
            "log(L) 2": ("logL2", "logL2_err"),
        }

        parsed_count = 0
        try:
            with open(file_path, 'r', encoding='utf-8', errors='ignore') as f:
                for line in f:
                    if "=" in line and "+/-" in line:
                        parts = line.split("=")
                        key_part = parts[0].strip()
                        val_part = parts[1].strip()

                        if key_part in mapping:
                            val_err_parts = val_part.split("+/-")
                            if len(val_err_parts) >= 2:
                                val_str = val_err_parts[0].strip().split()[0]
                                err_str = val_err_parts[1].strip().split()[0]
                                target_val_key, target_err_key = mapping[key_part]
                                
                                if target_val_key in self.entries:
                                    self.entries[target_val_key].delete(0, tk.END)
                                    self.entries[target_val_key].insert(0, val_str)
                                if target_err_key in self.entries:
                                    self.entries[target_err_key].delete(0, tk.END)
                                    self.entries[target_err_key].insert(0, err_str)
                                parsed_count += 1

            messagebox.showinfo("Data Imported", f"{parsed_count} parameters successfully loaded from file.\nYou can manually enter temperature values (T1, T2).")
        except Exception as e:
            messagebox.showerror("Error", f"An error occurred while reading the file:\n{e}")

    # --- Save & Load Project (.mistgui) ---

    def btn_action_save(self):
        sys_name_raw = self.entry_sys_name.get().strip() or "MIST_System"
        clean_sys_name = "".join(c for c in sys_name_raw if c.isalnum() or c in ('_', '-')).strip()
        if not clean_sys_name:
            clean_sys_name = "MIST_System"

        file_path = filedialog.asksaveasfilename(
            title="Save Project Data",
            initialfile=f"{clean_sys_name}.mistgui",
            defaultextension=".mistgui",
            filetypes=[("MIST GUI Files", "*.mistgui"), ("All Files", "*.*")]
        )
        if not file_path:
            return

        entries_data = {k: entry.get() for k, entry in self.entries.items()}
        data_to_save = {
            "system_name": self.entry_sys_name.get(),
            "entries": entries_data,
            "show_evo": self.var_show_evo.get(),
            "show_iso": self.var_show_iso.get(),
            "checked_eeps_primary": self.list_eep_primary.get_checked_paths(),
            "checked_eeps_secondary": self.list_eep_secondary.get_checked_paths(),
            "checked_isos": self.list_iso.get_checked_paths(),
            "phases": {
                "prems": self.var_phase_prems.get(),
                "ms": self.var_phase_ms.get(),
                "rgb": self.var_phase_rgb.get(),
                "hb": self.var_phase_hb.get(),
                "agb": self.var_phase_agb.get(),
                "pnwd": self.var_phase_pnwd.get()
            }
        }

        try:
            with open(file_path, 'w', encoding='utf-8') as f:
                json.dump(data_to_save, f, indent=4, ensure_ascii=False)
            messagebox.showinfo("Project Saved", f"Project state successfully saved to:\n{file_path}")
        except Exception as e:
            messagebox.showerror("Save Error", f"An error occurred while saving project:\n{e}")

    def btn_action_load(self):
        file_path = filedialog.askopenfilename(
            title="Load Project Data",
            filetypes=[("MIST GUI Files", "*.mistgui"), ("All Files", "*.*")]
        )
        if not file_path:
            return

        try:
            with open(file_path, 'r', encoding='utf-8') as f:
                data = json.load(f)

            if "system_name" in data:
                self.entry_sys_name.delete(0, tk.END)
                self.entry_sys_name.insert(0, data["system_name"])

            if "entries" in data:
                for k, val in data["entries"].items():
                    if k in self.entries:
                        self.entries[k].delete(0, tk.END)
                        self.entries[k].insert(0, val)

            if "show_evo" in data:
                self.var_show_evo.set(data["show_evo"])
            if "show_iso" in data:
                self.var_show_iso.set(data["show_iso"])

            if "phases" in data:
                ph = data["phases"]
                if "prems" in ph: self.var_phase_prems.set(ph["prems"])
                if "ms" in ph: self.var_phase_ms.set(ph["ms"])
                if "rgb" in ph: self.var_phase_rgb.set(ph["rgb"])
                if "hb" in ph: self.var_phase_hb.set(ph["hb"])
                if "agb" in ph: self.var_phase_agb.set(ph["agb"])
                if "pnwd" in ph: self.var_phase_pnwd.set(ph["pnwd"])

            self.check_and_process_data()

            if "checked_eeps_primary" in data:
                self.list_eep_primary.set_checked_states(data["checked_eeps_primary"])
            if "checked_eeps_secondary" in data:
                self.list_eep_secondary.set_checked_states(data["checked_eeps_secondary"])
            if "checked_isos" in data:
                self.list_iso.set_checked_states(data["checked_isos"])

            messagebox.showinfo("Project Loaded", "Project data loaded successfully.")
        except Exception as e:
            messagebox.showerror("Load Error", f"An error occurred while loading project:\n{e}")

    # --- DATA Directory Processing (ZIP In-Memory Reading & Hover Tooltip Generation) ---

    def update_parameters_display(self):
        """Update [Fe/H], [a/Fe], v/vcrit labels dynamically based on currently checked files."""
        active_keys = []
        active_keys.extend(self.list_eep_primary.get_checked_paths())
        active_keys.extend(self.list_eep_secondary.get_checked_paths())
        active_keys.extend(self.list_iso.get_checked_paths())

        fehs, afes, vcrits = [], [], []
        for key in active_keys:
            meta = self.file_metadata.get(key)
            if meta:
                if meta['feh'] != '-' and meta['feh'] not in fehs:
                    fehs.append(meta['feh'])
                if meta['afe'] != '-' and meta['afe'] not in afes:
                    afes.append(meta['afe'])
                if meta['vcrit'] != '-' and meta['vcrit'] not in vcrits:
                    vcrits.append(meta['vcrit'])

        self.param_labels["[Fe/H]"].config(text=", ".join(fehs) if fehs else "-")
        self.param_labels["[a/Fe]"].config(text=", ".join(afes) if afes else "-")
        self.param_labels["v/vcrit"].config(text=", ".join(vcrits) if vcrits else "-")

    def check_and_process_data(self):
        if not os.path.exists(self.data_dir):
            return

        # Clean up any loose unzipped files in DATA directory
        for ext in ['*.eep', '*.dat', '*.iso']:
            for loose_file in glob.glob(os.path.join(self.data_dir, ext)):
                try:
                    os.remove(loose_file)
                except Exception as e:
                    print(f"Cleanup error ({loose_file}): {e}")

        self.list_eep_primary.clear()
        self.list_eep_secondary.clear()
        self.list_iso.clear()
        self.file_contents.clear()
        self.file_metadata.clear()

        found_eeps = []
        found_isos = []

        zip_files = sorted(glob.glob(os.path.join(self.data_dir, "*.zip")))
        for zpath in zip_files:
            zfilename = os.path.basename(zpath)
            try:
                with zipfile.ZipFile(zpath, 'r') as zip_ref:
                    for member in sorted(zip_ref.namelist()):
                        if member.endswith('.eep') or member.endswith('.dat') or member.endswith('.iso'):
                            unique_key = f"{zpath}::{member}"
                            try:
                                content_bytes = zip_ref.read(member)
                                text_content = content_bytes.decode('utf-8', errors='ignore')
                                self.file_contents[unique_key] = text_content

                                meta = self.parse_content_metadata(text_content)
                                self.file_metadata[unique_key] = meta

                                tooltip_str = f"ZIP Arşivi: {zfilename}\nDosya: {member}"

                                if member.endswith('.eep'):
                                    lbl_parts = []
                                    if meta['mass_str']: lbl_parts.append(meta['mass_str'])
                                    if meta['feh'] != '-': lbl_parts.append(f"([Fe/H]={meta['feh']})")
                                    
                                    display_str = "  ".join(lbl_parts) if lbl_parts else member
                                    found_eeps.append((display_str, unique_key, tooltip_str))

                                elif member.endswith('.dat') or member.endswith('.iso'):
                                    iso_lbl = ""
                                    if meta['feh'] != '-': iso_lbl = f"[Fe/H]={meta['feh']}"
                                    if meta['ages_str']:
                                        iso_lbl = f"{iso_lbl}  ->  {meta['ages_str']}" if iso_lbl else meta['ages_str']
                                    
                                    display_str = iso_lbl if iso_lbl else member
                                    found_isos.append((display_str, unique_key, tooltip_str))

                            except Exception as ex:
                                print(f"Error reading zip member ({member}): {ex}")
            except Exception as e:
                print(f"Zip open error ({zpath}): {e}")

        for display_str, key, tooltip_str in found_eeps:
            self.list_eep_primary.add_item(display_str, key, tooltip_text=tooltip_str, checked=True)
            self.list_eep_secondary.add_item(display_str, key, tooltip_text=tooltip_str, checked=True)

        for display_str, key, tooltip_str in found_isos:
            self.list_iso.add_item(display_str, key, tooltip_text=tooltip_str, checked=True)

        self.update_parameters_display()

    # --- Data Parsing & Phase Filtering ---

    def get_allowed_phases(self):
        allowed = set()
        if self.var_phase_prems.get():
            allowed.add(-1)
        if self.var_phase_ms.get():
            allowed.add(0)
        if self.var_phase_rgb.get():
            allowed.add(2)
        if self.var_phase_hb.get():
            allowed.add(3)
        if self.var_phase_agb.get():
            allowed.update([4, 5])
        if self.var_phase_pnwd.get():
            allowed.add(6)
        return allowed

    def read_eep_tracks_by_paths(self, target_keys):
        """Read EEP files directly from in-memory string cache."""
        tracks = []
        allowed_phases = self.get_allowed_phases()

        for key in target_keys:
            text_content = self.file_contents.get(key)
            if not text_content:
                continue
            meta = self.file_metadata.get(key, {})
            records = []
            try:
                for line in text_content.splitlines():
                    line_s = line.strip()
                    if not line_s or line_s.startswith('#'):
                        continue
                    parts = line_s.split()
                    if len(parts) >= 15:
                        try:
                            ph_val = int(round(float(parts[-1])))
                            if ph_val in allowed_phases:
                                m_val = float(parts[1])      # Col 2
                                logL_val = float(parts[6])   # Col 7
                                logT_val = float(parts[11])  # Col 12
                                logR_val = float(parts[13])  # Col 14
                                logg_val = float(parts[14])  # Col 15
                                records.append({
                                    'mass': m_val, 'logL': logL_val, 'logTeff': logT_val,
                                    'logR': logR_val, 'logg': logg_val, 'phase': ph_val
                                })
                        except ValueError:
                            continue
            except Exception as e:
                print(f"EEP read error ({key}): {e}")
            
            if records:
                tracks.append({'mass_str': meta.get('mass_str', ''), 'feh': meta.get('feh', '-'), 'records': records})
        return tracks

    def read_iso_curves(self):
        """Read Isochrone curves directly from in-memory string cache."""
        curves = []
        allowed_phases = self.get_allowed_phases()
        target_keys = self.list_iso.get_checked_paths()

        for key in target_keys:
            text_content = self.file_contents.get(key)
            if not text_content:
                continue
            meta = self.file_metadata.get(key, {})
            try:
                current_curve = []
                current_age_str = ""
                for line in text_content.splitlines():
                    line_s = line.strip()
                    if not line_s or line_s.startswith('#'):
                        if len(current_curve) > 1:
                            curves.append({'age_str': current_age_str, 'feh': meta.get('feh', '-'), 'points': current_curve})
                        current_curve = []
                        continue
                    
                    parts = line_s.split()
                    if len(parts) >= 17:
                        try:
                            log_age = float(parts[1])
                            gyr = 10 ** (log_age - 9.0)
                            age_str = f"{int(round(gyr))} Gyr" if abs(gyr - round(gyr)) < 0.05 else f"{gyr:.1f} Gyr"
                            
                            ph_val = int(round(float(parts[-1])))
                            if ph_val in allowed_phases:
                                m_val = float(parts[3])      # Col 4
                                logL_val = float(parts[8])   # Col 9
                                logT_val = float(parts[13])  # Col 14
                                logR_val = float(parts[15])  # Col 16
                                logg_val = float(parts[16])  # Col 17
                                current_curve.append({
                                    'mass': m_val, 'logL': logL_val, 'logTeff': logT_val,
                                    'logR': logR_val, 'logg': logg_val, 'phase': ph_val
                                })
                                current_age_str = age_str
                            else:
                                if len(current_curve) > 1:
                                    curves.append({'age_str': current_age_str, 'feh': meta.get('feh', '-'), 'points': current_curve})
                                current_curve = []
                        except ValueError:
                            if len(current_curve) > 1:
                                curves.append({'age_str': current_age_str, 'feh': meta.get('feh', '-'), 'points': current_curve})
                            current_curve = []
                if len(current_curve) > 1:
                    curves.append({'age_str': current_age_str, 'feh': meta.get('feh', '-'), 'points': current_curve})
            except Exception as e:
                print(f"ISO read error ({key}): {e}")
        return curves

    # --- Calculate Log Values and Uncertainties ---

    def get_star_data(self):
        vals = {}
        for key, entry in self.entries.items():
            v = entry.get().strip()
            try:
                vals[key] = float(v) if v else None
            except ValueError:
                vals[key] = None

        def calc_log_and_err(value, err):
            if value is None or value <= 0:
                return None, 0.0
            log_val = math.log10(value)
            if err is not None and err > 0:
                log_err = math.log10(value + err) - log_val
            else:
                log_err = 0.0
            return log_val, log_err

        logT1, err_logT1 = calc_log_and_err(vals.get("T1"), vals.get("T1_err"))
        logR1, err_logR1 = calc_log_and_err(vals.get("R1"), vals.get("R1_err"))

        logT2, err_logT2 = calc_log_and_err(vals.get("T2"), vals.get("T2_err"))
        logR2, err_logR2 = calc_log_and_err(vals.get("R2"), vals.get("R2_err"))

        parsed = {
            "logT1": logT1, "err_logT1": err_logT1,
            "logL1": vals.get("logL1"), "err_logL1": vals.get("logL1_err") or 0.0,
            "logg1": vals.get("logg1"), "err_logg1": vals.get("logg1_err") or 0.0,
            "M1": vals.get("M1"), "err_M1": vals.get("M1_err") or 0.0,
            "logR1": logR1, "err_logR1": err_logR1,

            "logT2": logT2, "err_logT2": err_logT2,
            "logL2": vals.get("logL2"), "err_logL2": vals.get("logL2_err") or 0.0,
            "logg2": vals.get("logg2"), "err_logg2": vals.get("logg2_err") or 0.0,
            "M2": vals.get("M2"), "err_M2": vals.get("M2_err") or 0.0,
            "logR2": logR2, "err_logR2": err_logR2,
        }
        return parsed

    def _apply_figure_style(self, fig, ax):
        fig.patch.set_facecolor('#ffffff')
        ax.set_facecolor('#ffffff')
        for spine in ax.spines.values():
            spine.set_color('#333333')
        ax.tick_params(colors='#000000', which='both')
        ax.xaxis.label.set_color('#000000')
        ax.yaxis.label.set_color('#000000')
        ax.title.set_color('#005a9e')

    def _create_toolbar(self, canvas, parent):
        toolbar_frame = tk.Frame(parent, bg='#f0f0f0')
        toolbar_frame.pack(side=tk.TOP, fill=tk.X)
        toolbar = NavigationToolbar2Tk(canvas, toolbar_frame)
        toolbar.config(background='#f0f0f0')
        toolbar.update()
        return toolbar

    # --- Independent Plot Functions ---

    def create_hr_tab(self):
        self.fig_hr, self.ax_hr = plt.subplots(figsize=(6, 5))
        self._apply_figure_style(self.fig_hr, self.ax_hr)
        
        self.canvas_hr = FigureCanvasTkAgg(self.fig_hr, master=self.tab_hr)
        self.canvas_hr.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.toolbar_hr = self._create_toolbar(self.canvas_hr, self.tab_hr)

        plot_btn = ttk.Button(self.tab_hr, text="Plot", command=self.plot_hr)
        plot_btn.pack(side=tk.BOTTOM, pady=5)

    def plot_hr(self):
        self.update_parameters_display()
        star_data = self.get_star_data()
        self.ax_hr.clear()
        self._apply_figure_style(self.fig_hr, self.ax_hr)
        self.ax_hr.set_title("HR Diagram")
        self.ax_hr.set_xlabel("log(T_eff) [K]")
        self.ax_hr.set_ylabel("log(L / L☉)")
        self.ax_hr.grid(True, linestyle="--", alpha=0.3, color="#888888")

        x_coords, y_coords = [], []

        if self.var_show_evo.get():
            # Primary Tracks
            p_paths = self.list_eep_primary.get_checked_paths()
            p_tracks = self.read_eep_tracks_by_paths(p_paths)
            for idx, trk in enumerate(p_tracks):
                recs = trk['records']
                xs = [r['logTeff'] for r in recs]
                ys = [r['logL'] for r in recs]
                x_coords.extend(xs)
                y_coords.extend(ys)
                color = '#0088cc' if idx == 0 else '#00aaff'
                self.ax_hr.plot(xs, ys, 'o', color=color, markersize=2, alpha=0.5, linestyle='None', zorder=2)
                if recs and trk['mass_str']:
                    lbl = f" {trk['mass_str']}"
                    end_pt = recs[-1]
                    self.ax_hr.text(
                        end_pt['logTeff'], end_pt['logL'], lbl,
                        fontsize=8, fontweight='bold', color='#006699',
                        path_effects=[path_effects.withStroke(linewidth=2.5, foreground='white')], zorder=5
                    )

            # Secondary Tracks
            s_paths = self.list_eep_secondary.get_checked_paths()
            s_tracks = self.read_eep_tracks_by_paths(s_paths)
            for idx, trk in enumerate(s_tracks):
                recs = trk['records']
                xs = [r['logTeff'] for r in recs]
                ys = [r['logL'] for r in recs]
                x_coords.extend(xs)
                y_coords.extend(ys)
                color = '#ff6600' if idx == 0 else '#f4511e'
                self.ax_hr.plot(xs, ys, 'o', color=color, markersize=2, alpha=0.5, linestyle='None', zorder=2)
                if recs and trk['mass_str']:
                    lbl = f" {trk['mass_str']}"
                    end_pt = recs[-1]
                    self.ax_hr.text(
                        end_pt['logTeff'], end_pt['logL'], lbl,
                        fontsize=8, fontweight='bold', color='#cc5200',
                        path_effects=[path_effects.withStroke(linewidth=2.5, foreground='white')], zorder=5
                    )

        # Star Points
        has_star = False
        if star_data["logT1"] is not None and star_data["logL1"] is not None:
            err_x = star_data["err_logT1"] or 0.0
            err_y = star_data["err_logL1"] or 0.0
            x_coords.extend([star_data["logT1"] - err_x, star_data["logT1"] + err_x])
            y_coords.extend([star_data["logL1"] - err_y, star_data["logL1"] + err_y])
            self.ax_hr.errorbar(
                star_data["logT1"], star_data["logL1"],
                xerr=star_data["err_logT1"], yerr=star_data["err_logL1"],
                fmt='s', color='#0000cc', ecolor='#0000cc', elinewidth=1.4, capsize=3, capthick=1.4,
                ms=8, label="Primary Star", zorder=10
            )
            has_star = True

        if star_data["logT2"] is not None and star_data["logL2"] is not None:
            err_x = star_data["err_logT2"] or 0.0
            err_y = star_data["err_logL2"] or 0.0
            x_coords.extend([star_data["logT2"] - err_x, star_data["logT2"] + err_x])
            y_coords.extend([star_data["logL2"] - err_y, star_data["logL2"] + err_y])
            self.ax_hr.errorbar(
                star_data["logT2"], star_data["logL2"],
                xerr=star_data["err_logT2"], yerr=star_data["err_logL2"],
                fmt='s', color='#cc0000', ecolor='#cc0000', elinewidth=1.4, capsize=3, capthick=1.4,
                ms=8, label="Secondary Star", zorder=10
            )
            has_star = True

        # Viewport Window
        if x_coords and y_coords:
            min_x, max_x = min(x_coords), max(x_coords)
            min_y, max_y = min(y_coords), max(y_coords)
            dx = (max_x - min_x) * 0.08 if max_x != min_x else 0.05
            dy = (max_y - min_y) * 0.08 if max_y != min_y else 0.05
            
            view_xlim = (max_x + dx, min_x - dx) # Inverted T_eff
            view_ylim = (min_y - dy, max_y + dy)
        else:
            view_xlim, view_ylim = None, None

        # Isochrones & Gyr Text
        if self.var_show_iso.get():
            iso_curves = self.read_iso_curves()
            for idx, curve in enumerate(iso_curves):
                pts = curve['points']
                xs = [p['logTeff'] for p in pts]
                ys = [p['logL'] for p in pts]
                self.ax_hr.plot(xs, ys, color='#555555', linestyle='--', linewidth=1.2, alpha=0.8, zorder=3)
                
                if pts and curve['age_str'] and view_xlim and view_ylim:
                    vis_pts = [p for p in pts if min(view_xlim) <= p['logTeff'] <= max(view_xlim) and view_ylim[0] <= p['logL'] <= view_ylim[1]]
                    if vis_pts:
                        offset_ratio = 0.25 + ((idx * 0.2) % 0.5)
                        target_idx = int(len(vis_pts) * offset_ratio)
                        target_pt = vis_pts[min(target_idx, len(vis_pts)-1)]
                    else:
                        target_pt = pts[len(pts)//2]

                    lbl_iso = f" {curve['age_str']}"

                    self.ax_hr.text(
                        target_pt['logTeff'], target_pt['logL'], lbl_iso,
                        fontsize=8.5, fontstyle='italic', fontweight='bold', color='#333333',
                        path_effects=[path_effects.withStroke(linewidth=3.0, foreground='white')], zorder=6
                    )

        if view_xlim and view_ylim:
            self.ax_hr.set_xlim(view_xlim)
            self.ax_hr.set_ylim(view_ylim)
        else:
            self.ax_hr.relim()
            self.ax_hr.autoscale_view()
            if not self.ax_hr.xaxis_inverted():
                self.ax_hr.invert_xaxis()

        # Add unified [Fe/H] entry to Legend if available
        feh_text = self.param_labels["[Fe/H]"].cget("text")
        if feh_text and feh_text != "-":
            self.ax_hr.plot([], [], 'none', label=f"[Fe/H] = {feh_text}")

        if has_star or self.var_show_evo.get() or self.var_show_iso.get():
            self.ax_hr.legend(facecolor='#ffffff', edgecolor='#cccccc', labelcolor='#000000', fontsize='small')

        self.canvas_hr.draw()

    def create_kiel_tab(self):
        self.fig_kiel, self.ax_kiel = plt.subplots(figsize=(6, 5))
        self._apply_figure_style(self.fig_kiel, self.ax_kiel)
        
        self.canvas_kiel = FigureCanvasTkAgg(self.fig_kiel, master=self.tab_kiel)
        self.canvas_kiel.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.toolbar_kiel = self._create_toolbar(self.canvas_kiel, self.tab_kiel)

        plot_btn = ttk.Button(self.tab_kiel, text="Plot", command=self.plot_kiel)
        plot_btn.pack(side=tk.BOTTOM, pady=5)

    def plot_kiel(self):
        self.update_parameters_display()
        star_data = self.get_star_data()
        self.ax_kiel.clear()
        self._apply_figure_style(self.fig_kiel, self.ax_kiel)
        self.ax_kiel.set_title("Kiel Diagram")
        self.ax_kiel.set_xlabel("log(T_eff) [K]")
        self.ax_kiel.set_ylabel("log(ρ) [cgs]")
        self.ax_kiel.grid(True, linestyle="--", alpha=0.3, color="#888888")

        x_coords, y_coords = [], []

        if self.var_show_evo.get():
            # Primary Tracks
            p_paths = self.list_eep_primary.get_checked_paths()
            p_tracks = self.read_eep_tracks_by_paths(p_paths)
            for idx, trk in enumerate(p_tracks):
                recs = trk['records']
                xs = [r['logTeff'] for r in recs]
                ys = [r['logg'] for r in recs]
                x_coords.extend(xs)
                y_coords.extend(ys)
                color = '#0088cc' if idx == 0 else '#00aaff'
                self.ax_kiel.plot(xs, ys, 'o', color=color, markersize=2, alpha=0.5, linestyle='None', zorder=2)
                if recs and trk['mass_str']:
                    lbl = f" {trk['mass_str']}"
                    end_pt = recs[-1]
                    self.ax_kiel.text(
                        end_pt['logTeff'], end_pt['logg'], lbl,
                        fontsize=8, fontweight='bold', color='#006699',
                        path_effects=[path_effects.withStroke(linewidth=2.5, foreground='white')], zorder=5
                    )

            # Secondary Tracks
            s_paths = self.list_eep_secondary.get_checked_paths()
            s_tracks = self.read_eep_tracks_by_paths(s_paths)
            for idx, trk in enumerate(s_tracks):
                recs = trk['records']
                xs = [r['logTeff'] for r in recs]
                ys = [r['logg'] for r in recs]
                x_coords.extend(xs)
                y_coords.extend(ys)
                color = '#ff6600' if idx == 0 else '#f4511e'
                self.ax_kiel.plot(xs, ys, 'o', color=color, markersize=2, alpha=0.5, linestyle='None', zorder=2)
                if recs and trk['mass_str']:
                    lbl = f" {trk['mass_str']}"
                    end_pt = recs[-1]
                    self.ax_kiel.text(
                        end_pt['logTeff'], end_pt['logg'], lbl,
                        fontsize=8, fontweight='bold', color='#cc5200',
                        path_effects=[path_effects.withStroke(linewidth=2.5, foreground='white')], zorder=5
                    )

        # Star Points
        has_star = False
        if star_data["logT1"] is not None and star_data["logg1"] is not None:
            err_x = star_data["err_logT1"] or 0.0
            err_y = star_data["err_logg1"] or 0.0
            x_coords.extend([star_data["logT1"] - err_x, star_data["logT1"] + err_x])
            y_coords.extend([star_data["logg1"] - err_y, star_data["logg1"] + err_y])
            self.ax_kiel.errorbar(
                star_data["logT1"], star_data["logg1"],
                xerr=star_data["err_logT1"], yerr=star_data["err_logg1"],
                fmt='s', color='#0000cc', ecolor='#0000cc', elinewidth=1.4, capsize=3, capthick=1.4,
                ms=8, label="Primary Star", zorder=10
            )
            has_star = True

        if star_data["logT2"] is not None and star_data["logg2"] is not None:
            err_x = star_data["err_logT2"] or 0.0
            err_y = star_data["err_logg2"] or 0.0
            x_coords.extend([star_data["logT2"] - err_x, star_data["logT2"] + err_x])
            y_coords.extend([star_data["logg2"] - err_y, star_data["logg2"] + err_y])
            self.ax_kiel.errorbar(
                star_data["logT2"], star_data["logg2"],
                xerr=star_data["err_logT2"], yerr=star_data["err_logg2"],
                fmt='s', color='#cc0000', ecolor='#cc0000', elinewidth=1.4, capsize=3, capthick=1.4,
                ms=8, label="Secondary Star", zorder=10
            )
            has_star = True

        # Viewport Window
        if x_coords and y_coords:
            min_x, max_x = min(x_coords), max(x_coords)
            min_y, max_y = min(y_coords), max(y_coords)
            dx = (max_x - min_x) * 0.08 if max_x != min_x else 0.05
            dy = (max_y - min_y) * 0.08 if max_y != min_y else 0.05
            
            view_xlim = (max_x + dx, min_x - dx) # Inverted T_eff
            view_ylim = (max_y + dy, min_y - dy) # Inverted logg
        else:
            view_xlim, view_ylim = None, None

        # Isochrones & Gyr Text
        if self.var_show_iso.get():
            iso_curves = self.read_iso_curves()
            for idx, curve in enumerate(iso_curves):
                pts = curve['points']
                xs = [p['logTeff'] for p in pts]
                ys = [p['logg'] for p in pts]
                self.ax_kiel.plot(xs, ys, color='#555555', linestyle='--', linewidth=1.2, alpha=0.8, zorder=3)
                
                if pts and curve['age_str'] and view_xlim and view_ylim:
                    vis_pts = [p for p in pts if min(view_xlim) <= p['logTeff'] <= max(view_xlim) and min(view_ylim) <= p['logg'] <= max(view_ylim)]
                    if vis_pts:
                        offset_ratio = 0.25 + ((idx * 0.2) % 0.5)
                        target_idx = int(len(vis_pts) * offset_ratio)
                        target_pt = vis_pts[min(target_idx, len(vis_pts)-1)]
                    else:
                        target_pt = pts[len(pts)//2]

                    lbl_iso = f" {curve['age_str']}"

                    self.ax_kiel.text(
                        target_pt['logTeff'], target_pt['logg'], lbl_iso,
                        fontsize=8.5, fontstyle='italic', fontweight='bold', color='#333333',
                        path_effects=[path_effects.withStroke(linewidth=3.0, foreground='white')], zorder=6
                    )

        if view_xlim and view_ylim:
            self.ax_kiel.set_xlim(view_xlim)
            self.ax_kiel.set_ylim(view_ylim)
        else:
            self.ax_kiel.relim()
            self.ax_kiel.autoscale_view()
            if not self.ax_kiel.xaxis_inverted():
                self.ax_kiel.invert_xaxis()
            if not self.ax_kiel.yaxis_inverted():
                self.ax_kiel.invert_yaxis()

        feh_text = self.param_labels["[Fe/H]"].cget("text")
        if feh_text and feh_text != "-":
            self.ax_kiel.plot([], [], 'none', label=f"[Fe/H] = {feh_text}")

        if has_star or self.var_show_evo.get() or self.var_show_iso.get():
            self.ax_kiel.legend(facecolor='#ffffff', edgecolor='#cccccc', labelcolor='#000000', fontsize='small')

        self.canvas_kiel.draw()

    def create_mr_tab(self):
        self.fig_mr, self.ax_mr = plt.subplots(figsize=(6, 5))
        self._apply_figure_style(self.fig_mr, self.ax_mr)
        
        self.canvas_mr = FigureCanvasTkAgg(self.fig_mr, master=self.tab_mr)
        self.canvas_mr.get_tk_widget().pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.toolbar_mr = self._create_toolbar(self.canvas_mr, self.tab_mr)

        plot_btn = ttk.Button(self.tab_mr, text="Plot", command=self.plot_mr)
        plot_btn.pack(side=tk.BOTTOM, pady=5)

    def plot_mr(self):
        self.update_parameters_display()
        star_data = self.get_star_data()
        self.ax_mr.clear()
        self._apply_figure_style(self.fig_mr, self.ax_mr)
        self.ax_mr.set_title("M-R Diagram")
        self.ax_mr.set_xlabel("log(R) [R☉]")
        self.ax_mr.set_ylabel("M [M☉]")
        self.ax_mr.grid(True, linestyle="--", alpha=0.3, color="#888888")

        x_coords, y_coords = [], []

        if self.var_show_evo.get():
            # Primary Tracks
            p_paths = self.list_eep_primary.get_checked_paths()
            p_tracks = self.read_eep_tracks_by_paths(p_paths)
            for idx, trk in enumerate(p_tracks):
                recs = trk['records']
                xs = [r['logR'] for r in recs]
                ys = [r['mass'] for r in recs]
                x_coords.extend(xs)
                y_coords.extend(ys)
                color = '#0088cc' if idx == 0 else '#00aaff'
                self.ax_mr.plot(xs, ys, 'o', color=color, markersize=2, alpha=0.5, linestyle='None', zorder=2)
                if recs and trk['mass_str']:
                    lbl = f" {trk['mass_str']}"
                    end_pt = recs[-1]
                    self.ax_mr.text(
                        end_pt['logR'], end_pt['mass'], lbl,
                        fontsize=8, fontweight='bold', color='#006699',
                        path_effects=[path_effects.withStroke(linewidth=2.5, foreground='white')], zorder=5
                    )

            # Secondary Tracks
            s_paths = self.list_eep_secondary.get_checked_paths()
            s_tracks = self.read_eep_tracks_by_paths(s_paths)
            for idx, trk in enumerate(s_tracks):
                recs = trk['records']
                xs = [r['logR'] for r in recs]
                ys = [r['mass'] for r in recs]
                x_coords.extend(xs)
                y_coords.extend(ys)
                color = '#ff6600' if idx == 0 else '#f4511e'
                self.ax_mr.plot(xs, ys, 'o', color=color, markersize=2, alpha=0.5, linestyle='None', zorder=2)
                if recs and trk['mass_str']:
                    lbl = f" {trk['mass_str']}"
                    end_pt = recs[-1]
                    self.ax_mr.text(
                        end_pt['logR'], end_pt['mass'], lbl,
                        fontsize=8, fontweight='bold', color='#cc5200',
                        path_effects=[path_effects.withStroke(linewidth=2.5, foreground='white')], zorder=5
                    )

        # Star Points
        has_star = False
        if star_data["logR1"] is not None and star_data["M1"] is not None:
            err_x = star_data["err_logR1"] or 0.0
            err_y = star_data["err_M1"] or 0.0
            x_coords.extend([star_data["logR1"] - err_x, star_data["logR1"] + err_x])
            y_coords.extend([star_data["M1"] - err_y, star_data["M1"] + err_y])
            self.ax_mr.errorbar(
                star_data["logR1"], star_data["M1"],
                xerr=star_data["err_logR1"], yerr=star_data["err_M1"],
                fmt='s', color='#0000cc', ecolor='#0000cc', elinewidth=1.4, capsize=3, capthick=1.4,
                ms=8, label="Primary Star", zorder=10
            )
            has_star = True

        if star_data["logR2"] is not None and star_data["M2"] is not None:
            err_x = star_data["err_logR2"] or 0.0
            err_y = star_data["err_M2"] or 0.0
            x_coords.extend([star_data["logR2"] - err_x, star_data["logR2"] + err_x])
            y_coords.extend([star_data["M2"] - err_y, star_data["M2"] + err_y])
            self.ax_mr.errorbar(
                star_data["logR2"], star_data["M2"],
                xerr=star_data["err_logR2"], yerr=star_data["err_M2"],
                fmt='s', color='#cc0000', ecolor='#cc0000', elinewidth=1.4, capsize=3, capthick=1.4,
                ms=8, label="Secondary Star", zorder=10
            )
            has_star = True

        # Viewport Window
        if x_coords and y_coords:
            min_x, max_x = min(x_coords), max(x_coords)
            min_y, max_y = min(y_coords), max(y_coords)
            dx = (max_x - min_x) * 0.08 if max_x != min_x else 0.05
            dy = (max_y - min_y) * 0.08 if max_y != min_y else 0.05
            
            view_xlim = (min_x - dx, max_x + dx)
            view_ylim = (min_y - dy, max_y + dy)
        else:
            view_xlim, view_ylim = None, None

        # Isochrones & Gyr Text
        if self.var_show_iso.get():
            iso_curves = self.read_iso_curves()
            for idx, curve in enumerate(iso_curves):
                pts = curve['points']
                xs = [p['logR'] for p in pts]
                ys = [p['mass'] for p in pts]
                self.ax_mr.plot(xs, ys, color='#555555', linestyle='--', linewidth=1.2, alpha=0.8, zorder=3)
                
                if pts and curve['age_str'] and view_xlim and view_ylim:
                    vis_pts = [p for p in pts if view_xlim[0] <= p['logR'] <= view_xlim[1] and view_ylim[0] <= p['mass'] <= view_ylim[1]]
                    if vis_pts:
                        offset_ratio = 0.25 + ((idx * 0.2) % 0.5)
                        target_idx = int(len(vis_pts) * offset_ratio)
                        target_pt = vis_pts[min(target_idx, len(vis_pts)-1)]
                    else:
                        target_pt = pts[len(pts)//2]

                    lbl_iso = f" {curve['age_str']}"

                    self.ax_mr.text(
                        target_pt['logR'], target_pt['mass'], lbl_iso,
                        fontsize=8.5, fontstyle='italic', fontweight='bold', color='#333333',
                        path_effects=[path_effects.withStroke(linewidth=3.0, foreground='white')], zorder=6
                    )

        if view_xlim and view_ylim:
            self.ax_mr.set_xlim(view_xlim)
            self.ax_mr.set_ylim(view_ylim)
        else:
            self.ax_mr.relim()
            self.ax_mr.autoscale_view()

        feh_text = self.param_labels["[Fe/H]"].cget("text")
        if feh_text and feh_text != "-":
            self.ax_mr.plot([], [], 'none', label=f"[Fe/H] = {feh_text}")

        if has_star or self.var_show_evo.get() or self.var_show_iso.get():
            self.ax_mr.legend(facecolor='#ffffff', edgecolor='#cccccc', labelcolor='#000000', fontsize='small')

        self.canvas_mr.draw()

if __name__ == "__main__":
    app = AstroApp()
    app.mainloop()
