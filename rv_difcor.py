import os
import sys
import time
import json
import numpy as np
import scipy.optimize as opt
import scipy.ndimage as ndimage
import matplotlib
matplotlib.use("TkAgg")
import matplotlib.pyplot as plt
from matplotlib.backends.backend_tkagg import FigureCanvasTkAgg, NavigationToolbar2Tk
import tkinter as tk
from tkinter import ttk, filedialog, messagebox

try:
    import emcee
    HAS_EMCEE = True
except ImportError:
    HAS_EMCEE = False

try:
    import corner
    HAS_CORNER = True
except ImportError:
    HAS_CORNER = False

# =============================================================================
# INITIAL DIRECTORY HELPER
# =============================================================================

def get_initial_directory():
    home_dir = os.path.expanduser("~")
    desktop_en = os.path.join(home_dir, "Desktop")
    desktop_tr = os.path.join(home_dir, "Masaüstü")
    
    if os.path.exists(desktop_en) and os.path.isdir(desktop_en):
        return desktop_en
    elif os.path.exists(desktop_tr) and os.path.isdir(desktop_tr):
        return desktop_tr
    return home_dir

# =============================================================================
# TOOLTIP HELPER CLASS
# =============================================================================

class ToolTip:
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
        tw.attributes("-topmost", True)
        label = tk.Label(tw, text=self.text, justify=tk.LEFT,
                         background="#ffffe0", foreground="#000000",
                         relief=tk.SOLID, borderwidth=1,
                         font=("Arial", 9, "normal"), padx=6, pady=4)
        label.pack()

    def hide_tip(self, event=None):
        tw = self.tip_window
        self.tip_window = None
        if tw:
            tw.destroy()

# =============================================================================
# PARAMETER FORMATTER FOR INPUT FIELDS
# =============================================================================

def format_param_entry(key, val):
    if key in ["P", "e", "omega"]:
        return f"{val:.8f}"
    elif key in ["T0", "T_peri", "phase_shift"]:
        return f"{val:.6f}"
    elif key in ["K1", "K2", "gamma"]:
        return f"{val:.2f}"
    return f"{val:.6f}"

# =============================================================================
# ASTROPHYSICS & KEPLER ORBIT ENGINE
# =============================================================================

def solve_kepler(M, e, tol=1e-10, max_iter=100):
    M = np.asarray(M) % (2 * np.pi)
    E = M.copy()
    if e == 0.0:
        return E
    for _ in range(max_iter):
        f = E - e * np.sin(E) - M
        f_prime = 1.0 - e * np.cos(E)
        if np.max(np.abs(f_prime)) < 1e-12:
            break
        delta = f / f_prime
        E -= delta
        if np.max(np.abs(delta)) < tol:
            break
    return E

def true_anomaly(M, e):
    if e == 0.0:
        return np.asarray(M) % (2 * np.pi)
    E = solve_kepler(M, e)
    nu = 2.0 * np.arctan2(np.sqrt(1.0 + e) * np.sin(E / 2.0),
                          np.sqrt(max(1e-12, 1.0 - e)) * np.cos(E / 2.0))
    return nu

def sb2_rv_model(t, P, T0, phase_shift, T_peri, e, omega_rad, K1, K2, gamma):
    t_arr = np.asarray(t)
    if P <= 0.0 or np.isnan(P):
        return np.full_like(t_arr, gamma, dtype=float), np.full_like(t_arr, gamma, dtype=float)
        
    # Enberi geçiş anı (T_peri) temel alınarak ortalama anomali M(t) hesabı
    M = (2.0 * np.pi / P) * (t_arr - T_peri)
    
    nu = true_anomaly(M, e)
    
    # Standart Astronomik Keplerian RV Formülü
    cos_w_nu = np.cos(omega_rad + nu)
    cos_w = np.cos(omega_rad)
    
    v1 = gamma + K1 * (cos_w_nu + e * cos_w)
    v2 = gamma - K2 * (cos_w_nu + e * cos_w)
    return v1, v2

def calc_derived_parameters(P, T0, T_peri, e, omega_rad, K1, K2):
    q = K1 / K2 if K2 != 0 else 0.0
    if P <= 0.0:
        return 0.0, 0.0, 0.0, 0.0, T_peri
    a_sin_i_au = 9.1984e-5 * (K1 + K2) * P * np.sqrt(max(0.0, 1.0 - e**2))
    const = 1.0365e-7 * max(0.0, 1.0 - e**2)**1.5 * P
    m1_sin3i = const * (K1 + K2)**2 * K2
    m2_sin3i = const * (K1 + K2)**2 * K1
    
    # T_periastron, e ve omega'dan hesaplanan tahmini tutulma anı (T_ecl_calc)
    nu_ecl = np.pi / 2.0 - omega_rad
    E_ecl = 2.0 * np.arctan2(np.sqrt(max(1e-12, 1.0 - e)) * np.sin(nu_ecl / 2.0),
                             np.sqrt(1.0 + e) * np.cos(nu_ecl / 2.0))
    M_ecl = E_ecl - e * np.sin(E_ecl)
    T_ecl_calc = T_peri + (P / (2.0 * np.pi)) * M_ecl
    
    return q, a_sin_i_au, m1_sin3i, m2_sin3i, T_ecl_calc

# =============================================================================
# DIFFERENTIAL CORRECTIONS ENGINE
# =============================================================================

def differential_corrections_fit(t, rv1, rv1_e, rv2, rv2_e, p0, fit_mask):
    t_start = time.time()
    p0 = np.array(p0, dtype=float)
    fit_mask = np.array(fit_mask, dtype=bool)

    v1_in, v2_in = sb2_rv_model(t, *p0)
    mean_res_input = np.mean(np.abs(np.concatenate([rv1 - v1_in, rv2 - v2_in])))

    if not np.any(fit_mask):
        run_time = time.time() - t_start
        return {
            'p_in': p0, 'p_adj': np.zeros(9), 'p_out': p0, 'p_err': np.zeros(9),
            'mean_res_in': mean_res_input, 'mean_res_out': mean_res_input,
            'red_chi2': 0.0, 'run_time': run_time
        }

    p_free_init = p0[fit_mask]

    def residuals(p_free):
        p_full = p0.copy()
        p_full[fit_mask] = p_free
        P, T0, phase_shift, T_peri, e, omega_rad, K1, K2, gamma = p_full

        if e < 0.0 or e >= 0.99 or P <= 0.0 or K1 < 0.0 or K2 < 0.0:
            return np.ones(2 * len(t)) * 1e6

        mod_v1, mod_v2 = sb2_rv_model(t, P, T0, phase_shift, T_peri, e, omega_rad, K1, K2, gamma)
        err1 = np.where((rv1_e <= 0) | np.isnan(rv1_e), 1.0, rv1_e)
        err2 = np.where((rv2_e <= 0) | np.isnan(rv2_e), 1.0, rv2_e)
        r1 = (rv1 - mod_v1) / err1
        r2 = (rv2 - mod_v2) / err2
        return np.concatenate([r1, r2])

    res = opt.least_squares(
        residuals,
        p_free_init,
        method='trf',
        x_scale='jac',
        ftol=1e-12,
        xtol=1e-12,
        gtol=1e-12,
        max_nfev=10000
    )

    p_out = p0.copy()
    p_out[fit_mask] = res.x
    
    # Otomatik Phase Shift hesaplaması
    P, T0, _, T_peri, e, omega_rad, K1, K2, gamma = p_out
    nu_ecl = np.pi / 2.0 - omega_rad
    E_ecl = 2.0 * np.arctan2(np.sqrt(max(1e-12, 1.0 - e)) * np.sin(nu_ecl / 2.0),
                             np.sqrt(1.0 + e) * np.cos(nu_ecl / 2.0))
    M_ecl = E_ecl - e * np.sin(E_ecl)
    T_ecl_calc = T_peri + (P / (2.0 * np.pi)) * M_ecl
    p_out[2] = (T_ecl_calc - T0) / P

    p_adj = p_out - p0

    v1_out, v2_out = sb2_rv_model(t, *p_out)
    mean_res_output = np.mean(np.abs(np.concatenate([rv1 - v1_out, rv2 - v2_out])))

    n_obs = 2 * len(t)
    n_param = len(p_free_init)
    dof = max(1, n_obs - n_param)
    chi2 = np.sum(res.fun**2)
    red_chi2 = chi2 / dof

    p_err = np.zeros(9)
    try:
        J = res.jac
        cov = np.linalg.inv(J.T @ J) * red_chi2
        p_err_free = np.sqrt(np.diagonal(cov))
        p_err[fit_mask] = p_err_free
    except Exception:
        pass

    run_time = time.time() - t_start

    return {
        'p_in': p0, 'p_adj': p_adj, 'p_out': p_out, 'p_err': p_err,
        'mean_res_in': mean_res_input, 'mean_res_out': mean_res_output,
        'red_chi2': red_chi2, 'run_time': run_time
    }

# =============================================================================
# EMCEE SAMPLER ENGINE
# =============================================================================

def run_mcmc_sampler(t, rv1, rv1_e, rv2, rv2_e, p_best, fit_mask, n_walkers=50, n_steps=10000, burn_in=2500, initial_errs=None, progress_callback=None, check_abort=None):
    if not HAS_EMCEE:
        raise ImportError("emcee kütüphanesi sistemde yüklü değil. 'pip install emcee' ile yükleyiniz.")

    p_best = np.array(p_best, dtype=float)
    fit_mask = np.array(fit_mask, dtype=bool)

    if not np.any(fit_mask):
        return None, [(p_best[i], 0.0, 0.0) for i in range(9)]

    free_indices = np.where(fit_mask)[0]
    ndim = len(free_indices)
    n_walkers = max(n_walkers, 2 * ndim)

    P_init = p_best[0]
    T_peri_init = p_best[3]

    def log_prior(p_full):
        P, T0, phase_shift, T_peri, e, omega_rad, K1, K2, gamma = p_full

        if abs(T_peri - T_peri_init) > 0.5 * max(P_init, 1e-5):
            return -np.inf
        if P <= 0.0 or abs(P - P_init) > 0.2 * max(P_init, 1e-5):
            return -np.inf
        if e < 0.0 or e >= 0.99:
            return -np.inf
        if omega_rad < -2.0 * np.pi or omega_rad > 4.0 * np.pi:
            return -np.inf
        if K1 < 0.0 or K2 < 0.0:
            return -np.inf
        return 0.0

    def log_likelihood(p_full):
        P, T0, phase_shift, T_peri, e, omega_rad, K1, K2, gamma = p_full
        mod_v1, mod_v2 = sb2_rv_model(t, P, T0, phase_shift, T_peri, e, omega_rad, K1, K2, gamma)
        err1 = np.where((rv1_e <= 0) | np.isnan(rv1_e), 1.0, rv1_e)
        err2 = np.where((rv2_e <= 0) | np.isnan(rv2_e), 1.0, rv2_e)
        chi2_1 = np.sum(((rv1 - mod_v1) / err1)**2)
        chi2_2 = np.sum(((rv2 - mod_v2) / err2)**2)
        return -0.5 * (chi2_1 + chi2_2)

    def log_probability(p_free):
        p_full = p_best.copy()
        p_full[fit_mask] = p_free
        lp = log_prior(p_full)
        if not np.isfinite(lp):
            return -np.inf
        return lp + log_likelihood(p_full)

    p_free_init = p_best[fit_mask]
    default_scales = np.array([1e-5, 1e-3, 0.001, 1e-3, 0.001, 0.01, 0.1, 0.1, 0.05])
    if initial_errs is not None and np.any(initial_errs[fit_mask] > 0):
        init_scales = np.where(initial_errs[fit_mask] > 0, initial_errs[fit_mask] * 0.1, default_scales[fit_mask])
    else:
        init_scales = default_scales[fit_mask]

    pos0 = p_free_init + init_scales * np.random.randn(n_walkers, ndim)

    sampler = emcee.EnsembleSampler(n_walkers, ndim, log_probability)

    step_chunk = max(1, n_steps // 100)
    for i, _ in enumerate(sampler.sample(pos0, iterations=n_steps, progress=False)):
        if check_abort and check_abort():
            return None, None
        if progress_callback and (i % step_chunk == 0 or i == n_steps - 1):
            progress_callback(int(((i + 1) / n_steps) * 100))

    flat_chain_free = sampler.get_chain(discard=burn_in, flat=True)

    mcmc_results = []
    free_idx_counter = 0
    for idx in range(9):
        if fit_mask[idx]:
            col_data = flat_chain_free[:, free_idx_counter]
            q16, q50, q84 = np.percentile(col_data, [16, 50, 84])
            mcmc_results.append((q50, q84 - q50, q50 - q16))
            free_idx_counter += 1
        else:
            mcmc_results.append((p_best[idx], 0.0, 0.0))

    return flat_chain_free, mcmc_results

# =============================================================================
# GUI APPLICATION CLASS
# =============================================================================

class SB2OrbitalAnalyzerGUI:
    def __init__(self, root):
        self.root = root
        self.root.title("SB2 Binary Star Orbital Parameter Analyzer")
        self.root.geometry("1520x950")

        self.root.protocol("WM_DELETE_WINDOW", self.on_closing)

        self.root.bind_class("Entry", "<Control-a>", self._select_all_entry)
        self.root.bind_class("Entry", "<Control-A>", self._select_all_entry)

        self.bjd = None
        self.rv1 = None
        self.rv1_e = None
        self.rv2 = None
        self.rv2_e = None
        
        self.show_rv_legend = True
        self.show_orbit_legend = True

        self.has_plotted_or_fitted = False
        self.var_show_model = tk.BooleanVar(value=True)

        self.last_dc_std_err = None
        self.last_mcmc_chain = None
        self.last_mcmc_labels = None

        self.dc_iteration_history = []
        self.mcmc_iteration_history = []

        self.dc_running = False
        self.dc_abort_requested = False
        self.dc_awaiting_confirm = False
        self.dc_confirm_timer = None

        self.mcmc_running = False
        self.mcmc_abort_requested = False
        self.mcmc_awaiting_confirm = False
        self.mcmc_confirm_timer = None

        self.other_params = {
            "incl": "-100", "incl_err": "-100",
            "r1": "-100", "r1_err": "-100",
            "r1_sub": {
                "pole": "0.0000", "pole_err": "0.0000",
                "point": "0.0000", "point_err": "0.0000",
                "side": "0.0000", "side_err": "0.0000",
                "back": "0.0000", "back_err": "0.0000"
            },
            "r2": "-100", "r2_err": "-100",
            "r2_sub": {
                "pole": "0.0000", "pole_err": "0.0000",
                "point": "0.0000", "point_err": "0.0000",
                "side": "0.0000", "side_err": "0.0000",
                "back": "0.0000", "back_err": "0.0000"
            },
            "Teff1": "-100", "Teff1_err": "-100",
            "Teff2": "-100", "Teff2_err": "-100",
            "EBV": "-100", "EBV_err": "-100",
            "MH": "5",
            "mags": {b: "-100.0" for b in ["U","B","V","R","I","J","H","K","L"]},
            "mags_err": {b: "-100.0" for b in ["U","B","V","R","I","J","H","K","L"]},
            "fluxes": {b: "-100.0" for b in ["U","B","V","R","I","J","H","K","L"]},
            "fluxes_err": {b: "-100.0" for b in ["U","B","V","R","I","J","H","K","L"]}
        }

        self.initial_values = {
            "P": "0.00000000",
            "T0": "0.000000",
            "phase_shift": "0.000000",
            "T_peri": "0.000000",
            "e": "0.00000000",
            "omega": "0.00000000",
            "K1": "0.00",
            "K2": "0.00",
            "gamma": "0.00"
        }

        self.demo_values = {
            "P": "10.52260000",
            "T0": "59002.127000",
            "phase_shift": "0.000000",
            "T_peri": "59001.315910",
            "e": "0.24370000",
            "omega": "0.78380000",
            "K1": "85.46",
            "K2": "107.96",
            "gamma": "14.96"
        }

        self._build_layout()

    def _select_all_entry(self, event):
        event.widget.select_range(0, tk.END)
        event.widget.icursor(tk.END)
        return "break"

    def on_closing(self):
        try:
            plt.close('all')
        except Exception:
            pass
        self.root.quit()
        self.root.destroy()
        sys.exit(0)

    def _build_layout(self):
        left_panel = ttk.Frame(self.root, padding=8)
        left_panel.pack(side=tk.LEFT, fill=tk.Y)

        file_frame = ttk.LabelFrame(left_panel, text="1. Observation Data & System", padding=8)
        file_frame.pack(fill=tk.X, pady=3)

        proj_row = ttk.Frame(file_frame)
        proj_row.pack(fill=tk.X, pady=2)

        ttk.Button(proj_row, text="Load Project", command=self.load_project).pack(side=tk.LEFT, fill=tk.X, expand=True, padx=2)
        ttk.Button(proj_row, text="Save Project", command=self.save_project).pack(side=tk.LEFT, fill=tk.X, expand=True, padx=2)

        info_icon = tk.Label(proj_row, text="?", font=("Arial", 10, "bold"), fg="#ffffff", bg="#222222", width=2, height=1, cursor="hand2", relief=tk.RAISED)
        info_icon.pack(side=tk.RIGHT, padx=(4, 2))
        ToolTip(info_icon, "• Load/Save Project: Session state (.rvdcproject)\n• Load Data File: ASCII observational file (.dat, .txt)\n  Format: BJD  RV1  RV1_err  RV2  RV2_err")

        sys_row = ttk.Frame(file_frame)
        sys_row.pack(fill=tk.X, pady=2)
        ttk.Label(sys_row, text="System Name:").pack(side=tk.LEFT)
        self.ent_sys_name = ttk.Entry(sys_row, width=15)
        self.ent_sys_name.insert(0, "system_name")
        self.ent_sys_name.pack(side=tk.RIGHT, fill=tk.X, expand=True, padx=2)

        ttk.Button(file_frame, text="Load Data File (.dat)", command=self.load_file).pack(fill=tk.X, pady=4)

        param_frame = ttk.LabelFrame(left_panel, text="2. Orbital Parameters Matrix", padding=8)
        param_frame.pack(fill=tk.X, pady=3)

        ttk.Label(param_frame, text="Param", font=('Helvetica', 8, 'bold')).grid(row=0, column=0, sticky=tk.W, padx=2, pady=2)
        ttk.Label(param_frame, text="Value", font=('Helvetica', 8, 'bold')).grid(row=0, column=1, sticky=tk.W, padx=2, pady=2)
        ttk.Label(param_frame, text="Adjust", font=('Helvetica', 8, 'bold')).grid(row=0, column=2, sticky=tk.W, padx=4, pady=2)
        ttk.Label(param_frame, text="Reset", font=('Helvetica', 8, 'bold')).grid(row=0, column=3, sticky=tk.E, padx=2, pady=2)

        self.param_entries = {}
        self.check_vars = {}

        fields = [
            ("P", "P (days)", False, False),
            ("T0", "T₀ (BJD)", False, False),
            ("phase_shift", "phase shift", False, False),
            ("T_peri", "T_peri (BJD)", True, True),
            ("e", "e", True, True),
            ("omega", "ω (rad)", True, True),
            ("K1", "K₁ (km/s)", True, True),
            ("K2", "K₂ (km/s)", True, True),
            ("gamma", "γ (km/s)", True, True)
        ]

        for idx, (key, label_str, show_chk, chk_default) in enumerate(fields, start=1):
            lbl_container = ttk.Frame(param_frame)
            lbl_container.grid(row=idx, column=0, sticky=tk.W, padx=2, pady=2)

            ttk.Label(lbl_container, text=label_str, anchor=tk.W).pack(side=tk.LEFT)

            if key == "T0":
                info_t0 = ttk.Label(lbl_container, text="ℹ", font=("Helvetica", 10, "bold"), cursor="hand2")
                info_t0.pack(side=tk.LEFT, padx=2)
                ToolTip(info_t0, "+2400000 BJD (Primary Eclipse Min I - Sabit Referans)")
            elif key == "phase_shift":
                info_ps = ttk.Label(lbl_container, text="ℹ", font=("Helvetica", 10, "bold"), cursor="hand2")
                info_ps.pack(side=tk.LEFT, padx=2)
                ToolTip(info_ps, "Hesaplanan T_ecl ile sabit T0 arasındaki evre farkı (Otomatik Türetilir)")
            elif key == "T_peri":
                info_tp = ttk.Label(lbl_container, text="ℹ", font=("Helvetica", 10, "bold"), cursor="hand2")
                info_tp.pack(side=tk.LEFT, padx=2)
                ToolTip(info_tp, "+2400000 BJD (Periastron Geçiş Anı - Fit Parametresi)")

            ent = ttk.Entry(param_frame, width=13)
            ent.insert(0, self.initial_values[key])
            ent.grid(row=idx, column=1, sticky=tk.W, padx=2, pady=2)
            self.param_entries[key] = ent

            if show_chk:
                var = tk.BooleanVar(value=chk_default)
                chk = tk.Checkbutton(param_frame, variable=var, bg="#f0f0f0", activebackground="#f0f0f0", selectcolor="#ffffff")
                chk.grid(row=idx, column=2, sticky=tk.W, padx=6, pady=2)
                self.check_vars[key] = var
            else:
                var = tk.BooleanVar(value=False)
                self.check_vars[key] = var

            btn_reset = ttk.Button(param_frame, text="↺", width=2, command=lambda k=key: self.reset_single_param(k))
            btn_reset.grid(row=idx, column=3, sticky=tk.E, padx=2, pady=2)

        btn_other_params = ttk.Button(param_frame, text="Other Parameters", command=self.open_other_parameters_dialog)
        btn_other_params.grid(row=10, column=0, columnspan=4, sticky=tk.EW, pady=(6, 2), padx=2)

        out_phys_frame = ttk.LabelFrame(left_panel, text="4. Physical Results Output", padding=8)
        out_phys_frame.pack(fill=tk.BOTH, expand=True, pady=3)

        self.txt_physical = tk.Text(out_phys_frame, width=38, height=7, font=("Consolas", 8))
        self.txt_physical.pack(fill=tk.BOTH, expand=True, pady=(0, 4))

        ttk.Button(out_phys_frame, text="Export Output (.txt)", command=self.export_physical_results_txt).pack(fill=tk.X, pady=2)

        out_fit_frame = ttk.LabelFrame(left_panel, text="5. Fit Results Output", padding=8)
        out_fit_frame.pack(fill=tk.BOTH, expand=True, pady=3)

        self.txt_fit = tk.Text(out_fit_frame, width=38, height=8, font=("Consolas", 8))
        self.txt_fit.pack(fill=tk.BOTH, expand=True)

        demo_frame = ttk.Frame(left_panel, padding=4)
        demo_frame.pack(fill=tk.X, pady=2)
        self.var_demo_data = tk.BooleanVar(value=False)
        chk_demo = tk.Checkbutton(demo_frame, text="Use Synthetic Demo Data", variable=self.var_demo_data,
                                  command=self.toggle_demo_data_guarded, bg="#f0f0f0", activebackground="#f0f0f0",
                                  selectcolor="#ffffff")
        chk_demo.pack(side=tk.LEFT)

        right_panel = ttk.Frame(self.root, padding=5)
        right_panel.pack(side=tk.RIGHT, fill=tk.BOTH, expand=True)

        self.notebook = ttk.Notebook(right_panel)
        self.notebook.pack(fill=tk.BOTH, expand=True)

        # 1. TAB: RV Curve
        self.tab_rv_res = ttk.Frame(self.notebook)
        self.notebook.add(self.tab_rv_res, text="Radial Velocity, O-C & Results")
        self._build_rv_and_results_tab()

        # 2. TAB: MCMC Corner Plot (Ortaya Alındı)
        self.tab_mcmc = ttk.Frame(self.notebook)
        self.notebook.add(self.tab_mcmc, text="MCMC Corner Plot")
        self._build_mcmc_corner_tab()

        # 3. TAB: 2D Orbital Motion Plane (Sağa Alındı)
        self.tab_orbit = ttk.Frame(self.notebook)
        self.notebook.add(self.tab_orbit, text="2D Orbital Motion Plane")
        self._build_orbit_plot_tab()

    def _build_rv_and_results_tab(self):
        ctrl_bar = ttk.Frame(self.tab_rv_res)
        ctrl_bar.pack(side=tk.TOP, fill=tk.X, pady=4)

        ctrl_right = ttk.Frame(ctrl_bar)
        ctrl_right.pack(side=tk.RIGHT, padx=2)

        btn_manual_plot = ttk.Button(ctrl_right, text="Plot", command=self.on_manual_plot_click)
        btn_manual_plot.pack(side=tk.LEFT, padx=3)

        chk_show_model = tk.Checkbutton(ctrl_right, text="Show Model", variable=self.var_show_model, bg="#f0f0f0")
        chk_show_model.pack(side=tk.LEFT, padx=3)

        ttk.Button(ctrl_right, text="Toggle Legend", command=self.toggle_rv_legend).pack(side=tk.LEFT, padx=3)

        ctrl_left = ttk.Frame(ctrl_bar)
        ctrl_left.pack(side=tk.LEFT, fill=tk.X, expand=True)

        ttk.Label(ctrl_left, text="Iterations:", font=("Arial", 8, "bold")).pack(side=tk.LEFT, padx=(3, 1))
        self.ent_dc_iters = ttk.Entry(ctrl_left, width=3)
        self.ent_dc_iters.insert(0, "1")
        self.ent_dc_iters.pack(side=tk.LEFT, padx=2)

        self.btn_run_dc = ttk.Button(ctrl_left, text="Run Iterative DC", width=18, command=self.on_dc_btn_click)
        self.btn_run_dc.pack(side=tk.LEFT, padx=4)

        self.var_dc_live_update = tk.BooleanVar(value=True)
        chk_dc_live = tk.Checkbutton(ctrl_left, text="Live Plot Update", variable=self.var_dc_live_update, bg="#f0f0f0")
        chk_dc_live.pack(side=tk.LEFT, padx=3)

        ttk.Label(ctrl_left, text="History:", font=("Arial", 8, "bold")).pack(side=tk.LEFT, padx=(6, 2))
        self.var_selected_dc_iter = tk.StringVar()
        self.cb_dc_history = ttk.Combobox(ctrl_left, textvariable=self.var_selected_dc_iter, width=8, state="readonly")
        self.cb_dc_history.pack(side=tk.LEFT, padx=2)

        ttk.Button(ctrl_left, text="Restore Iteration", command=self.restore_selected_dc_iteration).pack(side=tk.LEFT, padx=3)

        self.lbl_dc_status = ttk.Label(ctrl_left, text="Status: Ready.", font=("Arial", 8, "italic"))
        self.lbl_dc_status.pack(side=tk.LEFT, padx=4)

        self.progress_dc = ttk.Progressbar(self.tab_rv_res, orient=tk.HORIZONTAL, mode='determinate')
        self.progress_dc.pack(fill=tk.X, padx=5, pady=2)

        plot_container = ttk.Frame(self.tab_rv_res)
        plot_container.pack(side=tk.TOP, fill=tk.BOTH, expand=True)

        self.fig_rv, (self.ax_rv, self.ax_oc) = plt.subplots(2, 1, figsize=(7, 4.8), gridspec_kw={'height_ratios': [2.5, 1]})
        self.fig_rv.tight_layout(pad=2.5)
        self.canvas_rv = FigureCanvasTkAgg(self.fig_rv, master=plot_container)
        self.canvas_rv.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        toolbar = NavigationToolbar2Tk(self.canvas_rv, plot_container)
        toolbar.update()

        results_container = ttk.Frame(self.tab_rv_res, padding=4)
        results_container.pack(side=tk.BOTTOM, fill=tk.X)

        tbl_frame = ttk.LabelFrame(results_container, text="Differential Correction Output Matrix", padding=4)
        tbl_frame.pack(fill=tk.BOTH, expand=True)

        columns = ("Parameter", "Input", "Adjustment", "Output", "Std Error")
        self.tree_dc = ttk.Treeview(tbl_frame, columns=columns, show="headings", height=9)

        for col in columns:
            self.tree_dc.heading(col, text=col)
            self.tree_dc.column(col, width=120, anchor=tk.CENTER)

        self.tree_dc.tag_configure('highlight_green', background='#d4edda', foreground='#155724')
        self.tree_dc.tag_configure('normal', background='#ffffff', foreground='#000000')

        self.tree_dc.pack(fill=tk.BOTH, expand=True)

    def _build_orbit_plot_tab(self):
        ctrl_bar = ttk.Frame(self.tab_orbit)
        ctrl_bar.pack(side=tk.TOP, fill=tk.X, pady=2)
        ttk.Button(ctrl_bar, text="Toggle Legend", command=self.toggle_orbit_legend).pack(side=tk.RIGHT, padx=5)

        slider_frame = ttk.Frame(self.tab_orbit, padding=5)
        slider_frame.pack(side=tk.BOTTOM, fill=tk.X)

        ttk.Label(slider_frame, text="Orbital Phase:", font=('Helvetica', 9, 'bold')).pack(side=tk.LEFT, padx=5)
        self.phase_slider = ttk.Scale(slider_frame, from_=0.0, to=1.0, value=0.0, command=self.on_phase_slider_change)
        self.phase_slider.pack(side=tk.LEFT, fill=tk.X, expand=True, padx=5)
        self.lbl_phase_val = ttk.Label(slider_frame, text="0.00", font=('Helvetica', 9, 'bold'))
        self.lbl_phase_val.pack(side=tk.RIGHT, padx=5)

        self.fig_orbit, self.ax_orbit = plt.subplots(figsize=(6, 6))
        self.canvas_orbit = FigureCanvasTkAgg(self.fig_orbit, master=self.tab_orbit)
        self.canvas_orbit.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        toolbar = NavigationToolbar2Tk(self.canvas_orbit, self.tab_orbit)
        toolbar.update()

    def _build_mcmc_corner_tab(self):
        ctrl_bar = ttk.Frame(self.tab_mcmc)
        ctrl_bar.pack(side=tk.TOP, fill=tk.X, pady=4)

        ttk.Label(ctrl_bar, text="Walkers:", font=("Arial", 8, "bold")).pack(side=tk.LEFT, padx=(3, 1))
        self.ent_mcmc_walkers = ttk.Entry(ctrl_bar, width=4)
        self.ent_mcmc_walkers.insert(0, "50")
        self.ent_mcmc_walkers.pack(side=tk.LEFT, padx=2)

        ttk.Label(ctrl_bar, text="Steps/Walker:", font=("Arial", 8, "bold")).pack(side=tk.LEFT, padx=(3, 1))
        self.ent_mcmc_steps = ttk.Entry(ctrl_bar, width=6)
        self.ent_mcmc_steps.insert(0, "10000")
        self.ent_mcmc_steps.pack(side=tk.LEFT, padx=2)

        ttk.Label(ctrl_bar, text="Burn-in:", font=("Arial", 8, "bold")).pack(side=tk.LEFT, padx=(3, 1))
        self.ent_mcmc_burn = ttk.Entry(ctrl_bar, width=5)
        self.ent_mcmc_burn.insert(0, "2500")
        self.ent_mcmc_burn.pack(side=tk.LEFT, padx=2)

        self.ent_mcmc_steps.bind("<KeyRelease>", self._auto_update_burnin)

        ttk.Label(ctrl_bar, text="Iterations:", font=("Arial", 8, "bold")).pack(side=tk.LEFT, padx=(3, 1))
        self.ent_mcmc_iters = ttk.Entry(ctrl_bar, width=3)
        self.ent_mcmc_iters.insert(0, "1")
        self.ent_mcmc_iters.pack(side=tk.LEFT, padx=2)

        self.btn_run_mcmc = ttk.Button(ctrl_bar, text="Run Iterative MCMC", width=20, command=self.on_mcmc_btn_click)
        self.btn_run_mcmc.pack(side=tk.LEFT, padx=5)

        self.var_live_update = tk.BooleanVar(value=True)
        chk_live = tk.Checkbutton(ctrl_bar, text="Live Plot Update", variable=self.var_live_update, bg="#f0f0f0")
        chk_live.pack(side=tk.LEFT, padx=3)

        ttk.Label(ctrl_bar, text="History:", font=("Arial", 8, "bold")).pack(side=tk.LEFT, padx=(4, 2))
        self.var_selected_iter = tk.StringVar()
        self.cb_history = ttk.Combobox(ctrl_bar, textvariable=self.var_selected_iter, width=8, state="readonly")
        self.cb_history.pack(side=tk.LEFT, padx=2)

        ttk.Button(ctrl_bar, text="Restore Iteration", command=self.restore_selected_iteration).pack(side=tk.LEFT, padx=3)

        self.lbl_corner_status = ttk.Label(ctrl_bar, text="Status: Ready.", font=("Arial", 8, "italic"))
        self.lbl_corner_status.pack(side=tk.LEFT, padx=4)

        self.progress = ttk.Progressbar(self.tab_mcmc, orient=tk.HORIZONTAL, mode='determinate')
        self.progress.pack(fill=tk.X, padx=5, pady=3)

        self.fig_corner = plt.Figure(figsize=(7, 7), dpi=100)
        self.canvas_corner = FigureCanvasTkAgg(self.fig_corner, master=self.tab_mcmc)
        self.canvas_corner.get_tk_widget().pack(fill=tk.BOTH, expand=True)
        
        toolbar = NavigationToolbar2Tk(self.canvas_corner, self.tab_mcmc)
        toolbar.update()

    def _auto_update_burnin(self, event=None):
        try:
            val_str = self.ent_mcmc_steps.get().strip().replace(',', '.')
            if val_str:
                steps_val = int(val_str)
                calc_burnin = int(steps_val * 0.25)
                self.ent_mcmc_burn.delete(0, tk.END)
                self.ent_mcmc_burn.insert(0, str(calc_burnin))
        except ValueError:
            pass

    def on_manual_plot_click(self):
        self.has_plotted_or_fitted = True
        self.update_plots()

    def toggle_demo_data_guarded(self):
        target_state = self.var_demo_data.get()
        action_word = "ENABLE" if target_state else "DISABLE"
        confirm = messagebox.askyesno(
            "Confirm Demo Data Toggle",
            f"Are you sure you want to {action_word} Synthetic Demo Data?"
        )
        if confirm:
            self.toggle_demo_data()
        else:
            self.var_demo_data.set(not target_state)

    def open_other_parameters_dialog(self):
        dlg = tk.Toplevel(self.root)
        dlg.title("Other Astrophysics Parameters")
        dlg.transient(self.root)
        dlg.grab_set()
        dlg.resizable(False, False)

        main_frame = ttk.Frame(dlg, padding=6)
        main_frame.pack(fill=tk.BOTH, expand=True)

        col1 = ttk.LabelFrame(main_frame, padding=6, text="Stellar Properties")
        col1.grid(row=0, column=0, rowspan=2, sticky="nsew", padx=3, pady=3)

        ttk.Label(col1, text="Param", font=("Helvetica", 8, "bold")).grid(row=0, column=0, sticky="w", padx=2, pady=1)
        ttk.Label(col1, text="Value", font=("Helvetica", 8, "bold")).grid(row=0, column=1, sticky="w", padx=2, pady=1)
        ttk.Label(col1, text="Err (+/-)", font=("Helvetica", 8, "bold")).grid(row=0, column=2, sticky="w", padx=2, pady=1)

        ttk.Label(col1, text="Inclination i (deg)").grid(row=1, column=0, sticky="w", padx=2, pady=1)
        ent_incl = ttk.Entry(col1, width=9)
        ent_incl.insert(0, str(self.other_params.get("incl", "0.00")))
        ent_incl.grid(row=1, column=1, sticky="w", padx=2, pady=1)
        ent_incl_err = ttk.Entry(col1, width=9)
        ent_incl_err.insert(0, str(self.other_params.get("incl_err", "0.00")))
        ent_incl_err.grid(row=1, column=2, sticky="w", padx=2, pady=1)

        ttk.Label(col1, text="Fractional Radius r1", font=("Helvetica", 8, "bold")).grid(row=2, column=0, sticky="w", padx=2, pady=(4,1))
        ent_r1 = ttk.Entry(col1, width=9)
        ent_r1.insert(0, str(self.other_params.get("r1", "0.0000")))
        ent_r1.grid(row=2, column=1, sticky="w", padx=2, pady=(4,1))
        ent_r1_err = ttk.Entry(col1, width=9)
        ent_r1_err.insert(0, str(self.other_params.get("r1_err", "0.0000")))
        ent_r1_err.grid(row=2, column=2, sticky="w", padx=2, pady=(4,1))

        r1_sub_entries = {}
        sub_keys = ["pole", "point", "side", "back"]
        for idx, sub_k in enumerate(sub_keys, start=3):
            ttk.Label(col1, text=f"   ↳ Star 1 {sub_k}", foreground="#444444").grid(row=idx, column=0, sticky="w", padx=2, pady=0)
            e_val = ttk.Entry(col1, width=9)
            e_val.insert(0, str(self.other_params["r1_sub"].get(sub_k, "0.0000")))
            e_val.grid(row=idx, column=1, sticky="w", padx=2, pady=0)

            e_err = ttk.Entry(col1, width=9)
            e_err.insert(0, str(self.other_params["r1_sub"].get(f"{sub_k}_err", "0.0000")))
            e_err.grid(row=idx, column=2, sticky="w", padx=2, pady=0)
            r1_sub_entries[sub_k] = (e_val, e_err)

        btn_calc_r1 = ttk.Button(col1, text="🧮 Star 1 Hesapla", width=16)
        btn_calc_r1.grid(row=7, column=1, columnspan=2, sticky="ew", padx=2, pady=(2, 4))

        def calc_r1_geom():
            try:
                vals = [float(r1_sub_entries[k][0].get().strip().replace(',', '.')) for k in sub_keys]
                errs = [float(r1_sub_entries[k][1].get().strip().replace(',', '.')) for k in sub_keys]
                if any(v <= 0 for v in vals):
                    messagebox.showerror("Hata", "Geometrik ortalama için pole, point, side ve back değerleri 0'dan büyük olmalıdır.")
                    return
                r_geom = (vals[0] * vals[1] * vals[2] * vals[3]) ** 0.25
                rel_err_sq = sum((errs[i] / vals[i])**2 for i in range(4) if vals[i] > 0 and errs[i] > 0)
                r_err = 0.25 * r_geom * np.sqrt(rel_err_sq) if rel_err_sq > 0 else 0.0
                
                ent_r1.delete(0, tk.END)
                ent_r1.insert(0, f"{r_geom:.6f}")
                ent_r1_err.delete(0, tk.END)
                ent_r1_err.insert(0, f"{r_err:.6f}")
            except ValueError:
                messagebox.showerror("Giriş Hatası", "Lütfen Star 1 bileşenleri için geçerli sayısal değerler girin.")

        btn_calc_r1.config(command=calc_r1_geom)

        ttk.Label(col1, text="Fractional Radius r2", font=("Helvetica", 8, "bold")).grid(row=8, column=0, sticky="w", padx=2, pady=(4,1))
        ent_r2 = ttk.Entry(col1, width=9)
        ent_r2.insert(0, str(self.other_params.get("r2", "0.0000")))
        ent_r2.grid(row=8, column=1, sticky="w", padx=2, pady=(4,1))
        ent_r2_err = ttk.Entry(col1, width=9)
        ent_r2_err.insert(0, str(self.other_params.get("r2_err", "0.0000")))
        ent_r2_err.grid(row=8, column=2, sticky="w", padx=2, pady=(4,1))

        r2_sub_entries = {}
        for idx, sub_k in enumerate(sub_keys, start=9):
            ttk.Label(col1, text=f"   ↳ Star 2 {sub_k}", foreground="#444444").grid(row=idx, column=0, sticky="w", padx=2, pady=0)
            e_val = ttk.Entry(col1, width=9)
            e_val.insert(0, str(self.other_params["r2_sub"].get(sub_k, "0.0000")))
            e_val.grid(row=idx, column=1, sticky="w", padx=2, pady=0)

            e_err = ttk.Entry(col1, width=9)
            e_err.insert(0, str(self.other_params["r2_sub"].get(f"{sub_k}_err", "0.0000")))
            e_err.grid(row=idx, column=2, sticky="w", padx=2, pady=0)
            r2_sub_entries[sub_k] = (e_val, e_err)

        btn_calc_r2 = ttk.Button(col1, text="🧮 Star 2 Hesapla", width=16)
        btn_calc_r2.grid(row=13, column=1, columnspan=2, sticky="ew", padx=2, pady=(2, 4))

        def calc_r2_geom():
            try:
                vals = [float(r2_sub_entries[k][0].get().strip().replace(',', '.')) for k in sub_keys]
                errs = [float(r2_sub_entries[k][1].get().strip().replace(',', '.')) for k in sub_keys]
                if any(v <= 0 for v in vals):
                    messagebox.showerror("Hata", "Geometrik ortalama için pole, point, side ve back değerleri 0'dan büyük olmalıdır.")
                    return
                r_geom = (vals[0] * vals[1] * vals[2] * vals[3]) ** 0.25
                rel_err_sq = sum((errs[i] / vals[i])**2 for i in range(4) if vals[i] > 0 and errs[i] > 0)
                r_err = 0.25 * r_geom * np.sqrt(rel_err_sq) if rel_err_sq > 0 else 0.0

                ent_r2.delete(0, tk.END)
                ent_r2.insert(0, f"{r_geom:.6f}")
                ent_r2_err.delete(0, tk.END)
                ent_r2_err.insert(0, f"{r_err:.6f}")
            except ValueError:
                messagebox.showerror("Giriş Hatası", "Lütfen Star 2 bileşenleri için geçerli sayısal değerler girin.")

        btn_calc_r2.config(command=calc_r2_geom)

        ttk.Label(col1, text="Teff 1 (K)").grid(row=14, column=0, sticky="w", padx=2, pady=1)
        ent_teff1 = ttk.Entry(col1, width=9)
        ent_teff1.insert(0, str(self.other_params.get("Teff1", "0.0")))
        ent_teff1.grid(row=14, column=1, sticky="w", padx=2, pady=1)
        ent_teff1_err = ttk.Entry(col1, width=9)
        ent_teff1_err.insert(0, str(self.other_params.get("Teff1_err", "0.0")))
        ent_teff1_err.grid(row=14, column=2, sticky="w", padx=2, pady=1)

        ttk.Label(col1, text="Teff 2 (K)").grid(row=15, column=0, sticky="w", padx=2, pady=1)
        ent_teff2 = ttk.Entry(col1, width=9)
        ent_teff2.insert(0, str(self.other_params.get("Teff2", "0.0")))
        ent_teff2.grid(row=15, column=1, sticky="w", padx=2, pady=1)
        ent_teff2_err = ttk.Entry(col1, width=9)
        ent_teff2_err.insert(0, str(self.other_params.get("Teff2_err", "0.0")))
        ent_teff2_err.grid(row=15, column=2, sticky="w", padx=2, pady=1)

        ttk.Label(col1, text="Reddening E(B-V)").grid(row=16, column=0, sticky="w", padx=2, pady=1)
        ent_ebv = ttk.Entry(col1, width=9)
        ent_ebv.insert(0, str(self.other_params.get("EBV", "0.000")))
        ent_ebv.grid(row=16, column=1, sticky="w", padx=2, pady=1)
        ent_ebv_err = ttk.Entry(col1, width=9)
        ent_ebv_err.insert(0, str(self.other_params.get("EBV_err", "0.000")))
        ent_ebv_err.grid(row=16, column=2, sticky="w", padx=2, pady=1)

        mh_lbl_frame = ttk.Frame(col1)
        mh_lbl_frame.grid(row=17, column=0, sticky="w", padx=2, pady=1)

        ttk.Label(mh_lbl_frame, text="Metallicity [M/H] (1-7)").pack(side=tk.LEFT)
        info_mh = ttk.Label(mh_lbl_frame, text="ℹ", font=("Helvetica", 9, "bold"), cursor="hand2")
        info_mh.pack(side=tk.LEFT, padx=3)
        ToolTip(info_mh, "ABSDIM (John Taylor) Metal Bolluğu Indeks Seçimleri:\n"
                        "1: [M/H] = -2.5 (Aşırı metal fakiri)\n"
                        "2: [M/H] = -1.5\n"
                        "3: [M/H] = -1.0\n"
                        "4: [M/H] = -0.5\n"
                        "5: [M/H] =  0.0 (Güneş metal bolluğu - Varsayılan)\n"
                        "6: [M/H] = +0.25\n"
                        "7: [M/H] = +0.5 (Metal zengini)")

        ent_mh = ttk.Entry(col1, width=9)
        ent_mh.insert(0, str(self.other_params.get("MH", "5")))
        ent_mh.grid(row=17, column=1, sticky="w", padx=2, pady=1)

        col2 = ttk.LabelFrame(main_frame, padding=6, text="Apparent Magnitudes")
        col2.grid(row=0, column=1, sticky="nsew", padx=3, pady=3)

        ttk.Label(col2, text="Band", font=("Helvetica", 8, "bold")).grid(row=0, column=0, sticky="w", padx=2, pady=1)
        ttk.Label(col2, text="Mag", font=("Helvetica", 8, "bold")).grid(row=0, column=1, sticky="w", padx=2, pady=1)
        ttk.Label(col2, text="Err (+/-)", font=("Helvetica", 8, "bold")).grid(row=0, column=2, sticky="w", padx=2, pady=1)

        bands = ["U", "B", "V", "R", "I", "J", "H", "K", "L"]
        mag_entries = {}
        for r_idx, b in enumerate(bands, start=1):
            ttk.Label(col2, text=f"Mag {b}:").grid(row=r_idx, column=0, sticky="w", padx=2, pady=1)
            e_m = ttk.Entry(col2, width=9)
            e_m.insert(0, str(self.other_params["mags"].get(b, "-100.0")))
            e_m.grid(row=r_idx, column=1, sticky="w", padx=2, pady=1)

            e_m_err = ttk.Entry(col2, width=9)
            e_m_err.insert(0, str(self.other_params["mags_err"].get(b, "-100.0")))
            e_m_err.grid(row=r_idx, column=2, sticky="w", padx=2, pady=1)

            mag_entries[b] = (e_m, e_m_err)

        col3 = ttk.LabelFrame(main_frame, padding=6, text="Flux Ratios")
        col3.grid(row=1, column=1, sticky="nsew", padx=3, pady=3)

        ttk.Label(col3, text="Band", font=("Helvetica", 8, "bold")).grid(row=0, column=0, sticky="w", padx=2, pady=1)
        ttk.Label(col3, text="Flux Ratio", font=("Helvetica", 8, "bold")).grid(row=0, column=1, sticky="w", padx=2, pady=1)
        ttk.Label(col3, text="Err (+/-)", font=("Helvetica", 8, "bold")).grid(row=0, column=2, sticky="w", padx=2, pady=1)

        flux_entries = {}
        for r_idx, b in enumerate(bands, start=1):
            ttk.Label(col3, text=f"Flux {b}:").grid(row=r_idx, column=0, sticky="w", padx=2, pady=1)
            e_f = ttk.Entry(col3, width=9)
            e_f.insert(0, str(self.other_params["fluxes"].get(b, "-100.0")))
            e_f.grid(row=r_idx, column=1, sticky="w", padx=2, pady=1)

            e_f_err = ttk.Entry(col3, width=9)
            e_f_err.insert(0, str(self.other_params["fluxes_err"].get(b, "-100.0")))
            e_f_err.grid(row=r_idx, column=2, sticky="w", padx=2, pady=1)

            flux_entries[b] = (e_f, e_f_err)

        main_frame.columnconfigure(0, weight=1)
        main_frame.columnconfigure(1, weight=1)

        def _save_and_close():
            self.other_params["incl"] = ent_incl.get().strip().replace(',', '.') or "0.00"
            self.other_params["incl_err"] = ent_incl_err.get().strip().replace(',', '.') or "0.00"

            self.other_params["r1"] = ent_r1.get().strip().replace(',', '.') or "0.0000"
            self.other_params["r1_err"] = ent_r1_err.get().strip().replace(',', '.') or "0.0000"

            for k in sub_keys:
                self.other_params["r1_sub"][k] = r1_sub_entries[k][0].get().strip().replace(',', '.') or "0.0000"
                self.other_params["r1_sub"][f"{k}_err"] = r1_sub_entries[k][1].get().strip().replace(',', '.') or "0.0000"

            self.other_params["r2"] = ent_r2.get().strip().replace(',', '.') or "0.0000"
            self.other_params["r2_err"] = ent_r2_err.get().strip().replace(',', '.') or "0.0000"

            for k in sub_keys:
                self.other_params["r2_sub"][k] = r2_sub_entries[k][0].get().strip().replace(',', '.') or "0.0000"
                self.other_params["r2_sub"][f"{k}_err"] = r2_sub_entries[k][1].get().strip().replace(',', '.') or "0.0000"

            self.other_params["Teff1"] = ent_teff1.get().strip().replace(',', '.') or "0.0"
            self.other_params["Teff1_err"] = ent_teff1_err.get().strip().replace(',', '.') or "0.0"

            self.other_params["Teff2"] = ent_teff2.get().strip().replace(',', '.') or "0.0"
            self.other_params["Teff2_err"] = ent_teff2_err.get().strip().replace(',', '.') or "0.0"

            self.other_params["EBV"] = ent_ebv.get().strip().replace(',', '.') or "0.000"
            self.other_params["EBV_err"] = ent_ebv_err.get().strip().replace(',', '.') or "0.000"

            self.other_params["MH"] = ent_mh.get().strip().replace(',', '.') or "5"

            for b in bands:
                self.other_params["mags"][b] = mag_entries[b][0].get().strip().replace(',', '.') or "-100.0"
                self.other_params["mags_err"][b] = mag_entries[b][1].get().strip().replace(',', '.') or "-100.0"

                self.other_params["fluxes"][b] = flux_entries[b][0].get().strip().replace(',', '.') or "-100.0"
                self.other_params["fluxes_err"][b] = flux_entries[b][1].get().strip().replace(',', '.') or "-100.0"

            dlg.destroy()
            messagebox.showinfo("Saved", "Other astrophysics parameters saved into memory successfully.")

        ttk.Button(main_frame, text="Save & Close", command=_save_and_close).grid(row=2, column=0, columnspan=2, pady=(8, 2))

    def export_physical_results_txt(self):
        sys_name = self.ent_sys_name.get().strip() or "system_name"
        filepath = filedialog.asksaveasfilename(
            initialdir=get_initial_directory(),
            initialfile=f"{sys_name}.txt",
            defaultextension=".txt",
            filetypes=[("Text Files", "*.txt"), ("All Files", "*.*")]
        )
        if not filepath:
            return

        p0 = self.get_params()
        if p0 is None:
            return

        P, T0, phase_shift, T_peri, e, w, K1, K2, gamma = p0
        std_err = self.last_dc_std_err if self.last_dc_std_err is not None else np.zeros(9)

        e_P = std_err[0]
        e_K1 = std_err[6]
        e_K2 = std_err[7]
        e_e = std_err[4]

        op = self.other_params
        incl = op.get("incl", "0.00")
        e_incl = op.get("incl_err", "0.00")

        r1 = op.get("r1", "0.0000")
        e_r1 = op.get("r1_err", "0.0000")

        r2 = op.get("r2", "0.0000")
        e_r2 = op.get("r2_err", "0.0000")

        Teff1 = op.get("Teff1", "0.0")
        e_Teff1 = op.get("Teff1_err", "0.0")

        Teff2 = op.get("Teff2", "0.0")
        e_Teff2 = op.get("Teff2_err", "0.0")

        EBV = op.get("EBV", "0.000")
        e_EBV = op.get("EBV_err", "0.000")

        MH = op.get("MH", "5")

        bands = ["U", "B", "V", "R", "I", "J", "H", "K", "L"]
        mags = [op["mags"].get(b, "-100.0") for b in bands]
        mags_err = [op["mags_err"].get(b, "-100.0") for b in bands]

        fluxes = [op["fluxes"].get(b, "-100.0") for b in bands]
        fluxes_err = [op["fluxes_err"].get(b, "-100.0") for b in bands]

        line1 = f"{P:.8f} {K1:.2f} {K2:.2f} {e:.8f} {incl} {r1} {r2}\n"
        line2 = f"{e_P:.8f} {e_K1:.2f} {e_K2:.2f} {e_e:.8f} {e_incl} {e_r1} {e_r2}\n"
        line3 = f"{Teff1} {Teff2} {EBV} {MH}\n"
        line4 = f"{e_Teff1} {e_Teff2} {e_EBV}\n"
        line5 = " ".join(mags) + "\n"
        line6 = " ".join(mags_err) + "\n"
        line7 = " ".join(fluxes) + "\n"
        line8 = " ".join(fluxes_err) + "\n"

        full_content = line1 + line2 + line3 + line4 + line5 + line6 + line7 + line8

        try:
            with open(filepath, "w", encoding="utf-8") as f:
                f.write(full_content)
            messagebox.showinfo("Export Success", f"File saved successfully to ABSDIM format:\n{filepath}")
        except Exception as err:
            messagebox.showerror("Export Error", f"Could not write file:\n{str(err)}")

    def save_project(self):
        sys_name = self.ent_sys_name.get().strip() or "system_name"
        filepath = filedialog.asksaveasfilename(
            initialdir=get_initial_directory(),
            initialfile=f"{sys_name}.rvdcproject",
            defaultextension=".rvdcproject",
            filetypes=[("RVDC Project", "*.rvdcproject"), ("All Files", "*.*")]
        )
        if not filepath:
            return

        p_vals = {k: self.param_entries[k].get() for k in self.param_entries}
        p_chks = {k: self.check_vars[k].get() for k in self.check_vars}

        obs_data = None
        if self.bjd is not None:
            obs_data = np.column_stack([self.bjd, self.rv1, self.rv1_e, self.rv2, self.rv2_e]).tolist()

        serialized_dc_history = []
        if self.dc_iteration_history:
            last_item = self.dc_iteration_history[-1]
            res = last_item['res_dict']
            serialized_res = {
                'p_in': res['p_in'].tolist() if isinstance(res['p_in'], np.ndarray) else res['p_in'],
                'p_adj': res['p_adj'].tolist() if isinstance(res['p_adj'], np.ndarray) else res['p_adj'],
                'p_out': res['p_out'].tolist() if isinstance(res['p_out'], np.ndarray) else res['p_out'],
                'p_err': res['p_err'].tolist() if isinstance(res['p_err'], np.ndarray) else res['p_err'],
                'mean_res_in': res['mean_res_in'],
                'mean_res_out': res['mean_res_out'],
                'red_chi2': res['red_chi2'],
                'run_time': res['run_time']
            }
            serialized_dc_history.append({
                'num': last_item['num'],
                'res_dict': serialized_res
            })

        serialized_mcmc_history = []
        if self.mcmc_iteration_history:
            last_item = self.mcmc_iteration_history[-1]
            serialized_mcmc_history.append({
                'num': last_item['num'],
                'p_out': last_item['p_out'].tolist() if isinstance(last_item['p_out'], np.ndarray) else last_item['p_out'],
                'chain': last_item['chain'].tolist() if isinstance(last_item['chain'], np.ndarray) else last_item['chain'],
                'mcmc_res': last_item['mcmc_res'],
                'labels': last_item['labels']
            })

        project_dict = {
            "system_name": self.ent_sys_name.get(),
            "param_values": p_vals,
            "param_checks": p_chks,
            "other_params": self.other_params,
            "observation_data": obs_data,
            "use_demo": self.var_demo_data.get(),
            "dc_iteration_history": serialized_dc_history,
            "mcmc_iteration_history": serialized_mcmc_history
        }

        try:
            with open(filepath, "w", encoding="utf-8") as f:
                json.dump(project_dict, f, indent=4)
            messagebox.showinfo("Project Saved", "Project state and latest iteration saved successfully!")
        except Exception as e:
            messagebox.showerror("Save Error", f"Could not save project:\n{str(e)}")

    def load_project(self):
        filepath = filedialog.askopenfilename(
            initialdir=get_initial_directory(),
            filetypes=[("RVDC Project", "*.rvdcproject"), ("All Files", "*.*")]
        )
        if not filepath:
            return

        try:
            with open(filepath, "r", encoding="utf-8") as f:
                project_dict = json.load(f)

            self.ent_sys_name.delete(0, tk.END)
            self.ent_sys_name.insert(0, project_dict.get("system_name", "system_name"))

            p_vals = project_dict.get("param_values", {})
            for k, val in p_vals.items():
                if k in self.param_entries:
                    self.param_entries[k].delete(0, tk.END)
                    self.param_entries[k].insert(0, str(val))

            p_chks = project_dict.get("param_checks", {})
            for k, val in p_chks.items():
                if k in self.check_vars:
                    if k in ["P", "T0", "phase_shift"]:
                        self.check_vars[k].set(False)
                    else:
                        self.check_vars[k].set(bool(val))

            if "other_params" in project_dict:
                self.other_params = project_dict["other_params"]

            obs_data = project_dict.get("observation_data", None)
            if obs_data is not None:
                arr = np.array(obs_data)
                self.bjd = arr[:, 0]
                if np.all(self.bjd < 1000000.0):
                    self.bjd = self.bjd + 2400000.0
                self.rv1 = arr[:, 1]
                self.rv1_e = arr[:, 2]
                self.rv2 = arr[:, 3]
                self.rv2_e = arr[:, 4]
                self.var_demo_data.set(False)
            else:
                self.bjd, self.rv1, self.rv1_e, self.rv2, self.rv2_e = None, None, None, None, None
                self.var_demo_data.set(project_dict.get("use_demo", False))
                if self.var_demo_data.get():
                    self.toggle_demo_data()

            raw_dc_hist = project_dict.get("dc_iteration_history", [])
            self.dc_iteration_history = []
            for item in raw_dc_hist:
                res = item['res_dict']
                restored_res = {
                    'p_in': np.array(res['p_in']),
                    'p_adj': np.array(res['p_adj']),
                    'p_out': np.array(res['p_out']),
                    'p_err': np.array(res['p_err']),
                    'mean_res_in': res['mean_res_in'],
                    'mean_res_out': res['mean_res_out'],
                    'red_chi2': res['red_chi2'],
                    'run_time': res['run_time']
                }
                self.dc_iteration_history.append({'num': item['num'], 'res_dict': restored_res})

            if self.dc_iteration_history:
                history_names = [f"Iter {item['num']}" for item in self.dc_iteration_history]
                self.cb_dc_history['values'] = history_names
                self.var_selected_dc_iter.set(history_names[-1])
                self.last_dc_std_err = self.dc_iteration_history[-1]['res_dict']['p_err']
                self.update_gui_from_dc_data(self.dc_iteration_history[-1]['res_dict'], self.dc_iteration_history[-1]['num'])

            raw_mcmc_hist = project_dict.get("mcmc_iteration_history", [])
            self.mcmc_iteration_history = []
            for item in raw_mcmc_hist:
                restored_snapshot = {
                    'num': item['num'],
                    'p_out': np.array(item['p_out']),
                    'chain': np.array(item['chain']),
                    'mcmc_res': [tuple(x) for x in item['mcmc_res']],
                    'labels': item['labels']
                }
                self.mcmc_iteration_history.append(restored_snapshot)

            if self.mcmc_iteration_history:
                history_names = [f"Iter {item['num']}" for item in self.mcmc_iteration_history]
                self.cb_history['values'] = history_names
                self.var_selected_iter.set(history_names[-1])
                self.update_gui_from_iteration_data(self.mcmc_iteration_history[-1])

            if not self.dc_iteration_history and not self.mcmc_iteration_history:
                self.has_plotted_or_fitted = False
                self.update_plots()

            messagebox.showinfo("Project Loaded", "Project and latest iteration loaded successfully!")
        except Exception as e:
            messagebox.showerror("Load Error", f"Could not load project file:\n{str(e)}")

    def on_dc_btn_click(self):
        if self.dc_running:
            self.dc_abort_requested = True
            self.lbl_dc_status.config(text="Status: Abort requested... Stopping DC.")
            return

        if not self.dc_awaiting_confirm:
            self.dc_awaiting_confirm = True
            self.btn_run_dc.config(text="Confirm (1s)...")
            self.dc_confirm_timer = self.root.after(1000, self.reset_dc_confirm_button)
        else:
            if self.dc_confirm_timer:
                self.root.after_cancel(self.dc_confirm_timer)
            self.dc_awaiting_confirm = False
            self.dc_confirm_timer = None
            self.notebook.select(self.tab_rv_res)
            self.run_iterative_dc_simulation()

    def reset_dc_confirm_button(self):
        if not self.dc_running:
            self.dc_awaiting_confirm = False
            self.dc_confirm_timer = None
            self.btn_run_dc.config(text="Run Iterative DC")

    def run_iterative_dc_simulation(self):
        if self.bjd is None:
            messagebox.showwarning("Missing Data", "Please load an observation dataset (.dat) or enable Synthetic Demo Data.")
            return

        p0 = self.get_params()
        if p0 is None:
            return

        try:
            num_iters = int(self.ent_dc_iters.get().strip().replace(',', '.'))
        except ValueError:
            messagebox.showerror("Input Error", "Please enter a valid integer for Iterations.")
            return

        self.dc_running = True
        self.dc_abort_requested = False
        self.btn_run_dc.config(text="Stop / Abort")
        self.has_plotted_or_fitted = True

        fit_mask = self.get_fit_mask()
        curr_p0 = np.array(p0, dtype=float)
        start_history_count = len(self.dc_iteration_history)

        try:
            for i in range(1, num_iters + 1):
                if self.dc_abort_requested:
                    break

                current_global_iter = start_history_count + i
                self.lbl_dc_status.config(text=f"Status: Running DC Iteration {current_global_iter}...")
                self.root.update()

                res_dict = differential_corrections_fit(
                    self.bjd, self.rv1, self.rv1_e, self.rv2, self.rv2_e, curr_p0, fit_mask
                )

                curr_p0 = res_dict['p_out']
                self.last_dc_std_err = res_dict['p_err']

                iter_snapshot = {
                    'num': current_global_iter,
                    'res_dict': res_dict
                }
                self.dc_iteration_history.append(iter_snapshot)

                history_names = [f"Iter {item['num']}" for item in self.dc_iteration_history]
                self.cb_dc_history['values'] = history_names
                self.var_selected_dc_iter.set(f"Iter {current_global_iter}")

                self.progress_dc['value'] = int((i / num_iters) * 100)

                if self.var_dc_live_update.get():
                    self.update_gui_from_dc_data(res_dict, current_global_iter)
                    self.root.update()

        finally:
            self.dc_running = False
            self.btn_run_dc.config(text="Run Iterative DC")
            self.progress_dc['value'] = 100
            total_completed = len(self.dc_iteration_history)

            if self.dc_abort_requested:
                self.lbl_dc_status.config(text=f"Status: Aborted! Preserved {total_completed} DC Iteration(s).")
                if total_completed > 0:
                    self.update_gui_from_dc_data(self.dc_iteration_history[-1]['res_dict'], total_completed)
            else:
                self.lbl_dc_status.config(text=f"Status: Total {total_completed} DC Iteration(s) Completed.")
                if not self.var_dc_live_update.get() and total_completed > 0:
                    self.update_gui_from_dc_data(self.dc_iteration_history[-1]['res_dict'], total_completed)

    def update_gui_from_dc_data(self, res_dict, num_iter):
        keys = ["P", "T0", "phase_shift", "T_peri", "e", "omega", "K1", "K2", "gamma"]
        p_out = res_dict['p_out']

        for idx, k in enumerate(keys):
            val_out = p_out[idx]
            if k in ["T0", "T_peri"] and val_out > 2000000.0:
                val_out -= 2400000.0
            
            self.param_entries[k].delete(0, tk.END)
            self.param_entries[k].insert(0, format_param_entry(k, val_out))

        for item in self.tree_dc.get_children():
            self.tree_dc.delete(item)

        param_names = ["P (days)", "T₀ (BJD)", "phase shift", "T_peri (BJD)", "e", "ω (rad)", "K₁ (km/s)", "K₂ (km/s)", "γ (km/s)"]
        for idx, key in enumerate(keys):
            in_val = res_dict['p_in'][idx]
            out_val = res_dict['p_out'][idx]
            adj_val = res_dict['p_adj'][idx]
            err_val = res_dict['p_err'][idx]

            if idx in [1, 3]:
                if in_val > 2000000.0: in_val -= 2400000.0
                if out_val > 2000000.0: out_val -= 2400000.0

            in_str = format_param_entry(key, in_val)
            out_str = format_param_entry(key, out_val)
            adj_str = f"{adj_val:.6f}"
            err_str = f"{err_val:.6f}"

            if abs(adj_val) < 3.0 * err_val and err_val > 0.0:
                row_tag = 'highlight_green'
            else:
                row_tag = 'normal'

            self.tree_dc.insert("", "end", values=(
                param_names[idx],
                in_str,
                adj_str,
                out_str,
                err_str
            ), tags=(row_tag,))

        q, a_sin_i, m1_sin3i, m2_sin3i, T_ecl_calc = calc_derived_parameters(p_out[0], p_out[1], p_out[3], p_out[4], p_out[5], p_out[6], p_out[7])
        a_sin_i_rsun = a_sin_i * 215.0932

        phys_text = f"q = {q:.6f}\n"
        phys_text += f"a*sin(i) = {a_sin_i:.6f} AU\n"
        phys_text += f"M1*sin^3(i) = {m1_sin3i:.6f} M_sun\n"
        phys_text += f"M2*sin^3(i) = {m2_sin3i:.6f} M_sun\n"
        phys_text += f"a*sin(i) = {a_sin_i_rsun:.6f} R_sun\n"
        phys_text += "------------------------------------\n"
        t_ecl_disp = T_ecl_calc - 2400000.0 if T_ecl_calc > 2000000.0 else T_ecl_calc
        phys_text += f"Calc T_ecl = {t_ecl_disp:.6f} (+2400000 BJD)"

        self.txt_physical.delete("1.0", tk.END)
        self.txt_physical.insert(tk.END, phys_text)

        fit_text = f"--- DC ITERATION {num_iter} ---\n"
        fit_text += f"Reduced Chi^2 = {res_dict['red_chi2']:.6f}\n"
        fit_text += f"Mean Residual = {res_dict['mean_res_out']:.6f} km/s\n"
        fit_text += f"Run Time = {res_dict['run_time']:.3f} s"

        self.txt_fit.delete("1.0", tk.END)
        self.txt_fit.insert(tk.END, fit_text)

        self.update_plots(p_out)

    def restore_selected_dc_iteration(self):
        selected_str = self.var_selected_dc_iter.get().strip()
        if not selected_str or not self.dc_iteration_history:
            messagebox.showwarning("No History", "No saved DC iteration history available to restore.")
            return

        try:
            iter_num = int(selected_str.replace("Iter", "").strip())
        except ValueError:
            return

        target_snapshot = next((item for item in self.dc_iteration_history if item['num'] == iter_num), None)

        if target_snapshot is not None:
            self.has_plotted_or_fitted = True
            self.update_gui_from_dc_data(target_snapshot['res_dict'], iter_num)
            total_completed = len(self.dc_iteration_history)
            self.lbl_dc_status.config(text=f"Status: Restored DC Iteration {iter_num} of {total_completed}.")
            messagebox.showinfo("Restored", f"Successfully restored state and plots from DC Iteration {iter_num}.")

    def on_mcmc_btn_click(self):
        if not HAS_EMCEE:
            messagebox.showerror("Missing Library", "emcee kütüphanesi yüklü değil!\nLütfen terminalde 'pip install emcee' çalıştırın.")
            return

        if self.mcmc_running:
            self.abort_mcmc_simulation()
            return

        if not self.mcmc_awaiting_confirm:
            self.mcmc_awaiting_confirm = True
            self.btn_run_mcmc.config(text="Confirm (1s)...")
            self.mcmc_confirm_timer = self.root.after(1000, self.reset_mcmc_confirm_button)
        else:
            if self.mcmc_confirm_timer:
                self.root.after_cancel(self.mcmc_confirm_timer)
            self.mcmc_awaiting_confirm = False
            self.mcmc_confirm_timer = None
            self.notebook.select(self.tab_mcmc)
            self.run_iterative_mcmc_simulation()

    def reset_mcmc_confirm_button(self):
        if not self.mcmc_running:
            self.mcmc_awaiting_confirm = False
            self.mcmc_confirm_timer = None
            self.btn_run_mcmc.config(text="Run Iterative MCMC")

    def abort_mcmc_simulation(self):
        self.mcmc_abort_requested = True
        self.lbl_corner_status.config(text="Status: Abort requested... Stopping cleanly.")

    def toggle_rv_legend(self):
        self.show_rv_legend = not self.show_rv_legend
        self.update_plots()

    def toggle_orbit_legend(self):
        self.show_orbit_legend = not self.show_orbit_legend
        self.update_plots()

    def reset_single_param(self, key):
        self.param_entries[key].delete(0, tk.END)
        self.param_entries[key].insert(0, str(self.initial_values[key]))
        if self.has_plotted_or_fitted:
            self.update_plots()

    def toggle_demo_data(self):
        if self.var_demo_data.get():
            np.random.seed(42)
            self.bjd = np.sort(np.random.uniform(2459000, 2459080, 45))
            true_p, true_t0, true_phase, true_tperi, true_e, true_w, true_k1, true_k2, true_g = 10.5226, 2459002.127, 0.0, 2459001.31591, 0.2437, 0.7838, 85.461, 107.958, 14.963
            v1_p, v2_p = sb2_rv_model(self.bjd, true_p, true_t0, true_phase, true_tperi, true_e, true_w, true_k1, true_k2, true_g)
            
            self.rv1_e = np.random.uniform(2.0, 3.5, size=len(self.bjd))
            self.rv2_e = np.random.uniform(2.5, 4.5, size=len(self.bjd))
            self.rv1 = v1_p + np.random.normal(0, self.rv1_e)
            self.rv2 = v2_p + np.random.normal(0, self.rv2_e)

            for k, val in self.demo_values.items():
                self.param_entries[k].delete(0, tk.END)
                self.param_entries[k].insert(0, val)

            self.has_plotted_or_fitted = False
            self.update_plots()
        else:
            self.bjd, self.rv1, self.rv1_e, self.rv2, self.rv2_e = None, None, None, None, None
            
            for k, val in self.initial_values.items():
                self.param_entries[k].delete(0, tk.END)
                self.param_entries[k].insert(0, val)
            
            self.has_plotted_or_fitted = False
            self.update_plots()

    def load_file(self):
        filepath = filedialog.askopenfilename(
            initialdir=get_initial_directory(),
            filetypes=[("Data Files", "*.dat *.txt"), ("All Files", "*.*")]
        )
        if not filepath:
            return

        try:
            valid_rows = []
            with open(filepath, 'r', encoding='utf-8', errors='ignore') as f:
                for line in f:
                    clean_line = line.split('#')[0].strip()
                    if not clean_line:
                        continue
                    parts = clean_line.replace(',', '.').split()
                    if len(parts) >= 5:
                        try:
                            row_floats = [float(p) for p in parts[:5]]
                            valid_rows.append(row_floats)
                        except ValueError:
                            continue

            if not valid_rows:
                messagebox.showerror("Format Error", "No valid numerical data points found in file.\nExpected 5 columns: BJD RV1 ERR1 RV2 ERR2")
                return

            data = np.array(valid_rows)
            self.bjd = data[:, 0]
            
            if np.all(self.bjd < 1000000.0):
                self.bjd = self.bjd + 2400000.0

            self.rv1 = data[:, 1]
            self.rv1_e = data[:, 2]
            self.rv2 = data[:, 3]
            self.rv2_e = data[:, 4]

            self.var_demo_data.set(False)

            base_name = os.path.splitext(os.path.basename(filepath))[0]
            if self.ent_sys_name.get().strip() in ["system_name", ""]:
                self.ent_sys_name.delete(0, tk.END)
                self.ent_sys_name.insert(0, base_name)

            self.has_plotted_or_fitted = False
            self.update_plots()
            messagebox.showinfo("Success", f"Data file loaded successfully! ({len(valid_rows)} observation points)")
        except Exception as e:
            messagebox.showerror("Error", f"Error reading data file:\n{str(e)}")

    def get_params(self):
        try:
            def parse_val(s):
                s_clean = str(s).replace(',', '.').replace(" x 10^", "e").replace("^", "").strip()
                return float(s_clean)

            p = parse_val(self.param_entries["P"].get())
            t0_raw = parse_val(self.param_entries["T0"].get())
            t0 = t0_raw + 2400000.0 if t0_raw < 1000000.0 and t0_raw != 0.0 else t0_raw
            phase_shift = parse_val(self.param_entries["phase_shift"].get())
            tperi_raw = parse_val(self.param_entries["T_peri"].get())
            tperi = tperi_raw + 2400000.0 if tperi_raw < 1000000.0 and tperi_raw != 0.0 else tperi_raw
            e = parse_val(self.param_entries["e"].get())
            w = parse_val(self.param_entries["omega"].get())

            k1 = parse_val(self.param_entries["K1"].get())
            k2 = parse_val(self.param_entries["K2"].get())
            gamma = parse_val(self.param_entries["gamma"].get())

            if e < 0.0 or e >= 1.0:
                messagebox.showerror("Domain Error", "Eccentricity (e) must be between 0.0 and 1.0 (0.0 inclusive).")
                return None

            return [p, t0, phase_shift, tperi, e, w, k1, k2, gamma]
        except ValueError:
            messagebox.showerror("Input Error", "Please enter valid numerical values in all input fields.")
            return None

    def get_fit_mask(self):
        keys = ["P", "T0", "phase_shift", "T_peri", "e", "omega", "K1", "K2", "gamma"]
        mask = []
        for k in keys:
            if k in ["P", "T0", "phase_shift"]:
                mask.append(False)
            else:
                mask.append(self.check_vars[k].get() if k in self.check_vars else False)
        return mask

    def run_iterative_mcmc_simulation(self):
        if self.bjd is None:
            messagebox.showwarning("Missing Data", "Please load an observation dataset (.dat) or enable Synthetic Demo Data.")
            return

        p0 = self.get_params()
        if p0 is None:
            return

        fit_mask = self.get_fit_mask()
        if not np.any(fit_mask):
            messagebox.showwarning("No Parameters Selected", "Please select at least one parameter (Adjust checkbox) to run MCMC.")
            return

        try:
            n_walkers = int(self.ent_mcmc_walkers.get().strip().replace(',', '.'))
            n_steps = int(self.ent_mcmc_steps.get().strip().replace(',', '.'))
            burn_in = int(self.ent_mcmc_burn.get().strip().replace(',', '.'))
            num_iters = int(self.ent_mcmc_iters.get().strip().replace(',', '.'))
        except ValueError:
            messagebox.showerror("Input Error", "Please enter valid integers for Walkers, Steps, Burn-in, and Iterations.")
            return

        self.mcmc_running = True
        self.mcmc_abort_requested = False
        self.btn_run_mcmc.config(text="Stop / Abort")
        self.has_plotted_or_fitted = True

        if self.last_dc_std_err is None:
            res_dc = differential_corrections_fit(self.bjd, self.rv1, self.rv1_e, self.rv2, self.rv2_e, p0, fit_mask)
            self.last_dc_std_err = res_dc['p_err']

        curr_p0 = np.array(p0, dtype=float)

        def update_progress(val):
            self.progress['value'] = val
            self.root.update()

        all_labels = [r"$P$", r"$T_0$", r"$\phi$", r"$T_{\rm peri}$", r"$e$", r"$\omega$", r"$K_1$", r"$K_2$", r"$\gamma$"]
        active_labels = [all_labels[i] for i in range(9) if fit_mask[i]]

        start_history_count = len(self.mcmc_iteration_history)

        try:
            for i in range(1, num_iters + 1):
                if self.mcmc_abort_requested:
                    break

                current_global_iter = start_history_count + i
                self.lbl_corner_status.config(text=f"Status: Running emcee Walkers (Iter {current_global_iter})...")
                self.root.update()

                chain, mcmc_res = run_mcmc_sampler(
                    self.bjd, self.rv1, self.rv1_e, self.rv2, self.rv2_e, curr_p0, fit_mask,
                    n_walkers=n_walkers, n_steps=n_steps, burn_in=burn_in,
                    initial_errs=self.last_dc_std_err,
                    progress_callback=update_progress, check_abort=lambda: self.mcmc_abort_requested
                )

                if self.mcmc_abort_requested or chain is None:
                    break

                for idx in range(9):
                    if fit_mask[idx]:
                        curr_p0[idx] = mcmc_res[idx][0]

                iter_snapshot = {
                    'num': current_global_iter,
                    'p_out': curr_p0.copy(),
                    'chain': chain.copy(),
                    'mcmc_res': list(mcmc_res),
                    'labels': active_labels
                }
                self.mcmc_iteration_history.append(iter_snapshot)

                history_names = [f"Iter {item['num']}" for item in self.mcmc_iteration_history]
                self.cb_history['values'] = history_names
                self.var_selected_iter.set(f"Iter {current_global_iter}")

                self.last_mcmc_chain = chain
                self.last_mcmc_labels = active_labels

                if self.var_live_update.get():
                    self.update_gui_from_iteration_data(iter_snapshot)
                    self.root.update()

        except Exception as err:
            messagebox.showerror("MCMC Error", f"An error occurred during MCMC sampling:\n{str(err)}")
        finally:
            self.mcmc_running = False
            self.btn_run_mcmc.config(text="Run Iterative MCMC")
            self.progress['value'] = 100
            total_completed = len(self.mcmc_iteration_history)

            if self.mcmc_abort_requested:
                self.lbl_corner_status.config(text=f"Status: Aborted! Preserved {total_completed} Iteration(s).")
                if total_completed > 0:
                    self.update_gui_from_iteration_data(self.mcmc_iteration_history[-1])
            else:
                self.lbl_corner_status.config(text=f"Status: Total {total_completed} Iteration(s) Completed.")
                if not self.var_live_update.get() and total_completed > 0:
                    self.update_gui_from_iteration_data(self.mcmc_iteration_history[-1])

    def update_gui_from_iteration_data(self, iter_snapshot):
        curr_p0 = iter_snapshot['p_out']
        mcmc_res = iter_snapshot['mcmc_res']
        num_iter = iter_snapshot['num']

        keys = ["P", "T0", "phase_shift", "T_peri", "e", "omega", "K1", "K2", "gamma"]
        param_names = ["P (days)", "T₀ (BJD)", "phase shift", "T_peri (BJD)", "e", "ω (rad)", "K₁ (km/s)", "K₂ (km/s)", "γ (km/s)"]
        fit_mask = self.get_fit_mask()

        # MCMC Sağ-Sol Hata Ortalamalarının Hesaplanması: (sigma_plus + sigma_minus) / 2
        mcmc_avg_errs = np.zeros(9)
        for idx in range(9):
            val, p_err, m_err = mcmc_res[idx]
            mcmc_avg_errs[idx] = (p_err + m_err) / 2.0
            
            if fit_mask[idx]:
                val_out = curr_p0[idx]
                if keys[idx] in ["T0", "T_peri"] and val_out > 2000000.0:
                    val_out -= 2400000.0
                self.param_entries[keys[idx]].delete(0, tk.END)
                self.param_entries[keys[idx]].insert(0, format_param_entry(keys[idx], val_out))

        # Phase Shift değerinin hesaplanıp güncellenmesi
        P, T0, _, T_peri, e, omega_rad, K1, K2, gamma = curr_p0
        nu_ecl = np.pi / 2.0 - omega_rad
        E_ecl = 2.0 * np.arctan2(np.sqrt(max(1e-12, 1.0 - e)) * np.sin(nu_ecl / 2.0),
                                 np.sqrt(1.0 + e) * np.cos(nu_ecl / 2.0))
        M_ecl = E_ecl - e * np.sin(E_ecl)
        T_ecl_calc = T_peri + (P / (2.0 * np.pi)) * M_ecl
        calc_ps = (T_ecl_calc - T0) / P
        curr_p0[2] = calc_ps
        self.param_entries["phase_shift"].delete(0, tk.END)
        self.param_entries["phase_shift"].insert(0, format_param_entry("phase_shift", calc_ps))

        self.last_dc_std_err = mcmc_avg_errs.copy()

        for item in self.tree_dc.get_children():
            self.tree_dc.delete(item)

        for idx, key in enumerate(keys):
            out_val = curr_p0[idx]
            if idx in [1, 3] and out_val > 2000000.0:
                out_val -= 2400000.0
            
            in_str = format_param_entry(key, out_val)
            out_str = format_param_entry(key, out_val)
            adj_str = "0.000000"
            err_str = f"{mcmc_avg_errs[idx]:.6f}"

            row_tag = 'highlight_green' if fit_mask[idx] else 'normal'

            self.tree_dc.insert("", "end", values=(
                param_names[idx],
                in_str,
                adj_str,
                out_str,
                err_str
            ), tags=(row_tag,))

        q, a_sin_i, m1_sin3i, m2_sin3i, T_ecl_calc = calc_derived_parameters(curr_p0[0], curr_p0[1], curr_p0[3], curr_p0[4], curr_p0[5], curr_p0[6], curr_p0[7])
        a_sin_i_rsun = a_sin_i * 215.0932

        phys_text = f"q = {q:.6f}\n"
        phys_text += f"a*sin(i) = {a_sin_i:.6f} AU\n"
        phys_text += f"M1*sin^3(i) = {m1_sin3i:.6f} M_sun\n"
        phys_text += f"M2*sin^3(i) = {m2_sin3i:.6f} M_sun\n"
        phys_text += f"a*sin(i) = {a_sin_i_rsun:.6f} R_sun\n"
        phys_text += "------------------------------------\n"
        t_ecl_disp = T_ecl_calc - 2400000.0 if T_ecl_calc > 2000000.0 else T_ecl_calc
        phys_text += f"Calc T_ecl = {t_ecl_disp:.6f} (+2400000 BJD)"

        self.txt_physical.delete("1.0", tk.END)
        self.txt_physical.insert(tk.END, phys_text)

        mcmc_text = f"--- emcee MCMC ITERATION {num_iter} (%16, %50, %84) ---\n"
        names = ["P", "T0", "phase shift", "T_peri", "e", "omega", "K1", "K2", "Gamma"]
        for idx, name in enumerate(names):
            val, p_err, m_err = mcmc_res[idx]
            avg_err = mcmc_avg_errs[idx]
            if idx in [1, 3] and val > 2000000.0:
                val -= 2400000.0
            val_str = format_param_entry(keys[idx], val)
            mcmc_text += f"{name} = {val_str} (+{p_err:.5f}/-{m_err:.5f}) [Avg Err: ±{avg_err:.5f}]\n"

        self.txt_fit.insert(tk.END, mcmc_text + "\n")
        self.txt_fit.see(tk.END)

        self.last_mcmc_chain = iter_snapshot['chain']
        self.last_mcmc_labels = iter_snapshot['labels']

        self.has_plotted_or_fitted = True
        self.update_plots(curr_p0)
        self.plot_corner_in_tab()

    def restore_selected_iteration(self):
        selected_str = self.var_selected_iter.get().strip()
        if not selected_str or not self.mcmc_iteration_history:
            messagebox.showwarning("No History", "No saved MCMC iteration history available to restore.")
            return

        try:
            iter_num = int(selected_str.replace("Iter", "").strip())
        except ValueError:
            return

        target_snapshot = next((item for item in self.mcmc_iteration_history if item['num'] == iter_num), None)

        if target_snapshot is not None:
            self.has_plotted_or_fitted = True
            self.update_gui_from_iteration_data(target_snapshot)
            total_completed = len(self.mcmc_iteration_history)
            self.lbl_corner_status.config(text=f"Status: Restored MCMC Iteration {iter_num} of {total_completed}.")
            messagebox.showinfo("Restored", f"Successfully restored state and plots from MCMC Iteration {iter_num}.")

    def plot_corner_in_tab(self):
        if self.last_mcmc_chain is None or len(self.last_mcmc_chain) == 0:
            return

        self.fig_corner.clear()
        sys_name = self.ent_sys_name.get().strip()
        chain = self.last_mcmc_chain
        labels = self.last_mcmc_labels
        n_dim = chain.shape[1]

        axes = self.fig_corner.subplots(n_dim, n_dim)
        if n_dim == 1:
            axes = np.array([[axes]])

        for i in range(n_dim):
            for j in range(n_dim):
                ax = axes[i, j]

                ax.xaxis.get_major_formatter().set_useOffset(False)
                ax.yaxis.get_major_formatter().set_useOffset(False)

                if i < j:
                    ax.set_visible(False)
                elif i == j:
                    data = chain[:, i]
                    counts, bins = np.histogram(data, bins=35, density=True)
                    bin_centers = 0.5 * (bins[:-1] + bins[1:])
                    
                    smooth_counts = ndimage.gaussian_filter1d(counts, sigma=1.2)
                    ax.plot(bin_centers, smooth_counts, color='#1f77b4', lw=1.5)
                    ax.fill_between(bin_centers, smooth_counts, color='#1f77b4', alpha=0.2)

                    q16, q50, q84 = np.percentile(data, [16, 50, 84])
                    ax.axvline(q50, color='#d9534f', linestyle='-', linewidth=1.2)
                    ax.axvline(q16, color='#d9534f', linestyle='--', linewidth=0.9)
                    ax.axvline(q84, color='#d9534f', linestyle='--', linewidth=0.9)

                    plus_err = q84 - q50
                    minus_err = q50 - q16
                    ax.set_title(f"{labels[i]} = ${q50:.4f}_{{-{minus_err:.4f}}}^{{+{plus_err:.4f}}}$", fontsize=7)
                    ax.set_yticks([])
                else:
                    x = chain[:, j]
                    y = chain[:, i]

                    H, xedges, yedges = np.histogram2d(x, y, bins=40)
                    H_smooth = ndimage.gaussian_filter(H.T, sigma=1.5)
                    X, Y = np.meshgrid(0.5 * (xedges[:-1] + xedges[1:]), 0.5 * (yedges[:-1] + yedges[1:]))

                    ax.contourf(X, Y, H_smooth, levels=7, cmap='Blues', alpha=0.85)
                    ax.contour(X, Y, H_smooth, levels=7, colors='#2c3e50', linewidths=0.5, alpha=0.7)

                if i == n_dim - 1:
                    ax.set_xlabel(labels[j], fontsize=8)
                    ax.tick_params(axis='x', rotation=45, labelsize=6)
                else:
                    ax.set_xticklabels([])

                if j == 0 and i != 0:
                    ax.set_ylabel(labels[i], fontsize=8)
                    ax.tick_params(axis='y', labelsize=6)
                elif j != 0:
                    ax.set_yticklabels([])

                ax.tick_params(axis='both', which='both', length=2)

        self.fig_corner.suptitle(f"{sys_name} - emcee MCMC Posterior Distribution Corner Plot", fontsize=10, fontweight='bold')
        self.fig_corner.tight_layout(pad=1.2)
        self.canvas_corner.draw()

    def on_phase_slider_change(self, val):
        phase_val = float(val)
        self.lbl_phase_val.config(text=f"{phase_val:.2f}")
        params = self.get_params()
        if params is not None:
            self.draw_2d_orbit(params, phase_val=phase_val)

    def update_plots(self, params=None):
        if params is None:
            params = self.get_params()
        if params is not None and self.bjd is not None:
            self.draw_rv_and_oc(params)
            self.draw_2d_orbit(params, phase_val=float(self.phase_slider.get()))

    # -------------------------------------------------------------------------
    # PLOTTING MOTORS
    # -------------------------------------------------------------------------
    def draw_rv_and_oc(self, params):
        P, T0, phase_shift, T_peri, e, omega_rad, K1, K2, gamma = params

        bjd_full = np.where(self.bjd < 1000000.0, self.bjd + 2400000.0, self.bjd) if self.bjd is not None else None
        phase = (((bjd_full - T0) / P) - phase_shift) % 1.0 if (P > 0 and bjd_full is not None) else np.zeros_like(self.bjd)
        sys_name = self.ent_sys_name.get().strip()

        self.ax_rv.clear()
        self.ax_rv.errorbar(phase, self.rv1, yerr=self.rv1_e, fmt='o', color='#d9534f', ecolor='#f0ad4e', elinewidth=1, capsize=2, label='Primary (Obs)')
        self.ax_rv.errorbar(phase, self.rv2, yerr=self.rv2_e, fmt='s', color='#0275d8', ecolor='#5bc0de', elinewidth=1, capsize=2, label='Secondary (Obs)')

        should_render_model = self.has_plotted_or_fitted and self.var_show_model.get()

        if should_render_model:
            phase_dense = np.linspace(0, 1, 500)
            t_dense = T0 + (phase_dense + phase_shift) * P
            v1_model, v2_model = sb2_rv_model(t_dense, P, T0, phase_shift, T_peri, e, omega_rad, K1, K2, gamma)

            self.ax_rv.plot(phase_dense, v1_model, color='#a94442', linewidth=2, label='Primary Model')
            self.ax_rv.plot(phase_dense, v2_model, color='#31708f', linewidth=2, label='Secondary Model')

            self.ax_rv.axhline(gamma, color='gray', linestyle='--', alpha=0.7, label=r'$\gamma$ (Systemic Velocity)')

            v1_obs_mod, v2_obs_mod = sb2_rv_model(bjd_full, P, T0, phase_shift, T_peri, e, omega_rad, K1, K2, gamma)
            oc1 = self.rv1 - v1_obs_mod
            oc2 = self.rv2 - v2_obs_mod

            self.ax_oc.clear()
            self.ax_oc.errorbar(phase, oc1, yerr=self.rv1_e, fmt='o', color='#d9534f', alpha=0.8, capsize=2)
            self.ax_oc.errorbar(phase, oc2, yerr=self.rv2_e, fmt='s', color='#0275d8', alpha=0.8, capsize=2)
            self.ax_oc.axhline(0, color='black', linestyle='-', linewidth=1)
        else:
            self.ax_oc.clear()
            self.ax_oc.axhline(0, color='black', linestyle='-', linewidth=1)

        self.ax_rv.set_ylabel("Radial Velocity (km/s)", fontsize=9)
        self.ax_rv.set_xlabel("Orbital Phase", fontsize=9)
        self.ax_rv.tick_params(labelbottom=True)
        self.ax_rv.set_title(f"{sys_name} - SB2 Radial Velocity Curve & Fit", fontsize=10, fontweight='bold')
        
        if self.show_rv_legend:
            self.ax_rv.legend(loc='upper right', fontsize=8)
            
        self.ax_rv.grid(True, linestyle=':', alpha=0.6)

        self.ax_oc.set_xlabel("Orbital Phase", fontsize=9)
        self.ax_oc.set_ylabel("O - C (km/s)", fontsize=9)
        self.ax_oc.grid(True, linestyle=':', alpha=0.6)

        self.canvas_rv.draw()

    def draw_2d_orbit(self, params, phase_val=0.0):
        P, T0, phase_shift, T_peri, e, omega_rad, K1, K2, gamma = params

        nu_arr = np.linspace(0, 2 * np.pi, 300)
        a1, a2 = K1, K2

        denom = 1.0 + e * np.cos(nu_arr)
        r1 = (a1 * (1.0 - e**2)) / denom if np.all(denom != 0) else np.zeros_like(nu_arr)
        r2 = (a2 * (1.0 - e**2)) / denom if np.all(denom != 0) else np.zeros_like(nu_arr)

        eff_omega = omega_rad

        x1 = -r1 * np.cos(nu_arr + eff_omega)
        y1 = -r1 * np.sin(nu_arr + eff_omega)

        x2 = r2 * np.cos(nu_arr + eff_omega)
        y2 = r2 * np.sin(nu_arr + eff_omega)

        M_current = 2.0 * np.pi * phase_val
        nu_current = true_anomaly(M_current, e)

        denom_c = 1.0 + e * np.cos(nu_current)
        r1_c = (a1 * (1.0 - e**2)) / denom_c if denom_c != 0 else 0.0
        r2_c = (a2 * (1.0 - e**2)) / denom_c if denom_c != 0 else 0.0

        x1_c = -r1_c * np.cos(nu_current + eff_omega)
        y1_c = -r1_c * np.sin(nu_current + eff_omega)

        x2_c = r2_c * np.cos(nu_current + eff_omega)
        y2_c = r2_c * np.sin(nu_current + eff_omega)

        self.ax_orbit.clear()
        self.ax_orbit.plot(0, 0, marker='+', color='black', markersize=12, markeredgewidth=2, label='Barycenter (COM)')

        self.ax_orbit.plot(x1, y1, color='#d9534f', linestyle='-', alpha=0.6, label='Primary Orbit')
        self.ax_orbit.plot(x2, y2, color='#0275d8', linestyle='--', alpha=0.6, label='Secondary Orbit')

        r1_p = (a1 * (1.0 - e**2)) / (1.0 + e) if (1.0 + e) != 0 else 0.0
        x1_p = -r1_p * np.cos(eff_omega)
        y1_p = -r1_p * np.sin(eff_omega)
        self.ax_orbit.plot(x1_p, y1_p, 'o', color='darkred', markersize=6, label='Periastron')

        self.ax_orbit.plot([x1_c, x2_c], [y1_c, y2_c], color='gray', linestyle=':', alpha=0.7)
        self.ax_orbit.plot(x1_c, y1_c, 'o', color='red', markersize=11, markeredgecolor='black', label=f'Primary (Phase={phase_val:.2f})')
        self.ax_orbit.plot(x2_c, y2_c, 's', color='blue', markersize=10, markeredgecolor='black', label=f'Secondary (Phase={phase_val:.2f})')

        self.ax_orbit.set_aspect('equal', 'box')
        self.ax_orbit.set_xlabel("Relative Position X (arb. units)", fontsize=9)
        self.ax_orbit.set_ylabel("Relative Position Y (arb. units)", fontsize=9)

        sys_name = self.ent_sys_name.get().strip()
        omega_deg = np.degrees(omega_rad)
        self.ax_orbit.set_title(f"{sys_name} - 2D Orbital Motion Plane (Phase: {phase_val:.2f} | e={e:.2f}, ω={omega_deg:.1f}°)", fontsize=10, fontweight='bold')
        
        if self.show_orbit_legend:
            self.ax_orbit.legend(loc='upper right', fontsize=8)
            
        self.ax_orbit.grid(True, linestyle=':', alpha=0.6)

        self.canvas_orbit.draw()

# =============================================================================
# APPLICATION LAUNCHER
# =============================================================================
if __name__ == "__main__":
    root = tk.Tk()
    app = SB2OrbitalAnalyzerGUI(root)
    root.mainloop()
