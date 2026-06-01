import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import glob
import os
from scipy.optimize import curve_fit, minimize, nnls
from scipy.interpolate import interp1d

F_START = 10.0   # Hz
F_END   = 1000.0 # Hz

def load_frf_csvs(folder: str, cylinder_d: int, mass: int, condition: str) -> tuple[np.ndarray, np.ndarray]:
    """For paths like: <folder>/<cylinder_d>mm/<condition>/<mass>g_run*_FRF.csv"""
    search_path = os.path.join(folder, f"{cylinder_d}mm", condition, f"{mass}g_run*_FRF.csv")
    files = sorted(glob.glob(search_path))
    if not files:
        raise FileNotFoundError(f"No files found for pattern: {search_path}")

    H_list = [] 
    f = None
    for fp in files:
        df = pd.read_csv(fp)
        if f is None:
            f = df["frequency_Hz"].to_numpy()
        H = df["H_laser_real"].to_numpy() + 1j * df["H_laser_imag"].to_numpy()
        H_list.append(H)

    H_all = np.column_stack(H_list)
    print(f"  Loaded {len(files)} run(s) from: {os.path.dirname(search_path)}")
    return f, H_all


def band_mask(f: np.ndarray, f_start: float, f_end: float) -> np.ndarray:
    return (f >= f_start) & (f <= f_end)

def plot_amplitude(f, H, title, color = "steelblue", mag_avg=None, mag_std_db=None, mask=None ):
    plt.figure(figsize=(8, 4))
    plt.semilogy(f, np.abs(H[mask]), color=color)
    if mag_avg is not None and mag_std_db is not None:
        plt.fill_between(
        f,
        mag_avg - mag_std_db,
        mag_avg + mag_std_db,
        color="C0",
        alpha=0.25,
        label="Variance band (±1SD)",)
    plt.xlabel("Frequency (Hz)")
    plt.ylabel("|H|")
    plt.title(title)
    plt.grid(True, which="both", ls="--", alpha=0.5)
    plt.tight_layout()

def load_transfer_csv(folder, thickness_mm, mass_g):
    """
    Load a transfer function CSV.
    Expected path: <folder>/<cylinder_d>mm/<mass_g>g_transfer.csv
    Adapt the pattern below if your naming differs.
    """
    pattern = os.path.join(
        folder,
        f"{thickness_mm}mm",
        f"{mass_g}g_transfer.csv"
    )
    files = sorted(glob.glob(pattern))
    if not files:
        raise FileNotFoundError(f"No transfer CSV found: {pattern}")
    # Use first match (or averaged file if you saved one)
    df = pd.read_csv(files[0])
    f  = df["frequency_Hz"].to_numpy()
    H  = df["H_transfer_real"].to_numpy() + 1j * df["H_transfer_imag"].to_numpy()
    return f, H

def sdof_model_simple(omega, omega_0, eta):
    """Pure mass model: H = omega^2 / (omega_0^2 - omega^2 + 2j*eta*omega_0*omega)"""
    return omega**2 / (omega_0**2 - omega**2 + 2j * eta * omega_0 * omega)

def sdof_transmissibility(omega, omega_0, eta):
    """Base-excitation transmissibility: H = omega_0^2 / (omega_0^2 - omega^2 + 2j*eta*omega_0*omega).
    Goes to 1 at DC and 0 at high frequency — appropriate for X_inner/X_outer."""
    return omega_0**2 / (omega_0**2 - omega**2 + 2j * eta * omega_0 * omega)

def sdof_model_general(omega, omega_0, eta, c1, c2):
    """Two-component model: H = (c1*omega^2 + c2*omega_0^2) / D.
    c1 controls the high-frequency (mass) level, c2 controls the DC plateau."""
    D = omega_0**2 - omega**2 + 2j * eta * omega_0 * omega
    return (c1 * omega**2 + c2 * omega_0**2) / D

def _solve_c1_c2(omega, omega_0, eta, H_meas):
    """Solve for (c1, c2) >= 0 minimising ||H_meas - c1*h1 - c2*h2||^2 (non-negative LS)."""
    D  = omega_0**2 - omega**2 + 2j * eta * omega_0 * omega
    h1 = omega**2   / D
    h2 = omega_0**2 / D
    A  = np.column_stack([
        np.concatenate([h1.real, h1.imag]),
        np.concatenate([h2.real, h2.imag]),
    ])
    b  = np.concatenate([H_meas.real, H_meas.imag])
    c, _ = nnls(A, b)
    return float(c[0]), float(c[1])

def sdof_model(omega, omega_0, eta, A, alpha):
    """
    Extended SDOF model with amplitude scaling and low-frequency correction.
    alpha > 0 gives a finite DC plateau; alpha=0 recovers the pure mass model.
    """
    return A * (omega**2 + alpha) / (omega_0**2 - omega**2 + 2j * eta * omega_0 * omega)

def sdof_real_imag(omega, omega_0, eta, A, alpha):
    H = sdof_model(omega, omega_0, eta, A, alpha)
    return np.concatenate([H.real, H.imag])

def fit_sdof(f, H, m_kg, f_start=F_START, f_end=F_END):
    mask  = (f >= f_start) & (f <= f_end)
    f_fit = f[mask]
    H_fit = H[mask]
    omega = 2 * np.pi * f_fit

    peak_idx      = np.argmax(np.abs(H_fit))
    omega_0_guess = omega[peak_idx] if peak_idx > 0 else 2 * np.pi * 100
    A_guess       = float(np.abs(H_fit[peak_idx]))
    # alpha guess: match the low-frequency plateau H_low ≈ A*alpha/omega_0²
    H_low_guess   = float(np.abs(H_fit[0]))
    alpha_guess   = max((H_low_guess / A_guess) * omega_0_guess**2, 1.0)
    p0 = [omega_0_guess, 0.1, A_guess, alpha_guess]

    y_data = np.concatenate([H_fit.real, H_fit.imag])

    try:
        popt, pcov = curve_fit(
            sdof_real_imag,
            omega,
            y_data,
            p0=p0,
            bounds=(
                [2*np.pi*f_start, 1e-4,    0,    0],
                [2*np.pi*f_end,   10.0, np.inf, (2*np.pi*f_end)**2]
            ),
            maxfev=20000
        )
        omega_0_fit, eta_fit, A_fit, alpha_fit = popt
        perr = np.sqrt(np.diag(pcov))

        H_model  = sdof_model(omega, omega_0_fit, eta_fit, A_fit, alpha_fit)
        residual = np.mean(np.abs(H_fit - H_model)**2) / np.mean(np.abs(H_fit)**2)

        return {
            "omega_0":     omega_0_fit,
            "f0_Hz":       omega_0_fit / (2 * np.pi),
            "eta":         eta_fit,
            "A":           A_fit,
            "alpha":       alpha_fit,
            "k_Nm":        omega_0_fit**2 * m_kg,
            "DC_plateau":  A_fit * alpha_fit / omega_0_fit**2,
            "residual":    residual,
            "err_omega_0": perr[0],
            "err_eta":     perr[1],
            "f":           f_fit,
            "H_meas":      H_fit,
            "H_model":     H_model,
        }
    except RuntimeError as e:
        print(f"  Fit failed: {e}")
        return None
    
def fit_joint(data_per_mass, f_start=F_START, f_end=F_END):
    """
    Joint fit over all masses for one thickness.
    Shared parameters: k, eta.
    Per-mass parameters: c1, c2 (solved analytically via _solve_c1_c2).
    Model: H = (c1*omega^2 + c2*omega_0^2) / D — covers both DC plateau and resonance.
    """
    segments = []
    for f, H, m_kg in data_per_mass:
        mask  = (f >= f_start) & (f <= f_end)
        omega = 2 * np.pi * f[mask]
        segments.append((omega, H[mask], m_kg))

    def residuals(params):
        k, eta = params
        if k <= 0 or eta <= 0:
            return 1e10
        total = 0.0
        for omega, H_meas, m_kg in segments:
            omega_0 = np.sqrt(k / m_kg) if m_kg > 0 else np.sqrt(k / 1e-6)
            c1, c2  = _solve_c1_c2(omega, omega_0, eta, H_meas)
            H_model = sdof_model_general(omega, omega_0, eta, c1, c2)
            err     = H_meas - H_model
            total  += np.mean(np.abs(err)**2) / np.mean(np.abs(H_meas)**2)
        return total

    # omega in segments is already in rad/s, so k_guess = omega_peak^2 * m
    k_guess = np.mean([
        omega[np.argmax(np.abs(H_meas))]**2 * m_kg
        for omega, H_meas, m_kg in segments if m_kg > 0
    ])
    p0 = [max(k_guess, 1.0), 0.2]

    result = minimize(residuals, p0, method="Nelder-Mead",
                      options={"xatol": 1e-6, "fatol": 1e-8, "maxiter": 100000})

    k_fit, eta_fit = result.x

    # Store per-mass coefficients for plotting
    c_per_mass = {}
    for omega, H_meas, m_kg in segments:
        omega_0 = np.sqrt(k_fit / m_kg) if m_kg > 0 else np.sqrt(k_fit / 1e-6)
        c_per_mass[m_kg] = _solve_c1_c2(omega, omega_0, eta_fit, H_meas)

    return {
        "k_Nm":        k_fit,
        "eta":         eta_fit,
        "residual":    result.fun,
        "f0_per_mass": {
            m_kg: np.sqrt(k_fit / m_kg) / (2*np.pi) if m_kg > 0 else np.nan
            for _, _, m_kg in segments
        },
        "c_per_mass":  c_per_mass,
        "segments":    segments,
        "k_fit":       k_fit,
        "eta_fit":     eta_fit,
    }

def smooth_transfer(H, window_size=10):
    """
    Apply a moving average to real and imaginary parts separately,
    then reconstruct the complex FRF.
    """
    kernel = np.ones(window_size) / window_size
    H_real_smooth = np.convolve(H.real, kernel, mode='same')
    H_imag_smooth = np.convolve(H.imag, kernel, mode='same')
    return H_real_smooth + 1j * H_imag_smooth