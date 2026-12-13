"""Fourth-order adiabatic WKB initial state and fourth-order energy subtraction for the vector zero mode.

The background is the existing r=0.005 radion FRW tracker. The calculation
uses the transverse zero mode of the independent 5D U(1) gauge field and
does not identify it with the metric KK graviphoton.
"""
import csv
import importlib.util
import math
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, simpson, solve_ivp
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parents[1]
FRW_PATH = ROOT / "research/radion_frw_h4_tracker_integration_2026-12-12.py"
DATA_PATH = ROOT / "research/data/radion_frw_h4_tracker_2026-12-12.csv"
MODE_OUT = ROOT / "research/data/radion_vector_zero_mode_production_2026-12-13.csv"
BUDGET_OUT = ROOT / "research/data/radion_vector_zero_mode_energy_budget_2026-12-13.csv"

spec = importlib.util.spec_from_file_location("frw_reference", FRW_PATH)
frw = importlib.util.module_from_spec(spec)
if spec is None or spec.loader is None:
    raise RuntimeError("Cannot load the reference FRW model.")
spec.loader.exec_module(frw)

R = 0.005
M4 = float(frw.M4)
BETA = math.sqrt(2.0 / 3.0)
K_IR_DIAGNOSTIC = (0.5, 0.75, 1.0)
K_ADIABATIC_GRID = (1.25, 1.35, 1.40, 1.45)
K_LOG_GRID = tuple(np.geomspace(1.5, 30.0, 20))
K_GRID = tuple(sorted(set(K_IR_DIAGNOSTIC + K_ADIABATIC_GRID + K_LOG_GRID)))
PARTICLE_CUTOFFS = (0.5, 0.75, 1.0, 1.25, 1.5, 2.0)
RENORMALIZED_BAND = (1.25, 10.0)
RTOL = 2.0e-11
ATOL = 2.0e-13
MAX_STEP = 0.1


def reference_window():
    with DATA_PATH.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    row = next(
        row for row in rows
        if abs(float(row["mass_ratio_r"]) - R) < 1e-14
    )
    return {
        "x0": float(row["x_window_lower"]),
        "x1": float(row["x_window_upper"]),
        "T0": float(row["T_rad_start_GeV"]),
        "H0": float(row["H_start_GeV"]),
        "H1": float(row["H_end_GeV"]),
        "T1": float(row["T_rad_end_GeV"]),
        "N_expected": float(row["FRW_efolds"]),
    }


def integrate_background(x0, x1):
    lam0 = frw.lambda_eff(x0, R)
    X0 = math.sqrt(8.0 / 3.0) / lam0
    Y0 = math.sqrt(4.0 / 3.0) / lam0
    Om0 = 1.0 - X0 * X0 - Y0 * Y0
    u0, u1 = math.log(x0), math.log(x1)

    def rhs(u, state):
        X, Y, Om, N = map(float, state)
        x = math.exp(u)
        lam = frw.lambda_eff(x, R)
        epsilon = 3.0 * X * X + 2.0 * Om
        X_N = (
            -3.0 * X
            + math.sqrt(3.0 / 2.0) * lam * Y * Y
            + epsilon * X
        )
        Y_N = Y * (-math.sqrt(3.0 / 2.0) * lam * X + epsilon)
        Om_N = Om * (-4.0 + 2.0 * epsilon)
        return [X_N / (2.0 * X), Y_N / (2.0 * X),
                Om_N / (2.0 * X), 1.0 / (2.0 * X)]

    solution = solve_ivp(
        rhs, (u0, u1), [X0, Y0, Om0, 0.0],
        method="DOP853", rtol=1.0e-12, atol=1.0e-14,
        max_step=0.003, dense_output=True,
    )
    if not solution.success:
        raise RuntimeError(solution.message)

    raw_u = np.linspace(u0, u1, 8001)
    X_raw, Y_raw, Om_raw, N_raw = solution.sol(raw_u)
    if np.any(np.diff(N_raw) <= 0.0):
        raise ArithmeticError("The tracker e-fold coordinate is not monotone.")

    N = np.linspace(float(N_raw[0]), float(N_raw[-1]), 8001)
    u_of_N = CubicSpline(N_raw, raw_u)
    X = CubicSpline(N_raw, X_raw)(N)
    Y = CubicSpline(N_raw, Y_raw)(N)
    Om = CubicSpline(N_raw, Om_raw)(N)
    u = u_of_N(N)
    x = np.exp(u)
    lam = np.array([frw.lambda_eff(float(xx), R) for xx in x])

    epsilon = 3.0 * X * X + 2.0 * Om
    X_N = (
        -3.0 * X
        + np.sqrt(3.0 / 2.0) * lam * Y * Y
        + epsilon * X
    )
    pump = X_N + (1.0 - epsilon) * X + X * X

    epsilon_spline = CubicSpline(N, epsilon)
    pump_spline = CubicSpline(N, pump)
    X_spline = CubicSpline(N, X)
    A = X_N + (1.0 - epsilon) * X
    A_spline = CubicSpline(N, A)

    epsilon_N = epsilon_spline.derivative()(N)
    pump_N = pump_spline.derivative()(N)
    pump_NN = pump_spline.derivative(2)(N)

    # K = k/(aH), so d ln K/dN = epsilon_H - 1.
    G = np.exp(cumulative_trapezoid(epsilon - 1.0, N, initial=0.0))
    G_spline = CubicSpline(N, G)

    return {
        "N": N, "Nf": float(N[-1]), "x0": x0, "x1": x1,
        "epsilon": epsilon, "pump": pump, "X": X, "Y": Y, "Om": Om,
        "epsilon_spline": epsilon_spline,
        "pump_spline": pump_spline,
        "X_spline": X_spline,
        "A_spline": A_spline,
        "epsilon_N": epsilon_N,
        "pump_N": pump_N,
        "pump_NN": pump_NN,
        "G": G, "G_spline": G_spline,
    }


def fourth_order_adiabatic_wkb(K0, bg):
    N = bg["N"]
    G = bg["G"]
    epsilon = bg["epsilon"]
    pump = bg["pump"]
    pump_N = bg["pump_N"]
    pump_NN = bg["pump_NN"]
    epsilon_N = bg["epsilon_N"]

    K = K0 * G
    d = epsilon - 1.0
    z = pump / (K * K)
    z_N = (pump_N - 2.0 * d * pump) / (K * K)
    z_NN = (
        pump_NN - 4.0 * d * pump_N
        + (4.0 * d * d - 2.0 * epsilon_N) * pump
    ) / (K * K)

    omega = np.sqrt(1.0 - z)
    if np.any(omega <= 0.0):
        raise ArithmeticError(f"Non-positive oscillator frequency for K0={K0}.")

    omega_N = -z_N / (2.0 * omega)
    omega_NN = -z_NN / (2.0 * omega) - z_N * z_N / (4.0 * omega**3)
    omega_s = omega_N / K
    omega_ss = (omega_NN - d * omega_N) / (K * K)

    # Second adiabatic order: W = omega - omega''/(4 omega^2)
    # + 3 omega'^2/(8 omega^3), with s = k eta.
    W = omega - omega_ss / (4.0 * omega**2) + 3.0 * omega_s**2 / (8.0 * omega**3)
    W_spline = CubicSpline(N, W)
    W_s = W_spline.derivative()(N) / K
    return W, W_s, W_spline


def solve_mode(K0, bg):
    Nf = bg["Nf"]
    epsilon_spline = bg["epsilon_spline"]
    pump_spline = bg["pump_spline"]

    W, W_s, W_spline = fourth_order_adiabatic_wkb(K0, bg)
    W0 = float(W[0])
    W_s0 = float(W_s[0])
    y0 = 1.0 / math.sqrt(2.0 * W0)
    g0 = W_s0 / (2.0 * W0)
    y_s0 = (-g0 - 1j * W0) * y0

    def rhs(s, state):
        n, k_dimensionless, yr, yi, ysr, ysi = state
        n_eval = min(max(float(n), 0.0), Nf)
        epsilon = float(epsilon_spline(n_eval))
        pump = float(pump_spline(n_eval))
        omega2 = 1.0 - pump / (k_dimensionless * k_dimensionless)
        if omega2 <= 0.0:
            raise ArithmeticError("A tachyonic vector interval was encountered.")
        # Correct chain rule for s=k eta:
        # dN/ds=1/K and dK/ds=epsilon_H-1.
        return [
            1.0 / k_dimensionless,
            epsilon - 1.0,
            ysr, ysi,
            -omega2 * yr, -omega2 * yi,
        ]

    def endpoint(s, state):
        return state[0] - Nf
    endpoint.terminal = True
    endpoint.direction = 1

    result = solve_ivp(
        rhs, (0.0, 1.0e7),
        [0.0, float(K0), y0.real, y0.imag, y_s0.real, y_s0.imag],
        method="DOP853", rtol=RTOL, atol=ATOL, max_step=MAX_STEP,
        events=endpoint,
    )
    if not result.success or len(result.t_events[0]) != 1:
        raise RuntimeError(f"Mode integration failed for K0={K0}: {result.message}")

    Nf_num, Kf, yr, yi, ysr, ysi = result.y[:, -1]
    y = yr + 1j * yi
    y_s = ysr + 1j * ysi

    Wf = float(W_spline(Nf))
    W_Nf = float(W_spline.derivative()(Nf))
    W_sf = W_Nf / Kf
    gf = W_sf / (2.0 * Wf)
    u = 1.0 / math.sqrt(2.0 * Wf)
    u_s = (-gf - 1j * Wf) * u

    beta = (u * y_s - u_s * y) / 1j
    alpha = (y * np.conj(u_s) - y_s * np.conj(u)) / 1j
    wronskian_initial = -float(np.imag(np.conj(y0) * y_s0))
    wronskian_final = -float(np.imag(np.conj(y) * y_s))

    Xf = float(bg["X_spline"](Nf))
    Kf_energy = Kf
    energy_mode = abs(y_s - (Xf / Kf_energy) * y)**2 + abs(y)**2

    epsilon_f = float(bg["epsilon_spline"](Nf))
    A_f = float(bg["A_spline"](Nf))
    A_Nf = float(bg["A_spline"].derivative()(Nf))
    counterterm_4 = (
        3.0 * Xf**4
        - 2.0 * Xf * (A_Nf + 2.0 * (1.0 - epsilon_f) * A_f)
        + A_f**2
    ) / 8.0
    energy_adiabatic_0_4 = (
        1.0 + Xf**2 / (2.0 * Kf_energy**2)
        + counterterm_4 / Kf_energy**4
    )

    return {
        "K_initial": float(K0),
        "K_final": float(Kf),
        "WKB4_frequency_initial": W0,
        "initial_adiabaticity_WKB4": abs(W_s0) / (W0 * W0),
        "occupation_beta_squared": float(abs(beta)**2),
        "alpha_squared": float(abs(alpha)**2),
        "wronskian_initial": wronskian_initial,
        "wronskian_final": wronskian_final,
        "wronskian_drift": wronskian_final - 0.5,
        "dimensionless_energy_mode": float(energy_mode),
        "dimensionless_energy_adiabatic_0_4": float(energy_adiabatic_0_4),
        "dimensionless_energy_subtracted": float(energy_mode - energy_adiabatic_0_4),
        "solver_nfev": int(result.nfev),
    }


def particle_integral(rows, K_min):
    selected = [row for row in rows if row["K_initial"] >= K_min]
    K = np.array([row["K_initial"] for row in selected], dtype=float)
    n = np.array([row["occupation_beta_squared"] for row in selected], dtype=float)
    if len(K) < 4:
        raise ArithmeticError("Insufficient spectral samples for Simpson integration.")
    integral_grid = float(simpson(K**4 * n, x=np.log(K)))

    tail_slope = -float(np.polyfit(np.log(K[-7:]), np.log(n[-7:]), 1)[0])
    if tail_slope <= 4.0:
        raise ArithmeticError("The fitted particle-spectrum tail is not integrable.")
    tail = float(K[-1]**4 * n[-1] / (tail_slope - 4.0))
    return integral_grid + tail, integral_grid, tail, tail_slope


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0].keys()), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def main():
    reference = reference_window()
    bg = integrate_background(reference["x0"], reference["x1"])
    Nf = bg["Nf"]
    if abs(Nf - reference["N_expected"]) > 5.0e-5:
        raise ArithmeticError("The reproduced FRW duration differs from the reference.")

    rows = []
    for K0 in K_GRID:
        row = solve_mode(float(K0), bg)
        rows.append(row)
        if abs(row["K_final"] / (row["K_initial"] * bg["G"][-1]) - 1.0) > 2.0e-7:
            raise ArithmeticError("K evolution failed the independent background check.")
        if abs(row["wronskian_final"] - 0.5) > 2.0e-8:
            raise ArithmeticError("Canonical Wronskian drift exceeded tolerance.")
        print(
            f"K0={row['K_initial']:.6g} Kf={row['K_final']:.6g} "
            f"beta2={row['occupation_beta_squared']:.6e} "
            f"adiabaticity4={row['initial_adiabaticity_WKB4']:.3e}",
            flush=True,
        )

    mode_rows = [
        {key: row[key] for key in (
            "K_initial", "K_final", "WKB2_frequency_initial",
            "initial_adiabaticity_WKB2", "occupation_beta_squared",
            "alpha_squared", "wronskian_initial", "wronskian_final",
            "wronskian_drift", "solver_nfev",
            "dimensionless_energy_subtracted",
        )}
        for row in rows
    ]
    write_csv(MODE_OUT, mode_rows)

    H0 = reference["H0"]
    Hf = reference["H1"]
    Xf = float(bg["X_spline"](Nf))
    epsilon_f = float(bg["epsilon_spline"](Nf))
    Om_r_f = float(bg["Om"][-1])
    rho_background = 3.0 * M4**2 * Hf**2
    rho_radiation = Om_r_f * rho_background
    prefactor_particle = H0**4 * math.exp(-4.0 * Nf) / math.pi**2
    prefactor_adiabatic = H0**4 * math.exp(-4.0 * Nf) / (2.0 * math.pi**2)

    budget_rows = []
    particle_results = {}
    for cutoff in PARTICLE_CUTOFFS:
        integral, grid_part, tail_part, slope = particle_integral(rows, cutoff)
        rho_particles = prefactor_particle * integral
        omega_particles = rho_particles / rho_background
        particle_results[cutoff] = (integral, rho_particles, omega_particles)
        budget_rows.append({
            "quantity": "produced_particle_energy",
            "K_initial_min": cutoff,
            "K_initial_max": float(K_GRID[-1]),
            "dimensionless_integral": integral,
            "grid_integral": grid_part,
            "UV_tail_estimate": tail_part,
            "fitted_UV_power": slope,
            "rho_GeV4": rho_particles,
            "Omega_over_total_background": omega_particles,
            "ratio_to_prescribed_radiation": omega_particles / Om_r_f,
            "status": (
                "nonadiabatic_IR_diagnostic"
                if cutoff < 1.25 else "adiabatic_band_plus_UV_tail"
            ),
        })

    # Fourth-order adiabatic energy subtraction. Report only the well-resolved
    # adiabatic band 1.25 <= K0 <= 10; the infrared state and finite local
    # counterterm conditions are not fixed by the available background.
    ren_band = [
        row for row in rows
        if 1.25 <= row["K_initial"] <= 10.0
    ]
    K_ren = np.array([row["K_initial"] for row in ren_band])
    dE_ren = np.array([row["dimensionless_energy_subtracted"] for row in ren_band])
    J_ren = float(simpson(K_ren**4 * dE_ren, x=np.log(K_ren)))
    rho_ren_band = prefactor_adiabatic * J_ren
    omega_ren_band = rho_ren_band / rho_background
    budget_rows.append({
        "quantity": "fourth_order_adiabatic_subtracted_band",
        "K_initial_min": 1.25,
        "K_initial_max": 10.0,
        "dimensionless_integral": J_ren,
        "grid_integral": J_ren,
        "UV_tail_estimate": float("nan"),
        "fitted_UV_power": float("nan"),
        "rho_GeV4": rho_ren_band,
        "Omega_over_total_background": omega_ren_band,
        "ratio_to_prescribed_radiation": omega_ren_band / Om_r_f,
        "status": "scheme_dependent_partial_band_not_full_stress_tensor",
    })

    I_part, rho_part, omega_part = particle_results[1.25]
    source_to_radion_friction_scale = omega_part / (3.0 * Xf)
    delta_H_over_H = 0.5 * omega_part
    K_thermal = reference["T0"] / H0
    p_tail = particle_integral(rows, 1.25)[3]
    n_last = rows[-1]["occupation_beta_squared"]
    K_last = rows[-1]["K_initial"]
    log10_n_thermal = (
        math.log10(n_last) - p_tail * math.log10(K_thermal / K_last)
    )

    print("\n========== VECTOR ZERO-MODE ENERGY BUDGET ==========")
    print("background e-folds:", Nf)
    print("K growth factor aH(final)/aH(initial):", bg["G"][-1])
    print("epsilon_H range:", float(np.min(bg["epsilon"])), float(np.max(bg["epsilon"])))
    print("I''/[I(aH)^2] range:", float(np.min(bg["pump"])), float(np.max(bg["pump"])))
    print("K thermal at initial endpoint:", K_thermal)
    print("fitted log10 occupation at thermal scale:", log10_n_thermal)
    print("adiabatic particle integral K0>=1.25:", I_part)
    print("produced particle rho [GeV^4]:", rho_part)
    print("particle Omega_A:", omega_part)
    print("particle rho / prescribed rho_r:", omega_part / Om_r_f)
    print("fourth-order subtracted J [1.25,10]:", J_ren)
    print("fourth-order subtracted rho band [GeV^4]:", rho_ren_band)
    print("fourth-order subtracted Omega band:", omega_ren_band)
    print("indicative radion-source/friction scale (not a rigorous bound):", source_to_radion_friction_scale)
    print("delta H/H from particle component:", delta_H_over_H)
    print("IR caveat: K0<1.25 is not fixed by an adiabatic initial state.")
    print("UV tail caveat: particle tail is fitted; vacuum-polarization tail and finite local counterterms need a UV renormalization condition.")

    write_csv(BUDGET_OUT, budget_rows)


if __name__ == "__main__":
    main()
