"""Test the metric Kaluza--Klein graviphoton zero mode on the radion FRW tracker.

This is separate from the independent 5D U(1) gauge zero mode studied in
radion_vector_zero_mode_production_2026-12-13.py.

Run from the repository root:
    python /mnt/data/radion_kk_graviphoton_production_2026-12-13.py

The script expects the repository's research/radion_frw_h4_tracker_integration_2026-12-12.py.
It writes a CSV next to this script. No repository files are modified.
"""
from __future__ import annotations

import csv
import importlib.util
import math
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, simpson, solve_ivp
from scipy.interpolate import CubicSpline

SCRIPT_DIR = Path(__file__).resolve().parent
FRW_NAME = "radion_frw_h4_tracker_integration_2026-12-12.py"
if (SCRIPT_DIR / FRW_NAME).exists():
    # Normal in-repository placement: <repo>/research/<this script>.
    REPO = SCRIPT_DIR.parent
elif (Path.cwd() / "research" / FRW_NAME).exists():
    # Downloaded script launched from the repository root.
    REPO = Path.cwd()
elif (SCRIPT_DIR / "research" / FRW_NAME).exists():
    # Standalone downloaded copy beside a local research/ source snapshot.
    REPO = SCRIPT_DIR
else:
    raise FileNotFoundError(
        f"Cannot locate {FRW_NAME}; run from the repository root or place this "
        "script in the repository's research/ directory."
    )
FRW_PATH = REPO / "research" / FRW_NAME
MODE_OUT = REPO / "research" / "data" / "radion_kk_graviphoton_production_2026-12-13.csv"

R = 0.005
N_BACKGROUND = 8001
K_IR_DIAGNOSTIC = (0.5, 0.75, 1.0)
K_ADIABATIC = np.geomspace(1.25, 30.0, 45)
K_CHECK = (1.25, 1.5, 2.0, 3.0, 5.0, 10.0, 30.0)
K_GRID = tuple(sorted(set(K_IR_DIAGNOSTIC + K_CHECK + tuple(float(x) for x in K_ADIABATIC))))
RTOL = 2.0e-11
ATOL = 2.0e-13
MAX_STEP = 0.2

if not FRW_PATH.exists():
    raise FileNotFoundError(
        f"Cannot find {FRW_PATH}. Run this script from the repository root "
        "or put the checkout in /mnt/data/RFT-Cosmology-Genesis."
    )

spec = importlib.util.spec_from_file_location("frw_reference", FRW_PATH)
if spec is None or spec.loader is None:
    raise RuntimeError("Cannot load the reference FRW implementation.")
frw = importlib.util.module_from_spec(spec)
spec.loader.exec_module(frw)

M4 = float(frw.M4)


def integrate_background():
    """Reproduce the r=0.005 background with tightened integration tolerances."""
    x_h4 = frw.find_h4_threshold()
    _, x0, x1 = frw.find_window(R, x_h4)
    lam0 = frw.lambda_eff(x0, R)
    X0 = math.sqrt(8.0 / 3.0) / lam0
    Y0 = math.sqrt(4.0 / 3.0) / lam0
    omega_r0 = 1.0 - X0 * X0 - Y0 * Y0
    u0, u1 = math.log(x0), math.log(x1)

    def rhs(u, state):
        X, Y, omega_r, _N = map(float, state)
        x = math.exp(u)
        lam = frw.lambda_eff(x, R)
        epsilon = 3.0 * X * X + 2.0 * omega_r
        X_N = (
            -3.0 * X
            + math.sqrt(3.0 / 2.0) * lam * Y * Y
            + epsilon * X
        )
        Y_N = Y * (-math.sqrt(3.0 / 2.0) * lam * X + epsilon)
        omega_r_N = omega_r * (-4.0 + 2.0 * epsilon)
        du_dN = 2.0 * X
        return [X_N / du_dN, Y_N / du_dN,
                omega_r_N / du_dN, 1.0 / du_dN]

    solution = solve_ivp(
        rhs, (u0, u1), [X0, Y0, omega_r0, 0.0], method="DOP853",
        rtol=1.0e-12, atol=1.0e-14, max_step=0.003, dense_output=True,
    )
    if not solution.success:
        raise RuntimeError(solution.message)

    raw_u = np.linspace(u0, u1, N_BACKGROUND)
    X_raw, Y_raw, omega_r_raw, N_raw = solution.sol(raw_u)
    if np.any(np.diff(N_raw) <= 0.0):
        raise ArithmeticError("The background e-fold coordinate is not monotone.")

    N = np.linspace(float(N_raw[0]), float(N_raw[-1]), N_BACKGROUND)
    u_of_N = CubicSpline(N_raw, raw_u)
    X = CubicSpline(N_raw, X_raw)(N)
    Y = CubicSpline(N_raw, Y_raw)(N)
    omega_r = CubicSpline(N_raw, omega_r_raw)(N)
    x = np.exp(u_of_N(N))
    lam = np.array([frw.lambda_eff(float(xx), R) for xx in x])

    epsilon = 3.0 * X * X + 2.0 * omega_r
    X_N = (
        -3.0 * X
        + np.sqrt(3.0 / 2.0) * lam * Y * Y
        + epsilon * X
    )

    # Metric KK graviphoton: Z_KK proportional to Phi, so I=sqrt(Z_KK)
    # is proportional to Phi^(1/2). Since Phi is proportional to x^3 and
    # d ln(x)/dN = 2 X, d ln(I)/dN = 3 X.
    # Hence I''/[I(aH)^2] = u_NN + u_N^2 + (1-epsilon)u_N.
    pump = 3.0 * X_N + 9.0 * X * X + 3.0 * (1.0 - epsilon) * X

    G = np.exp(cumulative_trapezoid(epsilon - 1.0, N, initial=0.0))
    return {
        "N": N, "Nf": float(N[-1]), "x": x, "X": X, "Y": Y,
        "omega_r": omega_r, "epsilon": epsilon, "X_N": X_N,
        "pump": pump, "G": G, "x0": float(x0), "x1": float(x1),
        "lambda": lam,
    }


def make_mode_environment(bg):
    N = bg["N"]
    epsilon = bg["epsilon"]
    pump = bg["pump"]
    G = bg["G"]
    epsilon_spline = CubicSpline(N, epsilon)
    pump_spline = CubicSpline(N, pump)
    pump_N = pump_spline.derivative()(N)
    pump_NN = pump_spline.derivative(2)(N)
    epsilon_N = epsilon_spline.derivative()(N)
    d = epsilon - 1.0
    return epsilon_spline, pump_spline, pump_N, pump_NN, epsilon_N, d


def second_order_wkb(K0, bg, env):
    N = bg["N"]
    G = bg["G"]
    pump = bg["pump"]
    epsilon = bg["epsilon"]
    epsilon_spline, _pump_spline, pump_N, pump_NN, epsilon_N, d = env

    K = K0 * G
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
    # + 3 omega'^2/(8 omega^3), with s=k eta.
    W = omega - omega_ss / (4.0 * omega**2) + 3.0 * omega_s**2 / (8.0 * omega**3)
    W_spline = CubicSpline(N, W)
    W_s = W_spline.derivative()(N) / K
    return W, W_s, W_spline


def solve_mode(K0, bg, env, rtol=RTOL, atol=ATOL, max_step=MAX_STEP):
    Nf = bg["Nf"]
    epsilon_spline, pump_spline = env[0], env[1]
    W, W_s, W_spline = second_order_wkb(K0, bg, env)
    W0, W_s0 = float(W[0]), float(W_s[0])
    y0 = 1.0 / math.sqrt(2.0 * W0)
    g0 = W_s0 / (2.0 * W0)
    y_s0 = (-g0 - 1j * W0) * y0

    def rhs(s, state):
        n, K, y_re, y_im, ys_re, ys_im = state
        n_eval = min(max(float(n), 0.0), Nf)
        epsilon = float(epsilon_spline(n_eval))
        pump = float(pump_spline(n_eval))
        omega2 = 1.0 - pump / (K * K)
        if omega2 <= 0.0:
            raise ArithmeticError("A tachyonic graviphoton interval was encountered.")
        # Correct chain rule for s=k eta:
        # dN/ds=1/K and dK/ds=epsilon_H-1.
        return [1.0 / K, epsilon - 1.0, ys_re, ys_im,
                -omega2 * y_re, -omega2 * y_im]

    def endpoint(_s, state):
        return state[0] - Nf
    endpoint.terminal = True
    endpoint.direction = 1

    result = solve_ivp(
        rhs, (0.0, 1.0e7),
        [0.0, float(K0), y0.real, y0.imag, y_s0.real, y_s0.imag],
        method="DOP853", rtol=rtol, atol=atol, max_step=max_step,
        events=endpoint,
    )
    if not result.success or len(result.t_events[0]) != 1:
        raise RuntimeError(f"Mode integration failed for K0={K0}: {result.message}")

    _Nf_num, Kf, y_re, y_im, ys_re, ys_im = result.y[:, -1]
    y = y_re + 1j * y_im
    y_s = ys_re + 1j * ys_im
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
    omega_min = min(
        1.0 - float(np.max(bg["pump"])) / (K0 * K0),
        1.0,
    )

    return {
        "K_initial": float(K0), "K_final": float(Kf),
        "WKB2_frequency_initial": W0,
        "initial_adiabaticity_WKB2": abs(W_s0) / (W0 * W0),
        "occupation_beta_squared": float(abs(beta)**2),
        "alpha_squared": float(abs(alpha)**2),
        "bogoliubov_identity_residual": float(abs(abs(alpha)**2 - abs(beta)**2 - 1.0)),
        "wronskian_initial": wronskian_initial,
        "wronskian_final": wronskian_final,
        "wronskian_drift": wronskian_final - 0.5,
        "minimum_omega_squared_along_mode": float(omega_min),
        "solver_nfev": int(result.nfev),
    }


def particle_integral(rows, lower_cutoff=1.25):
    selected = [row for row in rows if row["K_initial"] >= lower_cutoff]
    K = np.array([row["K_initial"] for row in selected], dtype=float)
    occupation = np.array([row["occupation_beta_squared"] for row in selected], dtype=float)
    if len(K) < 10 or np.any(occupation <= 0.0):
        raise ArithmeticError("Insufficient positive samples for the particle integral.")
    grid_integral = float(simpson(K**4 * occupation, x=np.log(K)))
    tail_fit = K >= K[-10]
    slope = -float(np.polyfit(np.log(K[tail_fit]), np.log(occupation[tail_fit]), 1)[0])
    if slope <= 4.0:
        raise ArithmeticError(f"The fitted UV occupation slope is not integrable: {slope}")
    uv_tail = float(K[-1]**4 * occupation[-1] / (slope - 4.0))
    return grid_integral + uv_tail, grid_integral, uv_tail, slope


def write_csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0].keys()), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main():
    bg = integrate_background()
    env = make_mode_environment(bg)
    rows = []
    for K0 in K_GRID:
        row = solve_mode(float(K0), bg, env)
        if abs(row["K_final"] / (K0 * float(bg["G"][-1])) - 1.0) > 2e-8:
            raise ArithmeticError("Mode K evolution disagrees with the background solution.")
        if abs(row["wronskian_drift"]) > 2e-8:
            raise ArithmeticError("Canonical Wronskian drift exceeded tolerance.")
        rows.append(row)

    integral, grid_integral, uv_tail, uv_power = particle_integral(rows)
    # Reference H values from the same scalar-dominated Friedmann constraint.
    V0 = float(frw.POTENTIAL_SCALE * frw.W_data(bg["x0"], R)[0])
    Vf = float(frw.POTENTIAL_SCALE * frw.W_data(bg["x1"], R)[0])
    lam0 = frw.lambda_eff(bg["x0"], R)
    X0 = math.sqrt(8.0 / 3.0) / lam0
    Y0 = math.sqrt(4.0 / 3.0) / lam0
    H0 = math.sqrt(V0 / (3.0 * M4 * M4 * Y0 * Y0))
    Hf = math.sqrt(Vf / (3.0 * M4 * M4 * float(bg["Y"][-1])**2))
    rho_background = 3.0 * M4 * M4 * Hf * Hf
    rho_radiation = rho_background * float(bg["omega_r"][-1])
    rho_particles = H0**4 * math.exp(-4.0 * bg["Nf"]) / math.pi**2 * integral

    pump_min = float(np.min(bg["pump"]))
    pump_max = float(np.max(bg["pump"]))
    max_wronskian = max(abs(row["wronskian_drift"]) for row in rows)
    max_bogo = max(row["bogoliubov_identity_residual"] for row in rows)
    adiabatic_rows = [row for row in rows if row["K_initial"] >= 1.25]
    max_adiabaticity = max(row["initial_adiabaticity_WKB2"] for row in adiabatic_rows)
    min_omega2 = min(row["minimum_omega_squared_along_mode"] for row in adiabatic_rows)

    # Tighten the mode solver at representative IR, intermediate and UV points.
    convergence = []
    for K0 in (1.25, 3.0, 10.0):
        baseline = next(row for row in rows if abs(row["K_initial"] - K0) < 1e-10)
        tight = solve_mode(K0, bg, env, rtol=1e-12, atol=1e-14, max_step=0.025)
        rel = abs(tight["occupation_beta_squared"] - baseline["occupation_beta_squared"]) / max(
            tight["occupation_beta_squared"], 1e-300
        )
        convergence.append((K0, rel, tight["wronskian_drift"]))

    result_summary = {
        "x_initial": bg["x0"], "x_final": bg["x1"], "N_final": bg["Nf"],
        "epsilon_min": float(np.min(bg["epsilon"])),
        "epsilon_max": float(np.max(bg["epsilon"])),
        "X_min": float(np.min(bg["X"])), "X_max": float(np.max(bg["X"])),
        "lambda_min": float(np.min(bg["lambda"])), "lambda_max": float(np.max(bg["lambda"])),
        "pump_min": pump_min, "pump_max": pump_max,
        "min_omega2_adiabatic_band": min_omega2,
        "max_initial_adiabaticity_WKB2_adiabatic_band": max_adiabaticity,
        "max_wronskian_abs_drift": max_wronskian,
        "max_bogoliubov_identity_residual": max_bogo,
        "integral_grid": grid_integral, "uv_tail": uv_tail,
        "uv_power": uv_power, "integral_total": integral,
        "H_initial_GeV": H0, "H_final_GeV": Hf,
        "rho_particles_GeV4": rho_particles,
        "rho_radiation_final_GeV4": rho_radiation,
        "rho_particles_over_radiation": rho_particles / rho_radiation,
        "rho_particles_over_total_background": rho_particles / rho_background,
    }
    MODE_OUT.parent.mkdir(parents=True, exist_ok=True)
    write_csv(MODE_OUT, rows)
    print("Metric KK graviphoton zero-mode production")
    for key, value in result_summary.items():
        print(f"{key}: {value:.12e}")
    for K0, rel, drift in convergence:
        print(f"convergence K0={K0:g}: relative_beta2={rel:.3e}, Wronskian_drift={drift:.3e}")
    print(f"wrote: {MODE_OUT}")


if __name__ == "__main__":
    main()
