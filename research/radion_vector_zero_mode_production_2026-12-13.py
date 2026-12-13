"""Gauge zero-mode production on the r=0.005 radion FRW tracker.

This is a test-field calculation. It does not include backreaction or claim
that the vector mode supplies the externally prescribed radiation fluid.
"""
import csv
import importlib.util
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parents[1]
FRW_PATH = ROOT / "research/radion_frw_h4_tracker_integration_2026-12-12.py"
DATA_PATH = ROOT / "research/data/radion_frw_h4_tracker_2026-12-12.csv"
OUT_PATH = ROOT / "research/data/radion_vector_zero_mode_production_2026-12-13.csv"

spec = importlib.util.spec_from_file_location("frw_reference", FRW_PATH)
frw = importlib.util.module_from_spec(spec)
assert spec.loader is not None
spec.loader.exec_module(frw)

R = 0.005
BETA = math.sqrt(2.0 / 3.0)
M4 = frw.M4
K_INITIAL = (0.5, 0.75, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.5, 10.0, 15.0, 20.0, 30.0)


def reference_window():
    with DATA_PATH.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    row = next(row for row in rows if abs(float(row["mass_ratio_r"]) - R) < 1e-14)
    return (
        float(row["x_window_lower"]),
        float(row["x_window_upper"]),
        float(row["T_rad_start_GeV"]),
        float(row["H_start_GeV"]),
        float(row["H_end_GeV"]),
        float(row["T_rad_end_GeV"]),
        float(row["FRW_efolds"]),
    )


def background_solution(x_lower, x_upper):
    lam0 = frw.lambda_eff(x_lower, R)
    X0 = math.sqrt(8.0 / 3.0) / lam0
    Y0 = math.sqrt(4.0 / 3.0) / lam0
    Om0 = 1.0 - X0 * X0 - Y0 * Y0
    u0, u1 = math.log(x_lower), math.log(x_upper)

    def rhs(u, state):
        X, Y, Om, N = map(float, state)
        x = math.exp(u)
        lam = frw.lambda_eff(x, R)
        common = 3.0 * X * X + 2.0 * Om
        X_N = -3.0 * X + math.sqrt(3.0 / 2.0) * lam * Y * Y + X * common
        Y_N = Y * (-math.sqrt(3.0 / 2.0) * lam * X + common)
        Om_N = Om * (-4.0 + 6.0 * X * X + 4.0 * Om)
        return [X_N / (2.0 * X), Y_N / (2.0 * X),
                Om_N / (2.0 * X), 1.0 / (2.0 * X)]

    sol = solve_ivp(
        rhs, (u0, u1), [X0, Y0, Om0, 0.0],
        method="DOP853", rtol=1e-11, atol=1e-13,
        max_step=0.005, dense_output=True,
    )
    if not sol.success:
        raise RuntimeError(sol.message)
    return sol, u0, u1


def calculate_pump(sol, u0, u1):
    u = np.linspace(u0, u1, 4001)
    X, Y, Om, N = sol.sol(u)
    x = np.exp(u)
    eps = 3.0 * X * X + 2.0 * Om
    lam = np.array([frw.lambda_eff(float(xx), R) for xx in x])
    common = 3.0 * X * X + 2.0 * Om
    X_N = -3.0 * X + np.sqrt(3.0 / 2.0) * lam * Y * Y + X * common

    # Independent 5D U(1) gauge field (distinct from the metric KK graviphoton):
    # its kinetic term reduces to -Z F^2/4, Z=Phi^(1/3).
    # Since x is proportional to Phi^(1/3), I=sqrt(Z) is proportional to sqrt(x).
    # I_N/I = X, hence I_{eta eta}/[I(aH)^2] = X_N+(1-eps)X+X^2.
    pump = X_N + (1.0 - eps) * X + X * X
    if np.any(np.diff(N) <= 0):
        raise ArithmeticError("N must be strictly increasing on the reference interval.")
    return N, eps, pump, X, x


def solve_mode(K0, N, eps, pump, rtol=2e-11, atol=1e-13, max_step=0.1):
    eps_spline = CubicSpline(N, eps)
    pump_spline = CubicSpline(N, pump)
    pump_derivative = pump_spline.derivative()

    # K=k/(aH), dK/dN=(eps_H-1)K. Use s=k*eta as the independent variable.
    def local(nn, kk):
        ss = float(pump_spline(nn))
        ee = float(eps_spline(nn))
        omega2 = 1.0 - ss / (kk * kk)
        if omega2 <= 0.0:
            raise ArithmeticError("A tachyonic interval was encountered.")
        return ss, ee, math.sqrt(omega2)

    s0, e0, omega0 = local(0.0, float(K0))
    sN0 = float(pump_derivative(0.0))
    omega2_N = -sN0 / (K0 * K0) + 2.0 * s0 * (e0 - 1.0) / (K0 * K0)
    omega_N = omega2_N / (2.0 * omega0)
    omega_s = omega_N / K0
    dlnomega_ds = omega_s / omega0

    y0 = 1.0 / math.sqrt(omega0) + 0.0j
    y_s0 = (-1j * omega0 - 0.5 * dlnomega_ds) * y0

    def rhs(s, state):
        nn, kk, yr, yi, ysr, ysi = state
        if nn > float(N[-1]):
            nn = float(N[-1])
        _, ee, omega = local(float(nn), float(kk))
        return [
            1.0 / kk,
            (ee - 1.0) * kk,
            ysr, ysi,
            -(omega * omega) * yr,
            -(omega * omega) * yi,
        ]

    def endpoint(s, state):
        return state[0] - float(N[-1])
    endpoint.terminal = True
    endpoint.direction = 1

    result = solve_ivp(
        rhs, (0.0, 1e7),
        [0.0, float(K0), y0.real, y0.imag, y_s0.real, y_s0.imag],
        method="DOP853", rtol=rtol, atol=atol, max_step=max_step,
        events=endpoint,
    )
    if not result.success or len(result.t_events[0]) != 1:
        raise RuntimeError(f"Mode integration failed for K0={K0}: {result.message}")

    Nf, Kf, yr, yi, ysr, ysi = result.y[:, -1]
    yf, ysf = yr + 1j * yi, ysr + 1j * ysi
    _, _, omegaf = local(float(Nf), float(Kf))
    alpha = 0.5 * (math.sqrt(omegaf) * yf + 1j * ysf / math.sqrt(omegaf))
    beta = 0.5 * (math.sqrt(omegaf) * yf - 1j * ysf / math.sqrt(omegaf))
    W0 = -float(np.imag(np.conj(y0) * y_s0))
    Wf = -float(np.imag(np.conj(yf) * ysf))
    adiabatic0 = abs(dlnomega_ds) / omega0

    return {
        "K_initial": float(K0),
        "K_final": float(Kf),
        "omega_initial": float(omega0),
        "initial_adiabaticity": float(adiabatic0),
        "occupation_beta_squared": float(abs(beta) ** 2),
        "alpha_squared": float(abs(alpha) ** 2),
        "wronskian_initial": W0,
        "wronskian_final": Wf,
        "wronskian_drift": Wf - W0,
        "solver_nfev": int(result.nfev),
    }


def main():
    x0, x1, T0, H0, H1, T1, expected_efolds = reference_window()
    sol, u0, u1 = background_solution(x0, x1)
    N, eps, pump, X, x = calculate_pump(sol, u0, u1)

    Z0, Z1 = x0 / (frw.L_CIRCLE * frw.M_CHARGED), x1 / (frw.L_CIRCLE * frw.M_CHARGED)
    K_thermal0 = T0 / H0
    adiabatic_thermal = (
        float(solve_mode(K_thermal0, N, eps, pump)["initial_adiabaticity"])
        if K_thermal0 < 1e5 else None
    )

    rows = [solve_mode(k, N, eps, pump) for k in K_INITIAL]
    # High-frequency adiabaticity is evaluated directly from the same
    # local frequency derivative; integrating a 10^12-oscillation mode
    # is neither necessary nor numerically useful.
    p_spline = CubicSpline(N, pump)
    e_spline = CubicSpline(N, eps)
    pump0 = float(p_spline(0.0))
    pumpN0 = float(p_spline.derivative()(0.0))
    e0 = float(e_spline(0.0))
    omega2N = -pumpN0 / K_thermal0**2 + 2.0 * pump0 * (e0 - 1.0) / K_thermal0**2
    omega = math.sqrt(1.0 - pump0 / K_thermal0**2)
    adiabatic_thermal = abs(omega2N / (2.0 * omega * omega * K_thermal0)) / omega

    if abs(float(N[-1]) - expected_efolds) > 5e-5:
        raise ArithmeticError("Background e-fold interval does not match reference CSV.")
    if min(row["wronskian_drift"] for row in rows) < -1e-8 or max(row["wronskian_drift"] for row in rows) > 1e-8:
        raise ArithmeticError("Mode Wronskian normalization drift exceeds tolerance.")

    with OUT_PATH.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    print(f"FRW e-folds: {N[-1]:.12f} (reference {expected_efolds:.12f})")
    print(f"Z growth: {Z1 / Z0:.12f}; I=sqrt(Z) growth: {math.sqrt(Z1 / Z0):.12f}")
    print(f"max |I''/(I(aH)^2)|: {max(abs(pump)):.12e}")
    print(f"thermal comoving K at initial endpoint T/H: {K_thermal0:.12e}")
    print(f"thermal-mode initial adiabaticity: {adiabatic_thermal:.12e}")
    print("mode results:")
    for row in rows:
        print(row)
    print(f"rho scale H^4/(3 M4^2 H^2) at start: {H0**2 / (3*M4**2):.12e}")


if __name__ == "__main__":
    main()
