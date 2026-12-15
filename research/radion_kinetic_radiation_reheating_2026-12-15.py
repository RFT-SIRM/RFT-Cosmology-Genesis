"""Conditional radion-kination BBN diagnostic in the 4D Einstein-frame zero-mode model.

The initial radiation seed is parameterized as rho_r,i = C_grav g_* H_i^4.
C_grav is an explicit phenomenological input; this script does not derive it
from a transition or a complete 5D quantum-field calculation.

Run from the repository root:
    python research/radion_kinetic_radiation_reheating_2026-12-15.py
"""
from __future__ import annotations

import csv
import importlib.util
import math
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp

ROOT = Path(__file__).resolve().parents[1]
FRW_PATH = ROOT / "research" / "radion_frw_h4_tracker_integration_2026-12-12.py"
OUT_CSV = (
    ROOT / "research" / "data"
    / "radion_kinetic_radiation_reheating_2026-12-15.csv"
)

R = 0.005
H_OVER_FIRST_KK_INITIAL = (0.10, 0.20, 0.30, 0.35, 0.50, 0.75, 1.00)
GRAVITATIONAL_PRODUCTION_COEFFICIENT = 1.0e-2
GSTAR_AT_PRODUCTION = 106.75
GSTAR_S_AT_PRODUCTION = 106.75
GSTAR_AT_BBN = 10.75
GSTAR_S_AT_BBN = 10.75
T_BBN_REFERENCE_GEV = 5.96e-3
RADION_EQUATION_TOLERANCE = 2.0e-7
INTEGRAL_TOLERANCE = 1.0e-6
RADIATION_CONTINUITY_TOLERANCE = 1.0e-9
THERMAL_DENSITY_RELATIVE_TOLERANCE = 1.0e-8

if not FRW_PATH.exists():
    raise FileNotFoundError(f"Missing reference background module: {FRW_PATH}")

spec = importlib.util.spec_from_file_location("frw_reference", FRW_PATH)
if spec is None or spec.loader is None:
    raise RuntimeError(f"Could not load {FRW_PATH}")

frw = importlib.util.module_from_spec(spec)
spec.loader.exec_module(frw)


def potential_energy(x: float) -> float:
    """Existing Einstein-frame radion potential."""
    w, _wx, _wxx, _u, _utt = frw.W_data(float(x), R)
    return float(frw.POTENTIAL_SCALE * w)


def radion_force(x: float) -> float:
    """dV/dchi for chi = M4 ln(Phi)/sqrt(6)."""
    _w, wx, _wxx, _u, _utt = frw.W_data(float(x), R)
    return (
        math.sqrt(2.0 / 3.0)
        * float(x)
        * float(frw.POTENTIAL_SCALE)
        * float(wx)
        / float(frw.M4)
    )


def integrate_case(h_over_first_kk: float) -> dict[str, float]:
    """Evolve the constrained zero-mode system to the BBN reference temperature."""
    if not math.isfinite(h_over_first_kk) or not 0.0 < h_over_first_kk <= 1.0:
        raise ValueError("Require 0 < H_initial / m_KK,1_initial <= 1.")

    m4 = float(frw.M4)
    circle_coordinate_length = float(frw.L_CIRCLE)
    charged_mass = float(frw.M_CHARGED)
    x_initial = float(frw.find_h4_threshold())

    # The 5D KK momentum term in 4D Einstein frame is
    # (2*pi*n + q*theta)^2 / (Phi * L^2).
    # Thus the first massless KK gap is 2*pi/(L*sqrt(Phi)).
    phi13_initial = x_initial / (circle_coordinate_length * charged_mass)
    inverse_circumference_initial = 1.0 / (
        circle_coordinate_length * phi13_initial
    )
    first_kk_initial = 2.0 * math.pi / (
        circle_coordinate_length * phi13_initial**1.5
    )
    h_initial = h_over_first_kk * first_kk_initial

    v_initial = potential_energy(x_initial)
    omega_r_initial = (
        GRAVITATIONAL_PRODUCTION_COEFFICIENT
        * GSTAR_AT_PRODUCTION
        * h_initial**2
        / (3.0 * m4**2)
    )
    z_initial = v_initial / (3.0 * m4**2 * h_initial**2)
    xfrac2_initial = 1.0 - omega_r_initial - z_initial
    if v_initial <= 0.0 or xfrac2_initial <= 0.0:
        raise ArithmeticError("The selected initial state is not expanding.")

    rho_r_initial = 3.0 * m4**2 * h_initial**2 * omega_r_initial
    t_initial = (
        30.0 * rho_r_initial / (math.pi**2 * GSTAR_AT_PRODUCTION)
    ) ** 0.25

    # Entropy conservation: T*a*g_s^(1/3) = constant.
    n_bbn = (
        math.log(t_initial / T_BBN_REFERENCE_GEV)
        + math.log(GSTAR_S_AT_PRODUCTION / GSTAR_S_AT_BBN) / 3.0
    )
    if n_bbn <= 0.0:
        raise ArithmeticError("The BBN reference epoch precedes the initial slice.")

    def reconstruct(state):
        omega_r, log_x, log_h = map(float, state)
        x = math.exp(log_x)
        h = math.exp(log_h)
        z = potential_energy(x) / (3.0 * m4**2 * h**2)
        xfrac2 = 1.0 - omega_r - z
        if xfrac2 <= 0.0:
            raise ArithmeticError(
                f"Non-positive radion kinetic fraction: {xfrac2}"
            )
        X = math.sqrt(xfrac2)
        epsilon_h = 3.0 * X * X + 2.0 * omega_r
        return omega_r, x, h, z, X, epsilon_h

    def rhs(_n, state):
        omega_r, _x, _h, _z, X, epsilon_h = reconstruct(state)
        return [
            omega_r * (-4.0 + 2.0 * epsilon_h),
            2.0 * X,
            -epsilon_h,
        ]

    solution = solve_ivp(
        rhs,
        (0.0, n_bbn),
        [omega_r_initial, math.log(x_initial), math.log(h_initial)],
        method="DOP853",
        rtol=2.0e-11,
        atol=[1.0e-30, 1.0e-12, 1.0e-12],
        max_step=0.05,
        dense_output=True,
    )
    if not solution.success:
        raise RuntimeError(solution.message)

    omega_bbn_ode, log_x_bbn, log_h_bbn = map(
        float, solution.y[:, -1]
    )
    x_bbn = math.exp(log_x_bbn)
    h_bbn = math.exp(log_h_bbn)
    z_bbn = potential_energy(x_bbn) / (3.0 * m4**2 * h_bbn**2)
    X_bbn = math.sqrt(1.0 - omega_bbn_ode - z_bbn)

    # Correct entropy adjustment between production and BBN:
    # rho_r scales as a^-4 * g_* * g_s^(-4/3).
    rho_r_bbn = (
        rho_r_initial
        * math.exp(-4.0 * n_bbn)
        * (GSTAR_AT_BBN / GSTAR_AT_PRODUCTION)
        * (GSTAR_S_AT_PRODUCTION / GSTAR_S_AT_BBN) ** (4.0 / 3.0)
    )
    rho_r_bbn_thermal = (
        math.pi**2 / 30.0
        * GSTAR_AT_BBN
        * T_BBN_REFERENCE_GEV**4
    )
    thermal_density_ratio = rho_r_bbn / rho_r_bbn_thermal
    if abs(thermal_density_ratio - 1.0) > THERMAL_DENSITY_RELATIVE_TOLERANCE:
        raise ArithmeticError(
            "Entropy-corrected BBN radiation density does not match the thermal value."
        )

    rho_total_bbn = 3.0 * m4**2 * h_bbn**2
    omega_r_bbn = rho_r_bbn / rho_total_bbn
    h_rad_bbn = (
        math.sqrt(math.pi**2 * GSTAR_AT_BBN / 90.0)
        * T_BBN_REFERENCE_GEV**2 / m4
    )
    h_over_h_rad_bbn = h_bbn / h_rad_bbn

    # The KK gap evolves with Phi. Keep the inverse-circumference scale
    # separate from the first Einstein-frame KK mass.
    phi13_bbn = x_bbn / (circle_coordinate_length * charged_mass)
    inverse_circumference_bbn = 1.0 / (
        circle_coordinate_length * phi13_bbn
    )
    first_kk_bbn = 2.0 * math.pi / (
        circle_coordinate_length * phi13_bbn**1.5
    )
    temperature_over_first_kk_bbn = T_BBN_REFERENCE_GEV / first_kk_bbn
    delta_chi_over_m4 = math.sqrt(1.5) * math.log(x_bbn / x_initial)

    # Independent numerical checks on the integrated field equations.
    n_grid = np.linspace(0.0, n_bbn, 32001)
    states = solution.sol(n_grid)
    omega_grid, log_x_grid, log_h_grid = states
    x_grid = np.exp(log_x_grid)
    h_grid = np.exp(log_h_grid)
    z_grid = np.array([
        potential_energy(float(x)) / (3.0 * m4**2 * float(h)**2)
        for x, h in zip(x_grid, h_grid)
    ])
    xfrac2_grid = 1.0 - omega_grid - z_grid
    if np.any(xfrac2_grid <= 0.0):
        raise ArithmeticError("The reconstructed radion kinetic fraction became non-positive.")
    X_grid = np.sqrt(xfrac2_grid)
    epsilon_grid = 3.0 * X_grid**2 + 2.0 * omega_grid

    X_prime_from_equation = (
        -3.0 * X_grid
        - np.array([
            radion_force(float(x)) / (math.sqrt(6.0) * m4 * float(h)**2)
            for x, h in zip(x_grid, h_grid)
        ])
        + epsilon_grid * X_grid
    )
    X_prime_from_grid = np.gradient(X_grid, n_grid, edge_order=2)
    radion_equation_residual = float(np.max(np.abs(
        X_prime_from_grid - X_prime_from_equation
    )))

    log_x_integral = math.log(x_initial) + cumulative_trapezoid(
        2.0 * X_grid, n_grid, initial=0.0
    )
    log_h_integral = math.log(h_initial) - cumulative_trapezoid(
        epsilon_grid, n_grid, initial=0.0
    )
    radion_kinematic_integral_residual = float(np.max(np.abs(
        log_x_grid - log_x_integral
    )))
    hubble_integral_residual = float(np.max(np.abs(
        log_h_grid - log_h_integral
    )))

    rho_r_grid = (
        3.0 * m4**2 * np.exp(2.0 * log_h_grid) * omega_grid
    )
    radiation_continuity_residual = float(np.max(np.abs(
        np.log(rho_r_grid / rho_r_initial) + 4.0 * n_grid
    )))

    if radion_equation_residual > RADION_EQUATION_TOLERANCE:
        raise ArithmeticError("Canonical radion equation residual exceeded tolerance.")
    if radion_kinematic_integral_residual > INTEGRAL_TOLERANCE:
        raise ArithmeticError("Radion kinematic integral check exceeded tolerance.")
    if hubble_integral_residual > INTEGRAL_TOLERANCE:
        raise ArithmeticError("Hubble evolution integral check exceeded tolerance.")
    if radiation_continuity_residual > RADIATION_CONTINUITY_TOLERANCE:
        raise ArithmeticError("Radiation continuity check exceeded tolerance.")

    return {
        "H_initial_over_first_KK_mass": h_over_first_kk,
        "x_initial": x_initial,
        "H_initial_GeV": h_initial,
        "first_KK_mass_initial_GeV": first_kk_initial,
        "inverse_circumference_scale_initial_GeV": inverse_circumference_initial,
        "Omega_r_initial": omega_r_initial,
        "T_initial_GeV": t_initial,
        "N_to_BBN_reference": n_bbn,
        "x_at_BBN": x_bbn,
        "H_at_BBN_GeV": h_bbn,
        "H_rad_standard_at_BBN_GeV": h_rad_bbn,
        "H_total_over_H_rad_at_BBN": h_over_h_rad_bbn,
        "Omega_r_at_BBN_entropy_corrected": omega_r_bbn,
        "Omega_r_at_BBN_before_entropy_correction": omega_bbn_ode,
        "rho_r_at_BBN_over_thermal_value": thermal_density_ratio,
        "phi_one_third_at_BBN": phi13_bbn,
        "inverse_circumference_scale_at_BBN_eV": inverse_circumference_bbn * 1.0e9,
        "first_KK_mass_at_BBN_eV": first_kk_bbn * 1.0e9,
        "temperature_over_first_KK_at_BBN": temperature_over_first_kk_bbn,
        "delta_chi_to_BBN_over_M4": delta_chi_over_m4,
        "V_over_3M4sqHsq_at_BBN": z_bbn,
        "canonical_radion_equation_max_abs": radion_equation_residual,
        "radion_kinematic_integral_max_abs": radion_kinematic_integral_residual,
        "Hubble_integral_max_abs": hubble_integral_residual,
        "radiation_continuity_max_abs_log_residual": radiation_continuity_residual,
    }


def main() -> None:
    rows = [integrate_case(value) for value in H_OVER_FIRST_KK_INITIAL]
    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=list(rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    print("Conditional radion-kination BBN diagnostic (4D Einstein-frame KK gap)")
    print(f"initial H4 threshold x: {rows[0]['x_initial']:.12e}")
    print(
        "assumed gravitational seed coefficient: "
        f"{GRAVITATIONAL_PRODUCTION_COEFFICIENT:.6g}"
    )
    for row in rows:
        print(
            f"H_i/m_KK,1={row['H_initial_over_first_KK_mass']:.2f}, "
            f"Omega_r(BBN)={row['Omega_r_at_BBN_entropy_corrected']:.3e}, "
            f"H/H_rad(BBN)={row['H_total_over_H_rad_at_BBN']:.3e}, "
            f"T_BBN/m_KK,1={row['temperature_over_first_KK_at_BBN']:.3e}"
        )
    print(f"wrote: {OUT_CSV}")


if __name__ == "__main__":
    main()
