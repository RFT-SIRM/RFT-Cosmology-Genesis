"""Dirac KK adiabaticity screen on the repository's radion-radiation FRW tracker.

This reuses the existing r=0.005 positive-potential tracker trajectory and
computes the exact Einstein-frame KK gap and the instantaneous Dirac
Hamiltonian basis-rotation screen along that non-constant-slope background.
It does not integrate highly oscillatory Bogoliubov modes or infer an
occupation number.
"""
from __future__ import annotations

import csv
import importlib.util
import math
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
FRW_PATH = ROOT / "research/radion_frw_h4_tracker_integration_2026-12-12.py"
OUTPUT = ROOT / "research/data/radion_frw_dirac_kk_adiabaticity_2026-12-15.csv"
GRID_OUTPUT = ROOT / "research/data/radion_frw_dirac_kk_adiabaticity_grid_2026-12-15.csv"

R = 0.005
M4_GEV = 2.435e18
M_CHARGED_GEV = 1.0e10
L_COORDINATE_GEV_INV = 3.0e-17
NEUTRAL_TO_CHARGED_MASS = 0.005
GRID_SIZES = (801, 1601, 3201, 6401)
RELATIVE_GRID_TOLERANCE = 2.0e-6
FINITE_DIFFERENCE_DERIVATIVE_TOLERANCE = 2.0e-5
FRIEDMANN_CLOSURE_TOLERANCE = 2.0e-7
HUBBLE_DERIVATIVE_TOLERANCE = 2.0e-4
X_DERIVATIVE_TOLERANCE = 2.0e-4

MODE_FAMILIES = (
    ("neutral_zero", "neutral", 0.0),
    ("neutral_n1", "neutral", 1.0),
    ("charged_lightest", "charged", 0.5),
)


def load_frw_module():
    if not FRW_PATH.exists():
        raise FileNotFoundError(f"Missing reference FRW module: {FRW_PATH}")
    spec = importlib.util.spec_from_file_location("frw_reference", FRW_PATH)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load reference FRW module: {FRW_PATH}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def compute_grid(frw, solution, u_lower: float, u_upper: float, size: int):
    u = np.linspace(u_lower, u_upper, size)
    X, Y, omega_r, N = solution.sol(u)
    x = np.exp(u)
    w = np.array([frw.W_data(float(value), R)[0] for value in x])
    potential = frw.POTENTIAL_SCALE * w

    if np.any(potential <= 0.0) or np.any(Y <= 0.0) or np.any(X <= 0.0):
        raise ArithmeticError("FRW tracker left the positive-potential expanding branch.")

    H = np.sqrt(potential / (3.0 * M4_GEV**2 * Y**2))
    phi_one_third = x / (L_COORDINATE_GEV_INV * M_CHARGED_GEV)
    first_kk_gap = 2.0 * math.pi / (
        L_COORDINATE_GEV_INV * phi_one_third**1.5
    )
    species_cutoff_4d = (M4_GEV**2 * first_kk_gap) ** (1.0 / 3.0)
    m5_from_reduction = (
        M4_GEV**2 / L_COORDINATE_GEV_INV
    ) ** (1.0 / 3.0)
    species_cutoff_5d = (
        2.0 * math.pi * m5_from_reduction**3 / phi_one_third**1.5
    ) ** (1.0 / 3.0)
    species_cutoff_matching_residual = abs(
        species_cutoff_5d / species_cutoff_4d - 1.0
    )
    eta = H / first_kk_gap
    epsilon_h = 3.0 * X**2 + 2.0 * omega_r
    closure = X**2 + Y**2 + omega_r - 1.0
    rho_r = 3.0 * M4_GEV**2 * H**2 * omega_r
    temperature_radiation = (
        30.0 * rho_r / (math.pi**2 * float(frw.G_STAR))
    ) ** 0.25
    temperature_over_first_kk = temperature_radiation / first_kk_gap

    return {
        "u": u,
        "x": x,
        "N": N,
        "X": X,
        "Y": Y,
        "Omega_r": omega_r,
        "H": H,
        "Phi_one_third": phi_one_third,
        "m_KK1": first_kk_gap,
        "Lambda_species_4D": species_cutoff_4d,
        "Lambda_species_5D": species_cutoff_5d,
        "Lambda_species_matching_relative_residual": species_cutoff_matching_residual,
        "T_radiation": temperature_radiation,
        "T_over_first_KK": temperature_over_first_kk,
        "T_over_species_cutoff": temperature_radiation / species_cutoff_4d,
        "H_over_species_cutoff": H / species_cutoff_4d,
        "eta": eta,
        "epsilon_H": epsilon_h,
        "closure": closure,
    }


def mode_screen(background: dict, sector: str, ell: float) -> dict[str, float]:
    """Evaluate the conservative instantaneous Dirac basis-rotation screen.

    H_D(N)=[[M,K],[K,-M]], Omega=sqrt(M^2+K^2), theta=atan2(K,M).
    The reported screen is |theta_N|/(2 Omega), i.e. twice the ratio to
    the full 2 Omega level splitting. This convention is deliberately
    conservative and consistent with the preceding Dirac-mode diagnostic.
    """
    x = background["x"]
    N = background["N"]
    X = background["X"]
    eps = background["epsilon_H"]
    H = background["H"]
    phi13 = background["Phi_one_third"]
    mkk = background["m_KK1"]

    bare_mass = (
        NEUTRAL_TO_CHARGED_MASS * M_CHARGED_GEV
        if sector == "neutral"
        else M_CHARGED_GEV
    )
    m0 = bare_mass / np.sqrt(phi13)
    kk_piece = abs(ell) * mkk
    physical_mass = np.hypot(m0, kk_piece)

    # Reference comoving momentum is chosen so K_i = M_i/sqrt(2).
    M = physical_mass / H
    K_initial = M[0] / math.sqrt(2.0)
    K = K_initial * np.exp(-N) * H[0] / H

    # d ln(Phi^(1/3))/dN=2X:
    # m0'/m0=-X and m_KK'/m_KK=-3X.
    dln_mass = -X * (m0**2 + 3.0 * kk_piece**2) / physical_mass**2
    dln_K = -1.0 + eps
    dln_M = dln_mass + eps

    theta = np.arctan2(K, M)
    theta_prime = (
        K * M / (M**2 + K**2)
    ) * (dln_K - dln_M)
    omega = np.hypot(K, M)

    # Conservative basis-rotation screen; not a Bogoliubov coefficient.
    gamma = np.abs(theta_prime) / (2.0 * omega)
    theta_prime_fd = np.gradient(theta, N, edge_order=2)
    residual = np.abs(theta_prime_fd[2:-2] - theta_prime[2:-2])
    derivative_relative_residual = float(
        np.max(residual) / max(np.max(np.abs(theta_prime[2:-2])), 1.0e-300)
    )

    return {
        "mode": "",
        "sector": sector,
        "ell": ell,
        "max_gamma_conservative": float(np.max(gamma)),
        "start_gamma_conservative": float(gamma[0]),
        "end_gamma_conservative": float(gamma[-1]),
        "max_abs_theta_N": float(np.max(np.abs(theta_prime))),
        "M_initial": float(M[0]),
        "M_final": float(M[-1]),
        "K_initial": float(K[0]),
        "K_final": float(K[-1]),
        "physical_mass_initial_GeV": float(physical_mass[0]),
        "physical_mass_final_GeV": float(physical_mass[-1]),
        "theta_derivative_finite_difference_relative_residual":
            derivative_relative_residual,
    }


def main() -> None:
    frw = load_frw_module()
    x_h4 = float(frw.find_h4_threshold())
    x_zero, x_lower, x_upper = frw.find_window(R, x_h4)
    tracker = frw.integrate_frw(R, x_lower, x_upper)
    solution = tracker["solution"]

    grid_rows = []
    previous_maxima = None
    final_rows = None

    for size in GRID_SIZES:
        bg = compute_grid(
            frw, solution, math.log(x_lower), math.log(x_upper), size
        )
        dlog_h_fd = np.gradient(np.log(bg["H"]), bg["N"], edge_order=2)
        dlog_x_fd = np.gradient(np.log(bg["x"]), bg["N"], edge_order=2)
        hubble_residual = float(np.max(
            np.abs(dlog_h_fd[2:-2] + bg["epsilon_H"][2:-2])
        ))
        x_residual = float(np.max(
            np.abs(dlog_x_fd[2:-2] - 2.0 * bg["X"][2:-2])
        ))
        closure_residual = float(np.max(np.abs(bg["closure"])))
        if np.max(bg["T_over_first_KK"]) >= 1.0:
            raise ArithmeticError("The tracker radiation temperature reaches the first KK gap.")
        if np.max(bg["Lambda_species_matching_relative_residual"]) > 2.0e-12:
            raise ArithmeticError("4D/5D species-cutoff expressions do not agree.")
        if np.max(bg["T_over_species_cutoff"]) >= 1.0:
            raise ArithmeticError("Tracker radiation temperature exceeds the species scale.")
        if np.max(bg["H_over_species_cutoff"]) >= 1.0:
            raise ArithmeticError("Tracker Hubble scale exceeds the species scale.")

        if closure_residual > FRIEDMANN_CLOSURE_TOLERANCE:
            raise ArithmeticError("Friedmann closure check failed on the tracker.")
        if hubble_residual > HUBBLE_DERIVATIVE_TOLERANCE:
            raise ArithmeticError("Hubble derivative consistency check failed.")
        if x_residual > X_DERIVATIVE_TOLERANCE:
            raise ArithmeticError("Radion x(N) derivative consistency check failed.")

        current = []
        for name, sector, ell in MODE_FAMILIES:
            row = mode_screen(bg, sector, ell)
            row["mode"] = name
            row["grid_size"] = size
            row["x_initial"] = x_lower
            row["x_final"] = x_upper
            row["N_initial"] = float(bg["N"][0])
            row["N_final"] = float(bg["N"][-1])
            row["H_initial_GeV"] = float(bg["H"][0])
            row["H_final_GeV"] = float(bg["H"][-1])
            row["H_over_first_KK_initial"] = float(bg["eta"][0])
            row["H_over_first_KK_final"] = float(bg["eta"][-1])
            row["H_over_first_KK_max"] = float(np.max(bg["eta"]))
            row["T_radiation_initial_GeV"] = float(bg["T_radiation"][0])
            row["T_radiation_final_GeV"] = float(bg["T_radiation"][-1])
            row["T_over_first_KK_initial"] = float(bg["T_over_first_KK"][0])
            row["T_over_first_KK_final"] = float(bg["T_over_first_KK"][-1])
            row["T_over_first_KK_max"] = float(np.max(bg["T_over_first_KK"]))
            row["Lambda_species_4D_initial_GeV"] = float(bg["Lambda_species_4D"][0])
            row["Lambda_species_4D_final_GeV"] = float(bg["Lambda_species_4D"][-1])
            row["T_over_species_cutoff_initial"] = float(bg["T_over_species_cutoff"][0])
            row["T_over_species_cutoff_final"] = float(bg["T_over_species_cutoff"][-1])
            row["H_over_species_cutoff_initial"] = float(bg["H_over_species_cutoff"][0])
            row["H_over_species_cutoff_final"] = float(bg["H_over_species_cutoff"][-1])
            row["species_cutoff_matching_relative_residual"] = float(np.max(bg["Lambda_species_matching_relative_residual"]))
            row["max_finite_difference_theta_residual"] = (
                row["theta_derivative_finite_difference_relative_residual"]
            )
            row["max_H_log_derivative_residual"] = hubble_residual
            row["max_x_log_derivative_residual"] = x_residual
            row["max_Friedmann_closure_residual"] = closure_residual
            current.append(row)
            grid_rows.append(row)

        maxima = {row["mode"]: row["max_gamma_conservative"] for row in current}
        if previous_maxima is not None:
            for mode, value in maxima.items():
                rel = abs(value - previous_maxima[mode]) / max(value, 1.0e-300)
                if rel > RELATIVE_GRID_TOLERANCE:
                    raise ArithmeticError(
                        f"Adiabaticity screen failed grid convergence for {mode}: {rel}"
                    )
        previous_maxima = maxima
        final_rows = current

    if final_rows is None:
        raise ArithmeticError("No FRW tracker grid was evaluated.")
    for row in final_rows:
        if row["theta_derivative_finite_difference_relative_residual"] > FINITE_DIFFERENCE_DERIVATIVE_TOLERANCE:
            raise ArithmeticError(
                f"Analytic Dirac mixing derivative failed finite-difference check: {row['mode']}"
            )

    OUTPUT.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=list(final_rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(final_rows)

    with GRID_OUTPUT.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=list(grid_rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(grid_rows)

    print("Dirac KK adiabaticity on the repository's r=0.005 radion-radiation FRW tracker")
    print(
        f"x=[{x_lower:.9f},{x_upper:.9f}], "
        f"N_end={tracker['N_end']:.9f}, "
        f"H/m_KK1={final_rows[0]['H_over_first_KK_initial']:.3e}"
        f" to {final_rows[0]['H_over_first_KK_final']:.3e}, "
        f"T/m_KK1={final_rows[0]['T_over_first_KK_initial']:.4f}"
        f" to {final_rows[0]['T_over_first_KK_final']:.4f}"
    )
    for row in final_rows:
        print(
            f"{row['mode']}: max conservative gamma={row['max_gamma_conservative']:.3e}, "
            f"finite-difference dtheta residual={row['theta_derivative_finite_difference_relative_residual']:.3e}"
        )
    print(f"wrote: {OUTPUT}")
    print(f"wrote: {GRID_OUTPUT}")
    print(
        "SCOPE: conservative instantaneous-basis screen on an externally-radiation-supported tracker; "
        "no particle number, vacuum prescription, KK sum, or backreaction is inferred."
    )


if __name__ == "__main__":
    main()
