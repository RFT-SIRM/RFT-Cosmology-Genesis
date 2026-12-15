"""Conditional fermionic KK Bogoliubov calculation on exact radion kination.

The calculation starts from specified negative-energy initial states at N=0.
It compares an instantaneous eigenstate with a first-adiabatic-order corrected
state, then evolves the 4D Einstein-frame Dirac two-level Hamiltonian to N=3.
It is a finite-time, initial-state-dependent mode diagnostic, not a complete
pre-kination vacuum prescription or a thermal abundance calculation.
"""
from __future__ import annotations

import csv
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
INPUT = ROOT / "research/data/radion_kinetic_radiation_reheating_2026-12-15.csv"
OUTPUT_MODES = ROOT / "research/data/dirac_kk_bogoliubov_modes_2026-12-15.csv"
OUTPUT_CONVERGENCE = (
    ROOT / "research/data/dirac_kk_bogoliubov_convergence_2026-12-15.csv"
)

M_CHARGED_GEV = 1.0e10
NEUTRAL_TO_CHARGED_MASS = 0.005
L_COORDINATE_GEV_INV = 3.0e-17
ETAS = (0.10, 0.35, 1.00)
K_REFERENCE_FACTORS = (0.5, 1.0, 2.0)
MAIN_FINAL_EFOLDS = 3.0
CONVERGENCE_FINAL_EFOLDS = (2.5, 3.0, 3.5)
RTOL = 3.0e-9
ATOL = 2.0e-11
MAX_STEP = 0.01
NORM_TOLERANCE = 2.0e-6
ZERO_MODE_OCCUPATION_TOLERANCE = 1.0e-10
CONVERGENCE_RELATIVE_TOLERANCE = 1.0e-2

MODE_FAMILIES = (
    ("neutral_zero", "neutral", 0.0),
    ("neutral_n1", "neutral", 1.0),
    ("charged_lightest", "charged", 0.5),
)


def load_initial_x() -> float:
    if not INPUT.exists():
        raise FileNotFoundError(
            "Run radion_kinetic_radiation_reheating_2026-12-15.py first."
        )
    with INPUT.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 7:
        raise ArithmeticError(f"Expected 7 radion BBN input rows, got {len(rows)}.")
    values = {float(row["x_initial"]) for row in rows}
    if len(values) != 1:
        raise ArithmeticError("The BBN scan does not share one initial radion x.")
    return values.pop()


def instantaneous_state(
    N: float,
    *,
    mu: float,
    b: float,
    k_initial: float,
) -> tuple[float, float, float, float, np.ndarray, np.ndarray]:
    """Return K, M, Omega, theta_N, and positive/negative eigenvectors.

    Exact kination gives K=k/(aH)=k_i exp(2N),
    M=m_f,n/H=sqrt(mu^2 exp(4N)+b^2).
    """
    exp2n = math.exp(2.0 * N)
    K = k_initial * exp2n
    M = math.hypot(mu * exp2n, b)
    omega = math.hypot(K, M)
    theta = math.atan2(K, M)
    theta_N = 0.0 if b == 0.0 else 2.0 * K * b * b / (M * omega * omega)

    positive = np.array(
        [math.cos(theta / 2.0), math.sin(theta / 2.0)],
        dtype=float,
    )
    negative = np.array(
        [-math.sin(theta / 2.0), math.cos(theta / 2.0)],
        dtype=float,
    )
    return K, M, omega, theta_N, positive, negative


def evolve_mode(
    eta: float,
    sector: str,
    ell: float,
    k_reference_factor: float,
    final_efolds: float,
    initial_order: int,
) -> dict[str, float]:
    """Evolve one helicity block and project onto the final positive state.

    initial_order=0: instantaneous negative-energy eigenstate at N=0.
    initial_order=1: add the first adiabatic basis correction
                     c_+ = -i theta_N/(4 Omega).
    """
    if eta <= 0.0 or k_reference_factor <= 0.0 or final_efolds <= 0.0:
        raise ValueError("eta, k-reference factor, and final e-folds must be positive.")
    if sector not in {"neutral", "charged"}:
        raise ValueError(f"Unsupported fermion sector: {sector}")
    if initial_order not in {0, 1}:
        raise ValueError("Only instantaneous and first-order adiabatic initial states are supported.")

    x_initial = load_initial_x()
    phi_one_third_initial = x_initial / (
        L_COORDINATE_GEV_INV * M_CHARGED_GEV
    )
    mkk_initial = 2.0 * math.pi / (
        L_COORDINATE_GEV_INV * phi_one_third_initial**1.5
    )
    h_initial = eta * mkk_initial

    bare_mass = (
        NEUTRAL_TO_CHARGED_MASS * M_CHARGED_GEV
        if sector == "neutral"
        else M_CHARGED_GEV
    )
    fermion_mass_zero_initial = bare_mass / math.sqrt(phi_one_third_initial)
    mu = fermion_mass_zero_initial / h_initial
    b = abs(ell) / eta

    M_initial = math.hypot(mu, b)
    k_reference = M_initial / math.sqrt(2.0)
    k_initial = k_reference_factor * k_reference

    K0, M0, omega0, theta_N0, positive0, negative0 = instantaneous_state(
        0.0, mu=mu, b=b, k_initial=k_initial
    )
    c_plus = (
        -1j * theta_N0 / (4.0 * omega0)
        if initial_order == 1
        else 0.0j
    )
    psi0 = negative0.astype(complex) + c_plus * positive0
    psi0 /= np.linalg.norm(psi0)

    def rhs(N: float, psi: np.ndarray) -> np.ndarray:
        K, M, _omega, _theta_N, _positive, _negative = instantaneous_state(
            N, mu=mu, b=b, k_initial=k_initial
        )
        hamiltonian = np.array([[M, K], [K, -M]], dtype=float)
        return -1j * hamiltonian.dot(psi)

    solution = solve_ivp(
        rhs,
        (0.0, final_efolds),
        psi0,
        method="DOP853",
        rtol=RTOL,
        atol=ATOL,
        max_step=MAX_STEP,
    )
    if not solution.success:
        raise RuntimeError(f"Dirac mode integration failed: {solution.message}")

    psi_final = solution.y[:, -1]
    Kf, Mf, omegaf, theta_Nf, positive_f, negative_f = instantaneous_state(
        final_efolds, mu=mu, b=b, k_initial=k_initial
    )
    beta_squared = float(abs(np.vdot(positive_f, psi_final)) ** 2)
    norm_final = float(np.vdot(psi_final, psi_final).real)
    gamma_initial = abs(theta_N0) / (2.0 * omega0)

    return {
        "eta": eta,
        "sector": sector,
        "ell": ell,
        "k_reference_factor": k_reference_factor,
        "final_efolds": final_efolds,
        "initial_order": initial_order,
        "phi_one_third_initial": phi_one_third_initial,
        "H_initial_GeV": h_initial,
        "KK_gap_initial_GeV": mkk_initial,
        "fermion_zero_mass_initial_GeV": fermion_mass_zero_initial,
        "mu_over_H_initial": mu,
        "b_KK_over_H_initial": b,
        "K_initial": K0,
        "Omega_initial": omega0,
        "theta_derivative_initial": theta_N0,
        "adiabatic_screen_gamma_initial": gamma_initial,
        "first_order_initial_positive_amplitude": abs(c_plus),
        "beta_squared": beta_squared,
        "norm_final": norm_final,
        "norm_drift": abs(norm_final - 1.0),
        "solver_function_evaluations": int(solution.nfev),
    }


def main() -> None:
    load_initial_x()

    mode_rows: list[dict[str, float | str]] = []
    for eta in ETAS:
        for mode_name, sector, ell in MODE_FAMILIES:
            for k_factor in K_REFERENCE_FACTORS:
                order0 = evolve_mode(
                    eta, sector, ell, k_factor, MAIN_FINAL_EFOLDS, initial_order=0
                )
                order1 = evolve_mode(
                    eta, sector, ell, k_factor, MAIN_FINAL_EFOLDS, initial_order=1
                )
                for row, label in (
                    (order0, "instantaneous_negative_energy_state"),
                    (order1, "first_adiabatic_order_corrected_state"),
                ):
                    row["mode_name"] = mode_name
                    row["initial_state_label"] = label
                    mode_rows.append(row)

    expected_rows = len(ETAS) * len(MODE_FAMILIES) * len(K_REFERENCE_FACTORS) * 2
    if len(mode_rows) != expected_rows:
        raise ArithmeticError("Unexpected Dirac mode scan row count.")
    if max(float(row["norm_drift"]) for row in mode_rows) > NORM_TOLERANCE:
        raise ArithmeticError("Dirac mode norm conservation exceeded tolerance.")

    zero_rows = [
        row for row in mode_rows if row["mode_name"] == "neutral_zero"
    ]
    if max(float(row["beta_squared"]) for row in zero_rows) > ZERO_MODE_OCCUPATION_TOLERANCE:
        raise ArithmeticError("Neutral Dirac zero mode was not conformally protected.")

    convergence_rows: list[dict[str, float | str]] = []
    for eta in ETAS:
        for mode_name, sector, ell in MODE_FAMILIES[1:]:
            for final_efolds in CONVERGENCE_FINAL_EFOLDS:
                row = evolve_mode(
                    eta, sector, ell, 1.0, final_efolds, initial_order=1
                )
                row["mode_name"] = mode_name
                convergence_rows.append(row)

    for eta in ETAS:
        for mode_name, _sector, _ell in MODE_FAMILIES[1:]:
            values = [
                float(row["beta_squared"])
                for row in convergence_rows
                if float(row["eta"]) == eta and row["mode_name"] == mode_name
            ]
            rel = abs(values[1] - values[2]) / max(values[2], 1.0e-14)
            if rel > CONVERGENCE_RELATIVE_TOLERANCE:
                raise ArithmeticError(
                    f"Dirac occupation did not converge for eta={eta}, mode={mode_name}: {rel}"
                )

    OUTPUT_MODES.parent.mkdir(parents=True, exist_ok=True)
    with OUTPUT_MODES.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=list(mode_rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(mode_rows)

    with OUTPUT_CONVERGENCE.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream,
            fieldnames=list(convergence_rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(convergence_rows)

    print("Conditional fermionic KK Bogoliubov mode scan on exact kination")
    for eta in ETAS:
        for mode_name in ("neutral_n1", "charged_lightest"):
            rows = [
                row for row in mode_rows
                if float(row["eta"]) == eta
                and row["mode_name"] == mode_name
                and float(row["k_reference_factor"]) == 1.0
            ]
            beta0 = next(float(row["beta_squared"]) for row in rows if row["initial_order"] == 0)
            beta1 = next(float(row["beta_squared"]) for row in rows if row["initial_order"] == 1)
            print(
                f"eta={eta:.2f}, mode={mode_name}: "
                f"beta2_inst={beta0:.6e}, beta2_adiabatic1={beta1:.6e}"
            )
    print(f"wrote: {OUTPUT_MODES}")
    print(f"wrote: {OUTPUT_CONVERGENCE}")
    print(
        "SCOPE: occupation depends on the finite-time in-state; "
        "no pre-kination vacuum or total KK energy density is inferred."
    )


if __name__ == "__main__":
    main()
