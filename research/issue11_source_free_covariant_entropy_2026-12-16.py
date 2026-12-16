"""Covariant Wilson-line entropy stability on source-free radion FRW backgrounds.

The background is the source-free scalar-only two-field system introduced
in ISSUE11_SOURCE_FREE_RADION_WILSON_FRW_2026-12-16.md.  The trajectory is
the invariant straight solution theta=pi, Z=0.  The entropy perturbation is
therefore decoupled from the adiabatic mode at linear order.

No radiation fluid, phenomenological source, or Chern-Simons term is used.
This is a classical linear stability/transfer calculation, not a quantum
particle-production or reheating calculation.
"""
from __future__ import annotations

import csv
import importlib.util
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parents[1]
SOURCE_FREE_PATH = ROOT / "research/issue11_source_free_radion_wilson_frw_2026-12-16.py"
PROFILE_OUT = ROOT / "research/data/issue11_source_free_entropy_mode_profile_2026-12-16.csv"
SUMMARY_OUT = ROOT / "research/data/issue11_source_free_entropy_mode_summary_2026-12-16.csv"
MASS_OUT = ROOT / "research/data/issue11_source_free_entropy_mass_components_2026-12-16.csv"

R = 0.005
X_INITIAL_FACTOR = 1.02
X_INITIAL_VALUES = (-0.20, 0.10, 0.40, 0.70)
G4_VALUES = (1e-12, 1e-10, 1e-8, math.sqrt(1e-15), 1e-7, 1e-6)
K_END_TARGETS = (0.0, 0.1, 1.0, 10.0)

BACKGROUND_POINTS = 2401
MODE_POINTS = 401
N_MAX = 8.0
BACKGROUND_RTOL = 2e-10
BACKGROUND_ATOL = 2e-12
MODE_RTOL = 2e-9
MODE_ATOL = 2e-11
MAX_MODE_STEP = 0.01

FRIEDMANN_TOLERANCE = 2e-7
CONTINUITY_TOLERANCE = 2e-4
MASS_SOURCE_TOLERANCE = 2e-8
WRONSKIAN_TOLERANCE = 2e-6
MODE_CONVERGENCE_TOLERANCE = 2e-6

BETA = math.sqrt(2.0 / 3.0)


def load_source_free_module():
    spec = importlib.util.spec_from_file_location(
        "issue11_source_free_reference", SOURCE_FREE_PATH
    )
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load source-free background module: {SOURCE_FREE_PATH}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def make_background(frw, source_free, x_lower: float, x_upper: float,
                    X0: float, case_index: int) -> dict[str, Any]:
    """Reintegrate the theta=pi, Z=0 background with no radiation component."""
    x0 = x_lower * X_INITIAL_FACTOR
    theta0 = math.pi
    Y20 = 1.0 - X0 * X0
    if Y20 <= 0.0:
        raise ArithmeticError(f"Invalid scalar-only initial kinetic fraction for X0={X0}.")

    U0 = source_free.potential_bundle(frw, x0, theta0)[0]
    if U0 <= 0.0:
        raise ArithmeticError(f"Non-positive initial potential for source-free case {case_index}.")

    V0 = float(frw.POTENTIAL_SCALE) * U0 / x0**6
    H0 = math.sqrt(V0 / (3.0 * float(frw.M4)**2 * Y20))
    initial = np.array([math.log(x0), theta0, X0, 0.0, math.log(H0)], dtype=float)

    lower_event = lambda _n, y: math.exp(float(y[0])) - x_lower
    lower_event.terminal = True
    lower_event.direction = -1
    upper_event = lambda _n, y: math.exp(float(y[0])) - x_upper
    upper_event.terminal = True
    upper_event.direction = 1

    # Since theta=pi and Z=0 are an invariant submanifold, g4 does not
    # affect the homogeneous background; it enters only the entropy mass.
    solution = solve_ivp(
        source_free.make_rhs(frw, 1e-8),
        (0.0, N_MAX),
        initial,
        method="DOP853",
        rtol=BACKGROUND_RTOL,
        atol=BACKGROUND_ATOL,
        max_step=0.002,
        dense_output=True,
        events=(lower_event, upper_event),
    )
    if not solution.success:
        raise RuntimeError(f"Source-free background case {case_index}: {solution.message}")
    if len(solution.t_events[1]) != 1:
        raise ArithmeticError(
            f"Source-free background case {case_index} did not reach the upper H4-window boundary."
        )

    n_end = float(solution.t_events[1][0])
    N = np.linspace(0.0, n_end, BACKGROUND_POINTS)
    u, theta, X, Z, logH = solution.sol(N)
    x = np.exp(u)
    H = np.exp(logH)
    epsilon = 3.0 * (X * X + Z * Z)
    w_scalar = 2.0 * (X * X + Z * Z) - 1.0

    friedmann_residual = np.empty_like(N)
    for i, (xx, tt, xxv, zz, hh) in enumerate(zip(x, theta, X, Z, H)):
        U = source_free.potential_bundle(frw, float(xx), float(tt))[0]
        V = float(frw.POTENTIAL_SCALE) * U / float(xx)**6
        y2_action = V / (3.0 * float(frw.M4)**2 * float(hh)**2)
        friedmann_residual[i] = float(xxv * xxv + zz * zz + y2_action - 1.0)

    continuity = (
        2.0 * (logH - logH[0])
        + cumulative_trapezoid(3.0 * (1.0 + w_scalar), x=N, initial=0.0)
    )
    if float(np.max(np.abs(friedmann_residual))) > FRIEDMANN_TOLERANCE:
        raise ArithmeticError(
            f"Source-free background Friedmann residual failed for X0={X0}: "
            f"{np.max(np.abs(friedmann_residual))}"
        )
    if float(np.max(np.abs(continuity))) > CONTINUITY_TOLERANCE:
        raise ArithmeticError(
            f"Source-free background continuity residual failed for X0={X0}: "
            f"{np.max(np.abs(continuity))}"
        )
    if float(np.max(np.abs(theta - math.pi))) > 1e-12 or float(np.max(np.abs(Z))) > 1e-12:
        raise ArithmeticError("The supposedly straight theta=pi background left its invariant submanifold.")

    return {
        "case_index": case_index,
        "X0": float(X0),
        "x0": float(x0),
        "N": N,
        "x": x,
        "theta": theta,
        "X": X,
        "Z": Z,
        "logH": logH,
        "H": H,
        "epsilon": epsilon,
        "w_scalar": w_scalar,
        "friedmann_residual": friedmann_residual,
        "continuity_residual": continuity,
        "N_end": n_end,
        "H0": float(H[0]),
        "H_end": float(H[-1]),
        "X_end": float(X[-1]),
        "w_end": float(w_scalar[-1]),
        "friedmann_max": float(np.max(np.abs(friedmann_residual))),
        "continuity_max": float(np.max(np.abs(continuity))),
        "solver_nfev": int(solution.nfev),
    }


def covariant_entropy_mass(frw, source_free, background: dict[str, Any],
                           g4: float) -> dict[str, np.ndarray | float]:
    """Evaluate m_s^2 = V_;ss + (1/2) R_fs dot(sigma)^2 on a straight path."""
    x = background["x"]
    X = background["X"]
    H = background["H"]
    M4 = float(frw.M4)
    M = float(frw.M_CHARGED)
    scale = float(frw.POTENTIAL_SCALE)
    f = M / (g4 * x)
    Vtheta_theta = np.empty_like(x)
    Vchi = np.empty_like(x)
    U_values = np.empty_like(x)
    Utheta_theta = np.empty_like(x)

    for i, xx in enumerate(x):
        U, Ux, _Ut, Utt = source_free.potential_bundle(frw, float(xx), math.pi)
        U_values[i] = U
        Utheta_theta[i] = Utt
        Vtheta_theta[i] = scale * Utt / float(xx)**6
        Vx = scale * (Ux / float(xx)**6 - 6.0 * U / float(xx)**7)
        Vchi[i] = BETA * float(xx) * Vx / M4

    if np.any(Vtheta_theta <= 0.0):
        raise ArithmeticError(f"Non-positive V_theta_theta on theta=pi for g4={g4}.")
    H2 = H * H
    angular_over_H2 = Vtheta_theta / (f * f * H2)
    connection_over_H2 = -BETA * Vchi / (M4 * H2)
    field_curvature = -4.0 * X * X
    mass_over_H2 = angular_over_H2 + connection_over_H2 + field_curvature

    # Independent scalar-slope representation:
    # V_;ss/H^2 = (g4*A)^2 + 3*beta*lambda_chi*Y^2,
    # with lambda_chi=-M4*V_chi/V and Y^2=V/(3 M4^2 H^2).
    V_values = scale * U_values / x**6
    Y2_action = V_values / (3.0 * M4 * M4 * H2)
    lambda_chi = -BETA * (
        x * np.array([
            source_free.potential_bundle(frw, float(xx), math.pi)[1]
            for xx in x
        ]) / U_values - 6.0
    )
    mass_from_slopes = (
        angular_over_H2
        + 3.0 * BETA * lambda_chi * Y2_action
        + field_curvature
    )
    factorization_scale = np.maximum.reduce((
        np.abs(mass_over_H2),
        np.abs(mass_from_slopes),
        np.ones_like(mass_over_H2),
    ))
    factorization_residual = float(
        np.max(np.abs(mass_from_slopes - mass_over_H2) / factorization_scale)
    )

    # Independent algebraic representation of the covariant Hessian:
    # Gamma^chi_{theta theta}=+beta*f^2/M4 and
    # V_;ss=(V_theta_theta-Gamma^chi_{theta theta}V_chi)/f^2.
    gamma_chi_theta_theta = BETA * f * f / M4
    covariant_hessian_over_H2 = (
        Vtheta_theta - gamma_chi_theta_theta * Vchi
    ) / (f * f * H2)
    mass_from_tensor_over_H2 = covariant_hessian_over_H2 + field_curvature
    tensor_residual = float(np.max(np.abs(mass_from_tensor_over_H2 - mass_over_H2)))

    expected_R = -4.0 / (3.0 * M4 * M4)
    computed_R = -2.0 * BETA * BETA / (M4 * M4)
    curvature_identity_residual = abs(computed_R - expected_R) / abs(expected_R)

    # Cross-check the winding-series U and U_theta_theta against the
    # repository's reference implementation at the sampled x values.
    source_residual = 0.0
    for i in np.unique(np.linspace(0, len(x) - 1, 17, dtype=int)):
        ref = frw.series_bundle(float(x[i]), math.pi)
        local = source_free.series_full(float(x[i]), math.pi)
        for a, b in ((local[0], ref[0]), (local[1], ref[1]), (local[3], ref[3])):
            source_residual = max(
                source_residual,
                abs(float(a) - float(b)) / max(abs(float(a)), abs(float(b)), 1e-300),
            )
    if source_residual > MASS_SOURCE_TOLERANCE:
        raise ArithmeticError(f"Potential/derivative source check failed: {source_residual}")
    if tensor_residual > 1e-10 or curvature_identity_residual > 1e-12:
        raise ArithmeticError(
            "Covariant entropy-mass tensor identity failed: "
            f"tensor={tensor_residual}, curvature={curvature_identity_residual}"
        )
    if factorization_residual > 2e-9:
        raise ArithmeticError(
            "Covariant entropy-mass slope factorization failed: "
            f"{factorization_residual}"
        )

    return {
        "f": f,
        "U": U_values,
        "U_theta_theta": Utheta_theta,
        "V_theta_theta": Vtheta_theta,
        "V_chi": Vchi,
        "angular_over_H2": angular_over_H2,
        "connection_over_H2": connection_over_H2,
        "field_curvature_over_H2": field_curvature,
        "mass_over_H2": mass_over_H2,
        "tensor_identity_residual": tensor_residual,
        "curvature_identity_residual": float(curvature_identity_residual),
        "slope_factorization_residual": factorization_residual,
        "source_relative_residual": float(source_residual),
    }


def integrate_entropy_modes(background: dict[str, Any], mass: dict[str, Any],
                            K_end: float, convergence_check: bool) -> tuple[dict[str, Any], list[dict[str, Any]]]:
    N_bg = background["N"]
    N0 = float(N_bg[0])
    N1 = float(N_bg[-1])
    N_out = np.linspace(N0, N1, MODE_POINTS)

    epsilon_spline = CubicSpline(N_bg, background["epsilon"])
    X_spline = CubicSpline(N_bg, background["X"])
    x_spline = CubicSpline(N_bg, background["x"])
    logH_spline = CubicSpline(N_bg, background["logH"])
    mass_spline = CubicSpline(N_bg, mass["mass_over_H2"])

    H0 = float(background["H0"])
    H1 = float(background["H_end"])
    if K_end == 0.0:
        kappa0 = 0.0
    else:
        kappa0 = K_end * math.exp(N1 - N0) * H1 / H0

    def kappa_at(n: float) -> float:
        if kappa0 == 0.0:
            return 0.0
        return kappa0 * math.exp(-(n - N0) + float(logH_spline(N0)) - float(logH_spline(n)))

    kappa_grid = np.array([kappa_at(float(n)) for n in N_bg])
    omega2_bg = kappa_grid * kappa_grid + np.asarray(mass["mass_over_H2"], dtype=float)
    max_frequency = math.sqrt(max(float(np.max(np.abs(omega2_bg))), 1.0))
    max_step = min(MAX_MODE_STEP, 0.05 / max_frequency)

    def rhs(n: float, state: np.ndarray) -> list[float]:
        q1, p1, q2, p2 = map(float, state)
        eps = float(epsilon_spline(n))
        ms2 = float(mass_spline(n))
        kap = kappa_at(n)
        omega2 = kap * kap + ms2
        friction = 3.0 - eps
        return [
            p1,
            -friction * p1 - omega2 * q1,
            p2,
            -friction * p2 - omega2 * q2,
        ]

    initial = np.array([1.0, 0.0, 0.0, 1.0], dtype=float)

    def run_mode(rtol: float, atol: float, step: float):
        solution = solve_ivp(
            rhs,
            (N0, N1),
            initial,
            method="DOP853",
            rtol=rtol,
            atol=atol,
            max_step=step,
            t_eval=N_out,
        )
        if not solution.success or solution.y.shape[1] != len(N_out):
            raise RuntimeError(f"Entropy-mode integration failed: {solution.message}")
        return solution.y, int(solution.nfev)

    states, nfev = run_mode(MODE_RTOL, MODE_ATOL, max_step)
    convergence_relative = float("nan")
    if convergence_check:
        refined, _ = run_mode(
            MODE_RTOL / 10.0,
            MODE_ATOL / 10.0,
            max_step / 2.0,
        )
        convergence_relative = float(
            np.max(np.abs(states - refined))
            / max(1.0, float(np.max(np.abs(refined))))
        )
        if not math.isfinite(convergence_relative) or convergence_relative > MODE_CONVERGENCE_TOLERANCE:
            raise ArithmeticError(
                f"High-K entropy mode convergence failed: {convergence_relative}"
            )

    q1, p1, q2, p2 = states
    transfer_sigma_max = np.empty(len(N_out), dtype=float)
    transfer_sigma_min = np.empty(len(N_out), dtype=float)
    transfer_det = np.empty(len(N_out), dtype=float)
    phase_transfer = np.empty(len(N_out), dtype=float)
    phase_velocity_transfer = np.empty(len(N_out), dtype=float)
    X_out = X_spline(N_out)
    x_out = x_spline(N_out)
    eps_out = epsilon_spline(N_out)
    logH_out = logH_spline(N_out)
    kappa_out = np.array([kappa_at(float(n)) for n in N_out])
    omega2_out = kappa_out * kappa_out + mass_spline(N_out)

    # The initial condition delta(theta)_N=0 corresponds to
    # (Q_s,Q_{s,N})=(1,-2X0), because f_N/f=-2X on x_N=2X.
    X0 = float(background["X0"])
    q_phase = q1 - 2.0 * X0 * q2
    p_phase = p1 - 2.0 * X0 * p2
    phase_transfer[:] = (x_out / float(background["x0"])) * q_phase
    phase_velocity_transfer[:] = (
        x_out / float(background["x0"])
    ) * (p_phase + 2.0 * X_out * q_phase)

    gamma_bg = 3.0 - np.asarray(background["epsilon"], dtype=float)
    determinant_expected_bg = np.exp(
        -cumulative_trapezoid(gamma_bg, x=N_bg, initial=0.0)
    )
    determinant_expected = np.interp(N_out, N_bg, determinant_expected_bg)
    wronskian_relative = np.empty(len(N_out), dtype=float)

    for i in range(len(N_out)):
        transfer = np.array([
            [q1[i], q2[i]],
            [p1[i], p2[i]],
        ], dtype=float)
        singular_values = np.linalg.svd(transfer, compute_uv=False)
        transfer_sigma_max[i] = float(singular_values[0])
        transfer_sigma_min[i] = float(singular_values[-1])
        transfer_det[i] = float(np.linalg.det(transfer))
        wronskian_relative[i] = abs(transfer_det[i] - determinant_expected[i]) / max(
            abs(determinant_expected[i]), 1e-300
        )

    wronskian_max = float(np.max(wronskian_relative))
    if wronskian_max > WRONSKIAN_TOLERANCE:
        raise ArithmeticError(f"Entropy-mode Liouville/Wronskian identity failed: {wronskian_max}")

    negative_mass_efolds = float(
        np.trapezoid((mass_spline(N_out) < 0.0).astype(float), x=N_out)
    )
    negative_frequency_efolds = float(
        np.trapezoid((omega2_out < 0.0).astype(float), x=N_out)
    )
    phase_max_index = int(np.argmax(np.abs(phase_transfer)))
    sigma_max_index = int(np.argmax(transfer_sigma_max))
    negative_mass_indices = np.flatnonzero(mass_spline(N_out) < 0.0)
    negative_frequency_indices = np.flatnonzero(omega2_out < 0.0)
    first_negative_mass_N = (
        float(N_out[int(negative_mass_indices[0])])
        if len(negative_mass_indices) else float("nan")
    )
    last_negative_mass_N = (
        float(N_out[int(negative_mass_indices[-1])])
        if len(negative_mass_indices) else float("nan")
    )
    first_negative_frequency_N = (
        float(N_out[int(negative_frequency_indices[0])])
        if len(negative_frequency_indices) else float("nan")
    )
    last_negative_frequency_N = (
        float(N_out[int(negative_frequency_indices[-1])])
        if len(negative_frequency_indices) else float("nan")
    )
    summary = {
        "background_case": int(background["case_index"]),
        "X_initial": X0,
        "g4_prime": float(mass.get("g4_prime", float("nan"))),
        "K_final_target": float(K_end),
        "N_duration": float(N1 - N0),
        "H_initial_GeV": H0,
        "H_final_GeV": H1,
        "X_final": float(background["X_end"]),
        "w_scalar_final": float(background["w_end"]),
        "m_s2_over_H2_min": float(np.min(mass_spline(N_out))),
        "m_s2_over_H2_max": float(np.max(mass_spline(N_out))),
        "N_at_min_m_s2_over_H2": float(N_out[int(np.argmin(mass_spline(N_out)))]),
        "m_s2_negative_total_efolds": negative_mass_efolds,
        "first_N_with_m_s2_negative": first_negative_mass_N,
        "last_N_with_m_s2_negative": last_negative_mass_N,
        "omega2_over_H2_min": float(np.min(omega2_out)),
        "omega2_negative_total_efolds": negative_frequency_efolds,
        "first_N_with_omega2_negative": first_negative_frequency_N,
        "last_N_with_omega2_negative": last_negative_frequency_N,
        "K_initial": float(kappa0),
        "K_final_actual": float(kappa_out[-1]),
        "phase_transfer_final": float(phase_transfer[-1]),
        "phase_transfer_max_abs": float(np.max(np.abs(phase_transfer))),
        "N_at_phase_transfer_max_abs": float(N_out[phase_max_index]),
        "phase_velocity_transfer_final": float(phase_velocity_transfer[-1]),
        "sigma_max_final": float(transfer_sigma_max[-1]),
        "sigma_min_final": float(transfer_sigma_min[-1]),
        "sigma_max_over_interval": float(transfer_sigma_max[sigma_max_index]),
        "N_at_sigma_max_over_interval": float(N_out[sigma_max_index]),
        "determinant_final": float(transfer_det[-1]),
        "liouville_expected_determinant_final": float(determinant_expected[-1]),
        "wronskian_liouville_max_relative_residual": wronskian_max,
        "high_K_mode_convergence_relative": convergence_relative,
        "mode_solver_nfev": nfev,
        "max_step_N": float(max_step),
    }

    profile_rows = []
    mass_over_H2 = np.asarray(mass["mass_over_H2"], dtype=float)
    angular_over_H2 = np.asarray(mass["angular_over_H2"], dtype=float)
    connection_over_H2 = np.asarray(mass["connection_over_H2"], dtype=float)
    curvature_over_H2 = np.asarray(mass["field_curvature_over_H2"], dtype=float)
    for i, n in enumerate(N_out):
        profile_rows.append({
            "background_case": int(background["case_index"]),
            "X_initial": X0,
            "g4_prime": float(mass["g4_prime"]),
            "K_final_target": float(K_end),
            "N": float(n),
            "x": float(x_out[i]),
            "X": float(X_out[i]),
            "epsilon_H": float(eps_out[i]),
            "H_GeV": math.exp(float(logH_out[i])),
            "K_over_aH": float(kappa_out[i]),
            "angular_potential_term_over_H2": float(np.interp(n, N_bg, angular_over_H2)),
            "covariant_connection_term_over_H2": float(np.interp(n, N_bg, connection_over_H2)),
            "field_space_curvature_term_over_H2": float(np.interp(n, N_bg, curvature_over_H2)),
            "m_s2_over_H2": float(omega2_out[i] - kappa_out[i]**2),
            "omega_mode2_over_H2": float(omega2_out[i]),
            "Q1": float(q1[i]),
            "Q1_N": float(p1[i]),
            "Q2": float(q2[i]),
            "Q2_N": float(p2[i]),
            "phase_transfer_delta_theta": float(phase_transfer[i]),
            "phase_velocity_transfer": float(phase_velocity_transfer[i]),
            "transfer_sigma_max": float(transfer_sigma_max[i]),
            "transfer_sigma_min": float(transfer_sigma_min[i]),
            "transfer_determinant": float(transfer_det[i]),
            "liouville_relative_residual": float(wronskian_relative[i]),
        })

    return summary, profile_rows


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ArithmeticError(f"Refusing to write an empty CSV: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def main() -> None:
    source_free = load_source_free_module()
    frw = source_free.load_reference_module()
    x_h4 = float(frw.find_h4_threshold())
    _x_zero, x_lower, x_upper = frw.find_window(R, x_h4)
    x_initial = x_lower * X_INITIAL_FACTOR

    print("SOURCE-FREE COVARIANT WILSON-LINE ENTROPY STABILITY")
    print(f"r={R:.6g}; x window=[{x_lower:.9f},{x_upper:.9f}]")
    print(f"x_initial={x_initial:.9f}; background X0 grid={X_INITIAL_VALUES}")
    print(f"g4 grid={G4_VALUES}; K_end grid={K_END_TARGETS}")
    print("Omega_r=0; theta=pi; Z=0; turn rate=0")

    backgrounds = []
    for index, X0 in enumerate(X_INITIAL_VALUES, start=1):
        background = make_background(
            frw, source_free, x_lower, x_upper, float(X0), index
        )
        backgrounds.append(background)
        print(
            f"background X0={X0:+.3f}: N_end={background['N_end']:.9f}, "
            f"w_end={background['w_end']:.9f}, "
            f"Friedmann={background['friedmann_max']:.3e}"
        )

    summaries: list[dict[str, Any]] = []
    profiles: list[dict[str, Any]] = []
    mass_diagnostics: list[dict[str, Any]] = []
    mode_index = 0

    for background in backgrounds:
        for g4 in G4_VALUES:
            mode_index += 1
            mass = covariant_entropy_mass(frw, source_free, background, float(g4))
            mass["g4_prime"] = float(g4)
            mass_diagnostics.append({
                "background_case": background["case_index"],
                "X_initial": background["X0"],
                "g4_prime": float(g4),
                "background_N_duration": float(background["N_end"]),
                "background_X_final": float(background["X_end"]),
                "background_w_scalar_final": float(background["w_end"]),
                "background_friedmann_max_abs_residual": float(background["friedmann_max"]),
                "background_continuity_max_abs_residual": float(background["continuity_max"]),
                "m_s2_over_H2_min": float(np.min(mass["mass_over_H2"])),
                "first_N_with_m_s2_negative": float(background["N"][np.flatnonzero(mass["mass_over_H2"] < 0.0)[0]]) if np.any(mass["mass_over_H2"] < 0.0) else float("nan"),
                "m_s2_over_H2_max": float(np.max(mass["mass_over_H2"])),
                "angular_term_initial": float(mass["angular_over_H2"][0]),
                "connection_term_initial": float(mass["connection_over_H2"][0]),
                "curvature_term_initial": float(mass["field_curvature_over_H2"][0]),
                "angular_term_final": float(mass["angular_over_H2"][-1]),
                "connection_term_final": float(mass["connection_over_H2"][-1]),
                "curvature_term_final": float(mass["field_curvature_over_H2"][-1]),
                "tensor_identity_residual": float(mass["tensor_identity_residual"]),
                "curvature_identity_residual": float(mass["curvature_identity_residual"]),
                "slope_factorization_residual": float(mass["slope_factorization_residual"]),
                "potential_source_relative_residual": float(mass["source_relative_residual"]),
            })

            for K_end in K_END_TARGETS:
                summary, profile = integrate_entropy_modes(
                    background, mass, float(K_end), convergence_check=(K_end == 10.0)
                )
                summaries.append(summary)
                profiles.extend(profile)

    if len(backgrounds) != len(X_INITIAL_VALUES):
        raise ArithmeticError("Not all source-free backgrounds were integrated.")
    expected_modes = len(X_INITIAL_VALUES) * len(G4_VALUES) * len(K_END_TARGETS)
    if len(summaries) != expected_modes:
        raise ArithmeticError(f"Expected {expected_modes} perturbation runs, got {len(summaries)}.")

    write_csv(SUMMARY_OUT, summaries)
    write_csv(PROFILE_OUT, profiles)
    write_csv(MASS_OUT, mass_diagnostics)

    mass_min = min(float(r["m_s2_over_H2_min"]) for r in summaries)
    mass_max = max(float(r["m_s2_over_H2_max"]) for r in summaries)
    negative_cases = sum(float(r["m_s2_negative_total_efolds"]) > 0.0 for r in summaries)
    tachyonic_mode_cases = sum(float(r["omega2_negative_total_efolds"]) > 0.0 for r in summaries)
    phase_max = max(float(r["phase_transfer_max_abs"]) for r in summaries)
    wronskian_max = max(float(r["wronskian_liouville_max_relative_residual"]) for r in summaries)
    convergence_max = max(
        float(r["high_K_mode_convergence_relative"])
        for r in summaries if math.isfinite(float(r["high_K_mode_convergence_relative"]))
    )
    print(f"completed mode integrations: {len(summaries)}")
    print(f"covariant m_s^2/H^2 global range: [{mass_min:.9e},{mass_max:.9e}]")
    print(f"runs with m_s^2<0 over nonzero measure: {negative_cases}")
    print(f"runs with k^2/a^2+m_s^2<0 over nonzero measure: {tachyonic_mode_cases}")
    print(f"maximum |delta_theta/delta_theta_0|: {phase_max:.9e}")
    print(f"maximum Wronskian-Liouville residual: {wronskian_max:.9e}")
    print(f"maximum high-K refinement residual: {convergence_max:.9e}")
    print(f"wrote {PROFILE_OUT}")
    print(f"wrote {SUMMARY_OUT}")
    print(f"wrote {MASS_OUT}")
    print(
        "SCOPE: classical linear entropy stability on finite source-free "
        "straight backgrounds; no quantum-vacuum normalization, particle "
        "number, backreaction, or thermalization."
    )


if __name__ == "__main__":
    main()
