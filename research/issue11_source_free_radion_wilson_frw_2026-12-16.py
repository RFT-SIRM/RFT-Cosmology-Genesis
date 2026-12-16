"""Source-free Einstein-frame radion/Wilson-line FRW audit for Issue #11.

This integrates only the two scalar zero modes from the existing reduced
5D action. There is no radiation fluid, phenomenological source, CS term,
or external energy-exchange term in the equations. It evolves from just
inside the H4/tracker window until the first U_r=0 surface, a declared
small-x domain boundary, or the maximum integration time. The local
H4/tracker interval is tracked as a diagnostic, not used as an artificial
integration endpoint.
"""
from __future__ import annotations

import csv
import importlib.util
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp, trapezoid

ROOT = Path(__file__).resolve().parents[1]
FRW_PATH = ROOT / "research/radion_frw_h4_tracker_integration_2026-12-12.py"
PROFILE_CSV = ROOT / "research/data/issue11_source_free_frw_profile_2026-12-16.csv"
SUMMARY_CSV = ROOT / "research/data/issue11_source_free_frw_summary_2026-12-16.csv"

R = 0.005
M4 = 2.435e18
M_CHARGED = 1.0e10
G4_VALUES = (1.0e-8, math.sqrt(1.0e-15), 1.0e-7)
INITIAL_X_FACTOR = 1.02
X_VALUES = (-0.20, 0.10, 0.40, 0.70)
Z_VALUES = (-0.02, 0.0, 0.02)
PHASE_OFFSETS = (-1.0, -0.3, 0.0, 0.3, 1.0)
N_MAX = 8.0
PROFILE_POINTS = 801
RTOL = 5.0e-9
ATOL = 2.0e-11
MAX_STEP = 0.005
FRIEDMANN_TOLERANCE = 2.0e-7
CONTINUITY_TOLERANCE = 2.0e-4
REFLECTION_TOLERANCE = 2.0e-6
RADIATION_LIKE_TOLERANCE = 0.05

BETA = math.sqrt(2.0 / 3.0)
SQRT6 = math.sqrt(6.0)
SQRT32 = math.sqrt(3.0 / 2.0)
ZETA5 = 1.0369277551433698852


def load_reference_module():
    if not FRW_PATH.is_file():
        raise FileNotFoundError(f"Missing reference potential module: {FRW_PATH}")
    spec = importlib.util.spec_from_file_location("issue11_frw_reference", FRW_PATH)
    if spec is None or spec.loader is None:
        raise RuntimeError("Could not load the existing one-loop potential module.")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def series_full(x: float, theta: float) -> tuple[float, float, float, float]:
    """P, P_x, P_theta, P_thetatheta for the massive winding series."""
    if x <= 0.0:
        raise ValueError("The compactification parameter x must be positive.")
    theta = math.remainder(theta, 2.0 * math.pi)
    nmax = max(64, math.ceil(45.0 / x))
    n = np.arange(1, nmax + 1, dtype=float)
    y = n * x
    exponential = np.exp(-y)
    cosine = np.cos(n * theta)
    sine = np.sin(n * theta)
    a_n = exponential * (1.0 + y + y * y / 3.0) / n**5
    p = float(np.sum(a_n * cosine))
    p_x = float(np.sum(
        -x * (1.0 + y) * exponential * cosine / (3.0 * n**3)
    ))
    p_theta = float(np.sum(-n * a_n * sine))
    p_thetatheta = float(np.sum(-n * n * a_n * cosine))
    if abs(math.sin(theta)) < 1e-14:
        p_theta = 0.0
    return p, p_x, p_theta, p_thetatheta


def potential_bundle(frw, x: float, theta: float):
    charged = series_full(x, theta)
    neutral = series_full(R * x, 0.0)
    u = -2.0 * frw.ZETA5 + charged[0] + 4.0 * neutral[0]
    u_x = charged[1] + 4.0 * R * neutral[1]
    u_theta = charged[2]
    u_thetatheta = charged[3]
    return u, u_x, u_theta, u_thetatheta


def wrap_phase(theta: float) -> float:
    return math.atan2(math.sin(theta - math.pi), math.cos(theta - math.pi))


def derivative_consistency_audit(frw, x_samples: tuple[float, ...]) -> dict[str, float]:
    """Cross-check the local potential series against the repository source."""
    max_source = 0.0
    max_x_fd = 0.0
    max_theta_fd = 0.0
    max_reflection = 0.0
    theta_offsets = (-1.0, -0.3, 0.0, 0.3, 1.0)

    def relative_error(a: float, b: float, floor: float = 1e-12) -> float:
        return abs(a - b) / max(abs(a), abs(b), floor)

    for x in x_samples:
        for delta in theta_offsets:
            theta = math.pi + delta
            local = series_full(float(x), theta)
            source = frw.series_bundle(float(x), theta)
            max_source = max(
                max_source,
                relative_error(local[0], float(source[0])),
                relative_error(local[1], float(source[1])),
                relative_error(local[3], float(source[3])),
            )

            hx = max(1e-7, 2e-5 * float(x))
            ux_fd = (
                potential_bundle(frw, float(x) + hx, theta)[0]
                - potential_bundle(frw, float(x) - hx, theta)[0]
            ) / (2.0 * hx)
            ux_local = potential_bundle(frw, float(x), theta)[1]
            max_x_fd = max(max_x_fd, relative_error(ux_local, ux_fd, 1e-11))

            if abs(delta) > 1e-8:
                ht = 2e-5
                ut_fd = (
                    series_full(float(x), theta + ht)[0]
                    - series_full(float(x), theta - ht)[0]
                ) / (2.0 * ht)
                max_theta_fd = max(
                    max_theta_fd,
                    relative_error(local[2], ut_fd, 1e-11),
                )

            reflected = series_full(float(x), math.pi - delta)
            U_plus = potential_bundle(frw, float(x), theta)[0]
            U_minus = potential_bundle(frw, float(x), math.pi - delta)[0]
            Utheta_plus = local[2]
            Utheta_minus = reflected[2]
            max_reflection = max(
                max_reflection,
                relative_error(U_plus, U_minus, 1e-12),
                relative_error(Utheta_plus, -Utheta_minus, 1e-12),
            )

    result = {
        "source_series_relative_residual": max_source,
        "x_derivative_finite_difference_relative_residual": max_x_fd,
        "theta_derivative_finite_difference_relative_residual": max_theta_fd,
        "potential_reflection_relative_residual": max_reflection,
    }
    if max_source > 2e-8:
        raise ArithmeticError(f"Local winding series differs from source implementation: {result}")
    if max_x_fd > 2e-5 or max_theta_fd > 2e-5:
        raise ArithmeticError(f"Potential derivative finite-difference audit failed: {result}")
    if max_reflection > 2e-8:
        raise ArithmeticError(f"Potential reflection audit failed: {result}")
    return result


def make_rhs(frw, g4: float):
    m4 = float(frw.M4)
    mpsi = float(frw.M_CHARGED)
    beta = math.sqrt(2.0 / 3.0)
    potential_scale = float(frw.POTENTIAL_SCALE)

    def rhs(_n: float, state: np.ndarray):
        u, theta, X, Z, log_h = map(float, state)
        x = math.exp(u)
        U, Ux, Utheta, _Utt = potential_bundle(frw, x, theta)
        f = mpsi / (g4 * x)
        H2 = math.exp(2.0 * log_h)
        epsilon_h = 3.0 * (X * X + Z * Z)
        theta_prime = SQRT6 * m4 * Z / f

        # Evaluate the canonical potential forces directly instead of
        # dividing by U. This remains regular as U approaches zero.
        V_chi = (
            beta * potential_scale * (x * Ux - 6.0 * U)
            / (m4 * x**6)
        )
        V_theta = potential_scale * Utheta / x**6
        chi_force = -V_chi / (SQRT6 * m4 * H2)
        theta_force = -V_theta / (SQRT6 * m4 * f * H2)

        # No Omega_r state or radiation source appears here.
        X_prime = -3.0 * X - 2.0 * Z * Z + chi_force + epsilon_h * X
        Z_prime = -3.0 * Z + 2.0 * X * Z + theta_force + epsilon_h * Z
        log_h_prime = -epsilon_h
        return [2.0 * X, theta_prime, X_prime, Z_prime, log_h_prime]

    return rhs


def integrate_case(frw, x_lower: float, x_upper: float, x_initial: float, g4: float,
                  X0: float, Z0: float, delta0: float, case_index: int):
    x0 = x_initial
    theta0 = math.pi + delta0
    u0 = math.log(x0)
    U0 = potential_bundle(frw, x0, theta0)[0]
    if U0 <= 0.0:
        raise ArithmeticError(f"Non-positive initial U for case {case_index}.")
    Y20 = 1.0 - X0 * X0 - Z0 * Z0
    if Y20 <= 0.0:
        raise ArithmeticError("Initial scalar kinetic fractions exceed unity.")

    V0 = float(frw.POTENTIAL_SCALE) * U0 / x0**6
    H0 = math.sqrt(V0 / (3.0 * M4**2 * Y20))
    initial = np.array([u0, theta0, X0, Z0, math.log(H0)], dtype=float)

    def potential_zero_event(_n, y):
        x_event = math.exp(float(y[0]))
        return potential_bundle(frw, x_event, float(y[1]))[0]

    potential_zero_event.terminal = True
    potential_zero_event.direction = -1

    x_floor = 1.0
    def lower_domain_event(_n, y):
        return math.exp(float(y[0])) - x_floor

    lower_domain_event.terminal = True
    lower_domain_event.direction = -1

    solution = solve_ivp(
        make_rhs(frw, g4),
        (0.0, N_MAX),
        initial,
        method="DOP853",
        rtol=RTOL,
        atol=ATOL,
        max_step=MAX_STEP,
        dense_output=True,
        events=(potential_zero_event, lower_domain_event),
    )
    if not solution.success:
        raise RuntimeError(f"Case {case_index}: {solution.message}")

    n_final = float(solution.t[-1])
    n_grid = np.linspace(0.0, n_final, PROFILE_POINTS)
    states = solution.sol(n_grid)
    u, theta, X, Z, log_h = states
    x = np.exp(u)
    H = np.exp(log_h)
    Y2 = 1.0 - X * X - Z * Z
    kinetic_fraction = X * X + Z * Z
    w_scalar = 2.0 * kinetic_fraction - 1.0
    epsilon_h = 3.0 * kinetic_fraction

    rows = []
    friedmann_max = 0.0
    for i in range(len(n_grid)):
        Ui, Uxi, Uti, Utti = potential_bundle(frw, float(x[i]), float(theta[i]))
        Vi = float(frw.POTENTIAL_SCALE) * Ui / float(x[i])**6
        f = M_CHARGED / (g4 * float(x[i]))
        Hi = float(H[i])
        Y2_from_action = Vi / (3.0 * M4**2 * Hi**2)
        constraint = float(X[i]**2 + Z[i]**2 + Y2_from_action - 1.0)
        friedmann_max = max(friedmann_max, abs(constraint))
        Vtheta_theta = float(frw.POTENTIAL_SCALE) * Utti / float(x[i])**6
        # Potential curvature only; this omits field-space and turn contributions.
        mtheta_potential2_over_H2 = Vtheta_theta / (f * f * Hi * Hi)
        phase_fraction = abs(Ui - potential_bundle(frw, float(x[i]), math.pi)[0]) / max(
            abs(potential_bundle(frw, float(x[i]), math.pi)[0]), 1e-300
        )
        rows.append({
            "case_index": case_index,
            "g4_prime": g4,
            "X_initial": X0,
            "Z_initial": Z0,
            "initial_phase_offset": delta0,
            "N": float(n_grid[i]),
            "x": float(x[i]),
            "inside_local_H4_tracker_window": bool(x_lower <= x[i] <= x_upper),
            "phase_barrier_relative_to_theta_pi": float(phase_fraction),
            "theta_unwrapped": float(theta[i]),
            "delta_theta_to_pi": wrap_phase(float(theta[i])),
            "X": float(X[i]),
            "Z": float(Z[i]),
            "Y2_scalar": float(Y2[i]),
            "Omega_r_external": 0.0,
            "H_GeV": Hi,
            "w_scalar_total": float(w_scalar[i]),
            "epsilon_H": float(epsilon_h[i]),
            "mtheta_potential2_over_H2": float(mtheta_potential2_over_H2),
            "phase_barrier_fraction": float(phase_fraction),
            "friedmann_constraint_residual": constraint,
        })

    # Differential and integrated continuity identities:
    # d ln(rho_phi)/dN + 3(1+w_phi)=0, with rho_phi=3 M4^2 H^2.
    dlogrho_dN = np.gradient(2.0 * log_h, n_grid, edge_order=2)
    continuity_differential = dlogrho_dN + 3.0 * (1.0 + w_scalar)
    continuity_differential_max = (
        float(np.max(np.abs(continuity_differential[2:-2])))
        if len(n_grid) > 4 else 0.0
    )
    continuity_integral = (
        2.0 * (log_h - log_h[0])
        + cumulative_trapezoid(3.0 * (1.0 + w_scalar), x=n_grid, initial=0.0)
    )
    continuity_integral_max = float(np.max(np.abs(continuity_integral)))

    radiation_mask = np.abs(w_scalar - 1.0 / 3.0) <= RADIATION_LIKE_TOLERANCE
    radiation_like_efolds = float(
        trapezoid(radiation_mask.astype(float), x=n_grid)
    ) if len(n_grid) > 1 else 0.0
    if np.any(radiation_mask):
        first = int(np.flatnonzero(radiation_mask)[0])
        last = int(np.flatnonzero(radiation_mask)[-1])
        radiation_like_start = float(n_grid[first])
        radiation_like_end = float(n_grid[last])
        radiation_like_span = radiation_like_end - radiation_like_start
    else:
        radiation_like_start = ""
        radiation_like_end = ""
        radiation_like_span = 0.0

    summary = {
        "case_index": case_index,
        "g4_prime": g4,
        "X_initial": X0,
        "Z_initial": Z0,
        "initial_phase_offset": delta0,
        "N_duration": n_final,
        "x_initial": x0,
        "x_final": float(x[-1]),
        "final_phase_offset_to_pi": wrap_phase(float(theta[-1])),
        "phase_drift_radians": float(theta[-1] - theta0),
        "phase_turns": float((theta[-1] - theta0) / (2.0 * math.pi)),
        "N_first_exit_local_H4_tracker_window": float(n_grid[np.flatnonzero(~np.array([row["inside_local_H4_tracker_window"] for row in rows], dtype=bool))[0]]) if np.any(~np.array([row["inside_local_H4_tracker_window"] for row in rows], dtype=bool)) else "",
        "first_local_window_exit_direction": (
            "below_lower" if float(x[np.flatnonzero(~np.array([row["inside_local_H4_tracker_window"] for row in rows], dtype=bool))[0]]) < x_lower
            else "above_upper"
        ) if np.any(~np.array([row["inside_local_H4_tracker_window"] for row in rows], dtype=bool)) else "",
        "w_scalar_initial": float(w_scalar[0]),
        "w_scalar_final": float(w_scalar[-1]),
        "w_scalar_min": float(np.min(w_scalar)),
        "w_scalar_max": float(np.max(w_scalar)),
        "mean_w_scalar": float(trapezoid(w_scalar, x=n_grid) / n_final) if n_final > 0 else float(w_scalar[0]),
        "radiation_like_total_efolds_abs_w_minus_1_3_le_0_05": radiation_like_efolds,
        "radiation_like_sampled_first_N": radiation_like_start,
        "radiation_like_sampled_last_N": radiation_like_end,
        "radiation_like_first_to_last_span_N_not_assumed_contiguous": radiation_like_span,
        "mtheta_potential2_over_H2_initial": float(rows[0]["mtheta_potential2_over_H2"]),
        "mtheta_potential2_over_H2_final": float(rows[-1]["mtheta_potential2_over_H2"]),
        "phase_barrier_fraction_initial": float(rows[0]["phase_barrier_fraction"]),
        "phase_barrier_fraction_final": float(rows[-1]["phase_barrier_fraction"]),
        "friedmann_max_abs_residual": friedmann_max,
        "scalar_continuity_integral_max_abs_residual": continuity_integral_max,
        "scalar_continuity_differential_grid_diagnostic": continuity_differential_max,
        "termination": (
            "potential_zero" if len(solution.t_events[0]) else
            "x_floor" if len(solution.t_events[1]) else
            "N_max"
        ),
        "U_at_termination": float(potential_bundle(frw, float(x[-1]), float(theta[-1]))[0]),
    }
    return summary, rows


def reflection_audit(rows_by_case: dict[tuple, list[dict[str, Any]]]) -> dict[str, float]:
    max_x = max_theta = max_X = max_Z = max_H_relative = 0.0
    unique_pairs = 0
    visited: set[tuple] = set()

    for key, rows in rows_by_case.items():
        if key in visited:
            continue
        g4, X0, Z0, delta = key
        partner_key = (g4, X0, -Z0, -delta)
        if partner_key not in rows_by_case:
            raise ArithmeticError(f"Missing reflection partner for case {key}.")
        partner = rows_by_case[partner_key]
        if len(rows) != len(partner):
            raise ArithmeticError(f"Reflection pair has different profile lengths: {key}.")

        visited.add(key)
        visited.add(partner_key)
        unique_pairs += 1

        for a, b in zip(rows, partner):
            max_x = max(max_x, abs(float(a["x"]) - float(b["x"])))
            max_theta = max(
                max_theta,
                abs(float(a["delta_theta_to_pi"]) + float(b["delta_theta_to_pi"]))
            )
            max_X = max(max_X, abs(float(a["X"]) - float(b["X"])))
            max_Z = max(max_Z, abs(float(a["Z"]) + float(b["Z"])))
            h_a = float(a["H_GeV"])
            h_b = float(b["H_GeV"])
            h_scale = max(abs(h_a), abs(h_b), 1.0e-300)
            max_H_relative = max(max_H_relative, abs(h_a - h_b) / h_scale)

    if not rows_by_case:
        raise ArithmeticError("The reflection audit received no trajectories.")
    if len(visited) != len(rows_by_case):
        raise ArithmeticError("The reflection audit did not visit every trajectory.")

    return {
        "unique_reflection_orbits_checked": float(unique_pairs),
        "max_abs_x_residual": max_x,
        "max_abs_reflected_phase_sum_rad": max_theta,
        "max_abs_X_residual": max_X,
        "max_abs_reflected_Z_sum": max_Z,
        "max_relative_H_residual": max_H_relative,
    }

def main() -> None:
    frw = load_reference_module()
    x_h4 = float(frw.find_h4_threshold())
    _x_zero, x_lower, x_upper = frw.find_window(R, x_h4)
    x_initial = x_lower * INITIAL_X_FACTOR
    if not (x_lower < x_initial < x_upper):
        raise ArithmeticError("The source-free initial x is outside the selected H4/tracker window.")

    print("SOURCE-FREE RADION/WILSON-LINE FRW AUDIT")
    print(f"r = {R:.6g}; x window = [{x_lower:.9f}, {x_upper:.9f}]")
    print(f"initial x = {x_initial:.9f} ({INITIAL_X_FACTOR:.4f} x_lower); no radiation fluid is included")
    initial_barrier = abs(
        potential_bundle(frw, x_initial, math.pi + 1.0)[0]
        - potential_bundle(frw, x_initial, math.pi)[0]
    ) / abs(potential_bundle(frw, x_initial, math.pi)[0])
    print(f"initial phase-barrier fraction at |delta theta|=1: {initial_barrier:.9e}")
    print("integration endpoint: first U_r=0 crossing, x=1 domain floor, or N_MAX")
    derivative_audit = derivative_consistency_audit(
        frw, (x_initial, math.sqrt(x_initial * x_upper), x_upper)
    )
    print(f"potential derivative/source audit max relative residual: {max(derivative_audit.values()):.9e}")
    lambda_values = []
    for x in np.linspace(x_lower, x_upper, 101):
        U, Ux, _Ut, _Utt = potential_bundle(frw, float(x), math.pi)
        lambda_values.append(-BETA * (float(x) * Ux / U - 6.0))
    lambda_min = float(min(lambda_values))
    lambda_max = float(max(lambda_values))
    lambda2_min = float(min(value * value for value in lambda_values))
    if lambda2_min <= 6.0:
        raise ArithmeticError("The selected window does not satisfy lambda_eff^2 > 6.")
    print(f"lambda_eff range = [{lambda_min:.9f}, {lambda_max:.9f}]")
    print(f"minimum lambda_eff^2 = {lambda2_min:.9f} (> 6)")

    summary_rows: list[dict[str, Any]] = []
    profile_rows: list[dict[str, Any]] = []
    case_rows: dict[tuple, list[dict[str, Any]]] = {}
    case_index = 0

    for g4 in G4_VALUES:
        for X0 in X_VALUES:
            for Z0 in Z_VALUES:
                for delta0 in PHASE_OFFSETS:
                    case_index += 1
                    summary, profile = integrate_case(
                        frw, x_lower, x_upper, x_initial, g4, X0, Z0, delta0, case_index
                    )
                    if summary["friedmann_max_abs_residual"] > FRIEDMANN_TOLERANCE:
                        raise ArithmeticError(f"Friedmann residual failed in case {case_index}.")
                    if summary["scalar_continuity_integral_max_abs_residual"] > CONTINUITY_TOLERANCE:
                        raise ArithmeticError(f"Integrated scalar continuity residual failed in case {case_index}.")
                    summary_rows.append(summary)
                    profile_rows.extend(profile)
                    case_rows[(g4, X0, Z0, delta0)] = profile

    reflection = reflection_audit(case_rows)
    expected_unique_orbits = (
        len(G4_VALUES) * len(X_VALUES)
        * ((len(Z_VALUES) * len(PHASE_OFFSETS) + 1) // 2)
    )
    if int(reflection["unique_reflection_orbits_checked"]) != expected_unique_orbits:
        raise ArithmeticError(
            "Reflection audit did not cover the expected number of unique orbits: "
            f"{reflection['unique_reflection_orbits_checked']} != {expected_unique_orbits}"
        )
    reflection_residuals = {
        key: value for key, value in reflection.items()
        if key != "unique_reflection_orbits_checked"
    }
    reflection_max = max(reflection_residuals.values())
    if reflection_max > REFLECTION_TOLERANCE:
        raise ArithmeticError(f"Reflection-symmetry audit failed: {reflection}")

    for row in summary_rows:
        row.update({f"reflection_{key}": value for key, value in reflection.items()})

    SUMMARY_CSV.parent.mkdir(parents=True, exist_ok=True)
    PROFILE_CSV.parent.mkdir(parents=True, exist_ok=True)
    write_csv(SUMMARY_CSV, summary_rows)
    write_csv(PROFILE_CSV, profile_rows)

    w_finals = [float(row["w_scalar_final"]) for row in summary_rows]
    rad_durations = [
        float(row["radiation_like_total_efolds_abs_w_minus_1_3_le_0_05"])
        for row in summary_rows
    ]
    signed_m2 = [
        float(value)
        for profile in profile_rows
        for value in [profile["mtheta_potential2_over_H2"]]
    ]
    print(f"completed trajectories: {len(summary_rows)}")
    print(f"w_scalar_final range: [{min(w_finals):.9e}, {max(w_finals):.9e}]")
    print(f"radiation-like total e-fold measure max: {max(rad_durations):.9e}")
    print(f"signed potential-only angular curvature/H^2 range: [{min(signed_m2):.9e}, {max(signed_m2):.9e}]")
    print(f"mean initial phase-barrier fraction: {np.mean([float(r['phase_barrier_fraction_initial']) for r in summary_rows]):.9e}")
    print(f"reflection audit max residual: {reflection_max:.9e}")
    print(f"Friedmann max residual: {max(float(r['friedmann_max_abs_residual']) for r in summary_rows):.9e}")
    print(f"integrated continuity max residual: {max(float(r['scalar_continuity_integral_max_abs_residual']) for r in summary_rows):.9e}")
    print(f"differential continuity grid diagnostic max: {max(float(r['scalar_continuity_differential_grid_diagnostic']) for r in summary_rows):.9e}")
    print(f"wrote {PROFILE_CSV}")
    print(f"wrote {SUMMARY_CSV}")
    print("SCOPE: finite-time source-free homogeneous two-field system; no matter/radiation fluid or particle backreaction.")


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ArithmeticError("Refusing to write an empty CSV.")
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


if __name__ == "__main__":
    main()
