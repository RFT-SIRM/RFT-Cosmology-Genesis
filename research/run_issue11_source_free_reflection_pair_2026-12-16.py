"""Audit reflected pairs using one shared hybrid e-fold/cosmic-time integration."""
from __future__ import annotations

import argparse
import csv
import importlib.util
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp

ROOT = Path(__file__).resolve().parents[1]
CASE_RUNNER_PATH = ROOT / "research/run_issue11_source_free_nonlinear_case_2026-12-16.py"
REFLECTION_TOLERANCE = 2.0e-6
# The unwrapped phase winds up to ~1e5 rad and more. A fixed 2e-6 rad bound is
# then below what double precision can resolve: shifting the initial phase by
# 1e-12 moves the final phase of case 2 by about 3e-5 rad. The phase residual is
# therefore scaled so that the bound is max(2e-6 rad, 1e-8 * |theta - pi|).
PHASE_RELATIVE_TOLERANCE = 1.0e-8
COMPARISON_POINTS = 401
GROUP_COUNT = 12
REFLECTION_RTOL = 5.0e-11
REFLECTION_COSMIC_RTOL = 5.0e-13
DEFAULT_MAX_STEP_N = 2.5e-3
DEFAULT_MAX_STEP_TAU = 100.0


def load_case_runner():
    spec = importlib.util.spec_from_file_location(
        "issue11_source_free_case_runner", CASE_RUNNER_PATH
    )
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load case runner from {CASE_RUNNER_PATH}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def reflected_case_id(case_id: int) -> int:
    if not 1 <= case_id <= 180:
        raise ValueError(f"Primary case ID must be in [1, 180], got {case_id}.")
    gi, local = divmod(case_id - 1, 60)
    xi, local = divmod(local, 15)
    zi, di = divmod(local, 5)
    return ((gi * 4 + xi) * 3 + (2 - zi)) * 5 + (4 - di) + 1


def reflection_representatives() -> list[tuple[int, int]]:
    pairs = [
        (case_id, reflected_case_id(case_id))
        for case_id in range(1, 181)
        if case_id <= reflected_case_id(case_id)
    ]
    if len(pairs) != 96:
        raise ArithmeticError(
            f"Reflection mapping produced {len(pairs)} orbits; expected 96."
        )
    return pairs


def write_csv(path: Path, row: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(row), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerow(row)


def physical_reflection_residuals(left: np.ndarray, right: np.ndarray) -> dict[str, float]:
    """Residuals on physical variables; the accumulated torque is auxiliary."""
    return {
        "u": float(np.max(np.abs(left[0] - right[0]))),
        "theta_sum": float(np.max(
            np.abs(left[1] + right[1] - 2.0 * math.pi)
            / np.maximum(
                1.0,
                (PHASE_RELATIVE_TOLERANCE / REFLECTION_TOLERANCE)
                * np.abs(left[1] - math.pi),
            )
        )),
        "q": float(np.max(np.abs(left[2] - right[2]))),
        "p_sum": float(np.max(np.abs(left[3] + right[3]))),
        "h": float(np.max(np.abs(left[4] - right[4]))),
        "N": float(np.max(np.abs(left[5] - right[5]))),
    }


def run_pair(
    pair_index: int,
    pair: tuple[int, int],
    case_runner,
    solver,
    system,
    max_step_N: float,
    max_step_tau: float,
    output_dir: Path,
) -> dict[str, Any]:
    left_id, right_id = pair
    g4, X0, Z0, delta0 = case_runner.primary_parameters(solver, left_id)
    right_g4, right_X0, right_Z0, right_delta0 = case_runner.primary_parameters(
        solver, right_id
    )
    if (
        g4 != right_g4
        or X0 != right_X0
        or not math.isclose(Z0, -right_Z0, rel_tol=0.0, abs_tol=1e-14)
        or not math.isclose(delta0, -right_delta0, rel_tol=0.0, abs_tol=1e-14)
    ):
        raise ArithmeticError(f"Invalid reflected-pair mapping: {left_id} -> {right_id}.")

    left_initial, H_ref = system.initial_state(X0, Z0, delta0, g4)
    right_initial, right_H_ref = system.initial_state(
        right_X0, right_Z0, right_delta0, right_g4
    )
    href_relative = abs(H_ref - right_H_ref) / max(abs(H_ref), abs(right_H_ref), 1e-300)
    if href_relative > 1e-14:
        raise ArithmeticError(
            f"Reflected pair has inconsistent H_ref: relative difference={href_relative:.3e}."
        )

    initial_residuals = physical_reflection_residuals(
        left_initial.reshape(7, 1), right_initial.reshape(7, 1)
    )
    initial_max = max(initial_residuals.values())
    if initial_max > 1e-13:
        raise ArithmeticError(
            f"Initial reflection data are inconsistent for {left_id}/{right_id}: "
            f"{initial_residuals}"
        )

    # The e-fold chart is regular through V=0. Evolve both reflected systems
    # together so they share one adaptive N grid and one switch surface.
    left_efold_initial = np.array(
        [left_initial[0], left_initial[1], left_initial[2], left_initial[3], 0.0],
        dtype=float,
    )
    right_efold_initial = np.array(
        [right_initial[0], right_initial[1], right_initial[2], right_initial[3], 0.0],
        dtype=float,
    )
    efold_y0 = np.concatenate((left_efold_initial, right_efold_initial))
    potential_norm = 3.0 * system.M4**2 * H_ref**2

    def normalized_potential(u: float, theta: float) -> float:
        return system.potential(math.exp(float(u)), float(theta))["V"] / potential_norm

    def positive_hubble(state: np.ndarray) -> float:
        u, theta, q, p, _torque = map(float, state)
        h2 = q*q + p*p + normalized_potential(u, theta)
        if not math.isfinite(h2) or h2 <= 0.0:
            raise ArithmeticError(f"Non-positive expanding-chart h^2={h2}.")
        return math.sqrt(h2)

    def one_efold_rhs(N: float, state: np.ndarray) -> np.ndarray:
        u, theta, q, p, _torque = map(float, state)
        x = math.exp(u)
        data = system.potential(x, theta)
        f = system.geometry(x, g4)
        h = positive_hubble(state)
        q_prime = (
            -3.0*q - 2.0*p*p/h
            - data["Vchi"] / (math.sqrt(6.0)*system.M4*H_ref**2*h)
        )
        p_prime = (
            -3.0*p + 2.0*q*p/h
            - data["Vtheta"] / (math.sqrt(6.0)*system.M4*f*H_ref**2*h)
        )
        torque_prime = -math.exp(3.0*N)*data["Vtheta"] / (
            math.sqrt(6.0)*system.M4*H_ref**2*h
        )
        return np.array([
            2.0*q/h,
            math.sqrt(6.0)*system.M4*p/(f*h),
            q_prime,
            p_prime,
            torque_prime,
        ], dtype=float)

    def paired_efold_rhs(N: float, state: np.ndarray) -> np.ndarray:
        return np.concatenate((
            one_efold_rhs(N, state[:5]),
            one_efold_rhs(N, state[5:]),
        ))

    def switch_measure(state: np.ndarray) -> float:
        u, theta, q, p, _torque = map(float, state)
        data = system.potential(math.exp(u), theta)
        kinetic = q*q + p*p
        if data["U"] >= 0.0 or kinetic <= 0.0:
            return 1.0
        potential_fraction = data["V"] / potential_norm
        total = kinetic + potential_fraction
        return total / max(kinetic, abs(potential_fraction), 1e-300)

    def switch_event(_N: float, state: np.ndarray) -> float:
        # Average of the two theoretically identical reflection-invariant
        # switch measures; report their difference as a separate diagnostic.
        return 0.5*(switch_measure(state[:5]) + switch_measure(state[5:])) - solver.COSMIC_SWITCH_ENERGY_RATIO

    def expansion_limit(N: float, _state: np.ndarray) -> float:
        return float(N) - solver.EXPANSION_EFOLDS_LIMIT

    switch_event.direction = -1
    switch_event.terminal = True
    expansion_limit.direction = 1
    expansion_limit.terminal = True

    efold_atol_one = np.array(
        [2e-11, 2e-11, 2e-14, 2e-14, 2e-12], dtype=float
    )
    efold_solution = solve_ivp(
        paired_efold_rhs,
        (0.0, float(solver.EXPANSION_EFOLDS_LIMIT)),
        efold_y0,
        method="DOP853",
        rtol=REFLECTION_RTOL,
        atol=np.concatenate((efold_atol_one, efold_atol_one)),
        max_step=max_step_N,
        dense_output=True,
        events=(switch_event, expansion_limit),
    )
    if not efold_solution.success:
        raise RuntimeError(
            f"Joint e-fold integration failed for {left_id}/{right_id}: "
            f"{efold_solution.message}"
        )
    # Some trajectories (theta=pi with Z=0) expand for the whole e-fold budget
    # and never need the cosmic-time chart. Anything else is a failure.
    switched = len(efold_solution.t_events[0]) > 0
    if not switched and not len(efold_solution.t_events[1]):
        raise ArithmeticError(
            f"Joint e-fold stage ended without a switch or the expansion limit "
            f"for {left_id}/{right_id}."
        )
    N_switch = float(efold_solution.t[-1])
    switch_left = np.asarray(efold_solution.y[:5, -1], dtype=float)
    switch_right = np.asarray(efold_solution.y[5:, -1], dtype=float)
    left_measure = switch_measure(switch_left)
    right_measure = switch_measure(switch_right)
    switch_measure_difference = abs(left_measure - right_measure)
    if switch_measure_difference > 2e-8:
        raise ArithmeticError(
            f"Reflected chart-switch surfaces disagree for {left_id}/{right_id}: "
            f"{left_measure:.12g} vs {right_measure:.12g}."
        )

    # Integrate both N -> tau maps in one auxiliary solve using the shared
    # dense e-fold background.
    def tau_pair_rhs(N: float, _tau: np.ndarray) -> np.ndarray:
        states = np.asarray(efold_solution.sol(float(N)), dtype=float)
        return np.array([
            1.0/positive_hubble(states[:5]),
            1.0/positive_hubble(states[5:]),
        ], dtype=float)

    tau_solution = solve_ivp(
        tau_pair_rhs,
        (0.0, N_switch),
        np.zeros(2, dtype=float),
        method="DOP853",
        rtol=2.0e-11,
        atol=np.array([1e-12, 1e-12], dtype=float),
        max_step=max_step_N/2.0,
        dense_output=True,
    )
    if not tau_solution.success or tau_solution.sol is None:
        raise RuntimeError(
            f"Joint e-fold time quadrature failed for {left_id}/{right_id}: "
            f"{tau_solution.message}"
        )
    tau_switches = np.asarray(tau_solution.sol(N_switch), dtype=float)
    tau_switch = float(np.mean(tau_switches))
    switch_time_relative = abs(float(tau_switches[0]-tau_switches[1])) / max(
        1.0, abs(float(tau_switches[0])), abs(float(tau_switches[1]))
    )

    def e_fold_to_cosmic(state: np.ndarray, N: float) -> np.ndarray:
        u, theta, q, p, torque = map(float, state)
        h = positive_hubble(state)
        return np.array([u, theta, q, p, h, N, torque], dtype=float)

    if not switched:
        N_samples = np.linspace(0.0, N_switch, COMPARISON_POINTS)
        samples = np.asarray(efold_solution.sol(N_samples), dtype=float)
        left = np.array([
            e_fold_to_cosmic(samples[:5, i], float(N)) for i, N in enumerate(N_samples)
        ]).T
        right = np.array([
            e_fold_to_cosmic(samples[5:, i], float(N)) for i, N in enumerate(N_samples)
        ]).T
        taus = np.asarray(tau_solution.sol(N_samples), dtype=float)
        residuals = {
            f"expanding_{key}": value
            for key, value in physical_reflection_residuals(left, right).items()
        }
        residuals["expanding_cosmic_time_relative"] = float(np.max(
            np.abs(taus[0] - taus[1])
            / np.maximum(1.0, np.maximum(np.abs(taus[0]), np.abs(taus[1])))
        ))
        friedmann = []
        for states in (left, right):
            worst = 0.0
            for state in states.T:
                u, theta, q, p, h, _N, _torque = map(float, state)
                v = system.potential(math.exp(u), theta)["V"] / potential_norm
                scale = max(h*h, q*q, p*p, abs(v), 1e-30)
                worst = max(worst, abs(system.constraint(state, g4, H_ref)) / scale)
            friedmann.append(worst)
        maximum_residual = max(residuals.values())
        row = {
            "pair_index": pair_index,
            "case_id_left": left_id,
            "case_id_right": right_id,
            "g4_prime": g4,
            "X_initial": X0,
            "Z_initial_left": Z0,
            "phase_offset_initial_left": delta0,
            "cosmic_stage": 0,
            "N_end": N_switch,
            "tau_end": tau_switch,
            "Friedmann_left_max_relative_residual": friedmann[0],
            "Friedmann_right_max_relative_residual": friedmann[1],
            **{f"reflection_{key}_residual": value for key, value in residuals.items()},
            "reflection_max_residual": maximum_residual,
            "reflection_tolerance": REFLECTION_TOLERANCE,
        }
        write_csv(output_dir / f"reflection_pair_{pair_index}.csv", row)
        print(
            f"reflection {pair_index}: {left_id}/{right_id}; no turnaround; "
            f"max={maximum_residual:.3e}", flush=True,
        )
        if (
            not math.isfinite(maximum_residual)
            or maximum_residual > REFLECTION_TOLERANCE
            or max(friedmann) > solver.FRIEDMANN_TOLERANCE
        ):
            raise ArithmeticError(
                f"Expanding-only reflection failed for {left_id}/{right_id}: "
                f"max={maximum_residual:.3e}; Friedmann={friedmann}."
            )
        return row

    switch_left_cosmic = e_fold_to_cosmic(switch_left, N_switch)
    switch_right_cosmic = e_fold_to_cosmic(switch_right, N_switch)
    cosmic_y0 = np.concatenate((switch_left_cosmic, switch_right_cosmic))

    # Continue both fields through H=0 with the same cosmic-time adaptive mesh.
    def paired_cosmic_rhs(tau: float, state: np.ndarray) -> np.ndarray:
        return np.concatenate((
            system.rhs(tau, state[:7], g4, H_ref),
            system.rhs(tau, state[7:], g4, H_ref),
        ))

    def mean_hubble(_tau: float, state: np.ndarray) -> float:
        return 0.5*(float(state[4]) + float(state[11]))

    def h0_event(tau: float, state: np.ndarray) -> float:
        return mean_hubble(tau, state)

    def hminus_event(tau: float, state: np.ndarray) -> float:
        return mean_hubble(tau, state) - solver.NEGATIVE_HUBBLE_LIMIT

    def contraction_limit(_tau: float, state: np.ndarray) -> float:
        return 0.5*(float(state[5]) + float(state[12])) + solver.CONTRACTION_EFOLDS_LIMIT

    def lower_x_limit(_tau: float, state: np.ndarray) -> float:
        x_left = math.exp(float(state[0]))
        x_right = math.exp(float(state[7]))
        x_initial = math.exp(float(left_initial[0]))
        return 0.5*(x_left+x_right) - solver.X_FLOOR_FACTOR*x_initial

    def upper_x_limit(_tau: float, state: np.ndarray) -> float:
        x_left = math.exp(float(state[0]))
        x_right = math.exp(float(state[7]))
        return solver.X_CEILING - 0.5*(x_left+x_right)

    h0_event.direction = -1
    h0_event.terminal = False
    hminus_event.direction = -1
    hminus_event.terminal = True
    contraction_limit.direction = -1
    contraction_limit.terminal = True
    lower_x_limit.direction = -1
    lower_x_limit.terminal = True
    upper_x_limit.direction = -1
    upper_x_limit.terminal = True

    cosmic_atol_one = np.array(
        [2e-11, 2e-11, 2e-14, 2e-17, 2e-14, 2e-11, 2e-12],
        dtype=float,
    )
    cosmic_solution = solve_ivp(
        paired_cosmic_rhs,
        (0.0, float(solver.TAU_MAX)),
        cosmic_y0,
        method="DOP853",
        rtol=REFLECTION_COSMIC_RTOL,
        atol=np.concatenate((cosmic_atol_one, cosmic_atol_one)),
        max_step=max_step_tau,
        dense_output=True,
        events=(
            h0_event, hminus_event, contraction_limit, lower_x_limit, upper_x_limit
        ),
    )
    if not cosmic_solution.success or cosmic_solution.sol is None:
        raise RuntimeError(
            f"Joint cosmic-time integration failed for {left_id}/{right_id}: "
            f"{cosmic_solution.message}"
        )
    if len(cosmic_solution.t) < 2:
        raise ArithmeticError(
            f"Joint cosmic-time integration made no progress for {left_id}/{right_id}."
        )

    # Sample the shared e-fold prefix and shared cosmic continuation separately.
    N_samples = np.linspace(0.0, N_switch, COMPARISON_POINTS)
    efold_samples = np.asarray(efold_solution.sol(N_samples), dtype=float)
    prefix_left = np.empty((7, COMPARISON_POINTS), dtype=float)
    prefix_right = np.empty((7, COMPARISON_POINTS), dtype=float)
    for i, N in enumerate(N_samples):
        prefix_left[:, i] = e_fold_to_cosmic(efold_samples[:5, i], float(N))
        prefix_right[:, i] = e_fold_to_cosmic(efold_samples[5:, i], float(N))
    tau_prefix = np.asarray(tau_solution.sol(N_samples), dtype=float)
    prefix_residuals = physical_reflection_residuals(prefix_left, prefix_right)
    tau_prefix_relative = np.max(
        np.abs(tau_prefix[0] - tau_prefix[1])
        / np.maximum(1.0, np.maximum(np.abs(tau_prefix[0]), np.abs(tau_prefix[1])))
    )

    tau_end_local = float(cosmic_solution.t[-1])
    tau_cosmic = np.linspace(0.0, tau_end_local, COMPARISON_POINTS)
    cosmic_samples = np.asarray(cosmic_solution.sol(tau_cosmic), dtype=float)
    cosmic_left = cosmic_samples[:7]
    cosmic_right = cosmic_samples[7:]
    cosmic_residuals = physical_reflection_residuals(cosmic_left, cosmic_right)

    residuals = {
        **{f"expanding_{key}": value for key, value in prefix_residuals.items()},
        **{f"cosmic_{key}": value for key, value in cosmic_residuals.items()},
        "expanding_cosmic_time_relative": float(tau_prefix_relative),
        "switch_measure_relative_difference": switch_measure_difference,
        "switch_time_relative_difference": switch_time_relative,
    }

    h0_events = cosmic_solution.t_events[0]
    hminus_events = cosmic_solution.t_events[1]
    if len(h0_events):
        h0_state = np.asarray(cosmic_solution.y_events[0][0], dtype=float)
        residuals.update({
            f"H0_{key}": value
            for key, value in physical_reflection_residuals(
                h0_state[:7].reshape(7, 1), h0_state[7:].reshape(7, 1)
            ).items()
        })
    if len(hminus_events):
        hminus_state = np.asarray(cosmic_solution.y_events[1][0], dtype=float)
        residuals.update({
            f"Hminus01_{key}": value
            for key, value in physical_reflection_residuals(
                hminus_state[:7].reshape(7, 1), hminus_state[7:].reshape(7, 1)
            ).items()
        })

    def friedmann_max(states: np.ndarray) -> float:
        maximum = 0.0
        for index in range(states.shape[1]):
            state = states[:, index]
            residual = abs(system.constraint(state, g4, H_ref))
            u, theta, q, p, h, _N, _torque = map(float, state)
            V = system.potential(math.exp(u), theta)["V"]
            v = V / potential_norm
            scale = max(h*h, q*q, p*p, abs(v), 1e-30)
            maximum = max(maximum, residual/scale)
        return maximum

    friedmann_left = max(friedmann_max(prefix_left), friedmann_max(cosmic_left))
    friedmann_right = max(friedmann_max(prefix_right), friedmann_max(cosmic_right))
    maximum_residual = max(residuals.values())
    worst_component = max(residuals, key=residuals.get)
    phase_expanding = float(prefix_residuals["theta_sum"])
    phase_cosmic = float(cosmic_residuals["theta_sum"])

    row: dict[str, Any] = {
        "pair_index": pair_index,
        "case_id_left": left_id,
        "case_id_right": right_id,
        "g4_prime": g4,
        "X_initial": X0,
        "Z_initial_left": Z0,
        "phase_offset_initial_left": delta0,
        "cosmic_stage": 1,
        "N_switch": N_switch,
        "tau_switch": tau_switch,
        "tau_end": tau_switch + tau_end_local,
        "e_fold_solver_steps": len(efold_solution.t),
        "time_quadrature_steps": len(tau_solution.t),
        "cosmic_solver_steps": len(cosmic_solution.t),
        "reflection_e_fold_rtol": REFLECTION_RTOL,
        "reflection_cosmic_rtol": REFLECTION_COSMIC_RTOL,
        "H0_event_count": len(h0_events),
        "Hminus01_event_count": len(hminus_events),
        "expanding_phase_max_residual": phase_expanding,
        "cosmic_phase_max_residual": phase_cosmic,
        "cosmic_phase_max_absolute_rad": float(np.max(np.abs(
            cosmic_left[1] + cosmic_right[1] - 2.0 * math.pi
        ))),
        "cosmic_phase_max_winding_rad": float(np.max(np.abs(
            cosmic_left[1] - math.pi
        ))),
        "Friedmann_left_max_relative_residual": friedmann_left,
        "Friedmann_right_max_relative_residual": friedmann_right,
        **{f"reflection_{key}_residual": value for key, value in residuals.items()},
        "reflection_max_residual": maximum_residual,
        "reflection_worst_component": worst_component,
        "reflection_tolerance": REFLECTION_TOLERANCE,
    }
    write_csv(output_dir / f"reflection_pair_{pair_index}.csv", row)
    print(
        f"reflection {pair_index}: {left_id}/{right_id}; "
        f"max={maximum_residual:.3e} ({worst_component}); "
        f"phase=({phase_expanding:.3e},{phase_cosmic:.3e}); "
        f"Friedmann=({friedmann_left:.3e},{friedmann_right:.3e}); "
        f"steps=({len(efold_solution.t)},{len(cosmic_solution.t)})",
        flush=True,
    )

    if (
        not math.isfinite(maximum_residual)
        or maximum_residual > REFLECTION_TOLERANCE
        or max(friedmann_left, friedmann_right) > solver.FRIEDMANN_TOLERANCE
        or len(hminus_events) != 1
    ):
        raise ArithmeticError(
            f"Joint hybrid reflection failed for {left_id}/{right_id}: "
            f"max={maximum_residual:.3e} in {worst_component}; "
            f"Friedmann=({friedmann_left:.3e},{friedmann_right:.3e}); "
            f"H0={len(h0_events)}, Hminus01={len(hminus_events)}; "
            f"limit={REFLECTION_TOLERANCE:.3e}"
        )
    return row


def run_group(
    group_index: int,
    max_step_N: float,
    max_step_tau: float,
    output_dir: Path,
) -> list[dict[str, Any]]:
    if not 0 <= group_index < GROUP_COUNT:
        raise ValueError(f"group-index must be in [0, {GROUP_COUNT - 1}].")
    for value, name in ((max_step_N, "max-step"), (max_step_tau, "cosmic-max-step")):
        if not math.isfinite(value) or value <= 0.0:
            raise ValueError(f"{name} must be finite and positive.")

    case_runner = load_case_runner()
    solver = case_runner.load_solver()
    solver.RTOL = REFLECTION_RTOL
    system, _source_free, _frw = case_runner.load_system(solver)
    selected = [
        (pair_index, pair)
        for pair_index, pair in enumerate(reflection_representatives())
        if (pair[0] - 1) // 15 == group_index
    ]
    if len(selected) != 8:
        raise ArithmeticError(
            f"Group {group_index} has {len(selected)} reflection orbits; expected 8."
        )
    rows = [
        run_pair(
            pair_index, pair, case_runner, solver, system,
            max_step_N, max_step_tau, output_dir,
        )
        for pair_index, pair in selected
    ]
    print(
        f"reflection group {group_index}: audited {len(rows)} orbits; "
        f"max={max(row['reflection_max_residual'] for row in rows):.3e}",
        flush=True,
    )
    return rows


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--group-index", type=int, required=True)
    parser.add_argument("--max-step", type=float, default=DEFAULT_MAX_STEP_N)
    parser.add_argument("--cosmic-max-step", type=float, default=DEFAULT_MAX_STEP_TAU)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "research/data")
    args = parser.parse_args()
    run_group(
        args.group_index, args.max_step, args.cosmic_max_step, args.output_dir
    )


if __name__ == "__main__":
    main()
