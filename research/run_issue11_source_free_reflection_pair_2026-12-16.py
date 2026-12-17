"""Audit reflection symmetry by jointly integrating each reflected pair."""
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
COMPARISON_POINTS = 401
GROUP_COUNT = 12
REFLECTION_RTOL = 5.0e-11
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
    group_index, local = divmod(case_id - 1, 60)
    x_index, local = divmod(local, 15)
    z_index, phase_index = divmod(local, 5)
    return (
        ((group_index * 4 + x_index) * 3 + (2 - z_index)) * 5
        + (4 - phase_index) + 1
    )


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
    """Residuals on physical states; the integrated torque is auxiliary."""
    return {
        "u": float(np.max(np.abs(left[0] - right[0]))),
        "theta_sum": float(np.max(np.abs(
            left[1] + right[1] - 2.0 * math.pi
        ))),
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
        raise ArithmeticError(
            f"Invalid reflected-pair mapping: {left_id} -> {right_id}."
        )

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

    # Integrate both reflected initial states in one 14-dimensional solve.
    # The adaptive controller therefore selects one common time grid; tiny
    # independent step-history differences cannot accumulate into phase drift.
    y0 = np.concatenate((left_initial, right_initial))

    def paired_rhs(tau: float, state: np.ndarray) -> np.ndarray:
        left_state = state[:7]
        right_state = state[7:]
        left_rhs = system.rhs(tau, left_state, g4, H_ref)
        right_rhs = system.rhs(tau, right_state, g4, H_ref)
        return np.concatenate((left_rhs, right_rhs))

    def hubble_zero(_tau: float, state: np.ndarray) -> float:
        return float(state[4])

    def contraction_cutoff(_tau: float, state: np.ndarray) -> float:
        return float(state[4] - solver.NEGATIVE_HUBBLE_LIMIT)

    hubble_zero.direction = -1
    hubble_zero.terminal = False
    contraction_cutoff.direction = -1
    contraction_cutoff.terminal = True

    atol_one = np.array(
        [2.0e-11, 2.0e-11, 2.0e-14, 2.0e-14, 2.0e-14, 2.0e-11, 2.0e-12],
        dtype=float,
    )
    solution = solve_ivp(
        paired_rhs,
        (0.0, float(solver.TAU_MAX)),
        y0,
        method="DOP853",
        rtol=REFLECTION_RTOL,
        atol=np.concatenate((atol_one, atol_one)),
        max_step=max_step_tau,
        dense_output=True,
        events=(hubble_zero, contraction_cutoff),
    )
    if not solution.success or solution.sol is None:
        raise RuntimeError(
            f"Joint reflected integration failed for {left_id}/{right_id}: "
            f"{solution.message}"
        )
    if len(solution.t_events[1]) != 1:
        raise ArithmeticError(
            f"Joint reflected integration did not reach H={solver.NEGATIVE_HUBBLE_LIMIT} "
            f"for {left_id}/{right_id}; event count={len(solution.t_events[1])}."
        )

    tau_end = float(solution.t_events[1][0])
    sample_tau = np.linspace(0.0, tau_end, COMPARISON_POINTS)
    sampled = np.asarray(solution.sol(sample_tau), dtype=float)
    if sampled.shape != (14, COMPARISON_POINTS) or not np.all(np.isfinite(sampled)):
        raise ArithmeticError(
            f"Malformed joint dense output for reflected pair {left_id}/{right_id}."
        )
    left_states = sampled[:7]
    right_states = sampled[7:]
    residuals = physical_reflection_residuals(left_states, right_states)

    friedmann_left = 0.0
    friedmann_right = 0.0
    for column in range(COMPARISON_POINTS):
        for state, is_left in (
            (left_states[:, column], True),
            (right_states[:, column], False),
        ):
            constraint = system.constraint(state, g4, H_ref)
            u, theta, q, p, h, _N, _torque = map(float, state)
            x = math.exp(u)
            V = system.potential(x, theta)["V"]
            v = V / (3.0 * system.M4**2 * H_ref**2)
            scale = max(h*h, q*q, p*p, abs(v), 1e-30)
            relative = abs(constraint) / scale
            if is_left:
                friedmann_left = max(friedmann_left, relative)
            else:
                friedmann_right = max(friedmann_right, relative)

    event_residuals: dict[str, float] = {}
    h0_times = solution.t_events[0]
    h0_states = solution.y_events[0]
    if len(h0_times):
        h0 = h0_states[0]
        event_residuals.update({
            f"H0_{key}": value
            for key, value in physical_reflection_residuals(
                h0[:7].reshape(7, 1), h0[7:].reshape(7, 1)
            ).items()
        })
    cutoff_state = np.asarray(solution.y_events[1][0], dtype=float)
    event_residuals.update({
        f"Hminus01_{key}": value
        for key, value in physical_reflection_residuals(
            cutoff_state[:7].reshape(7, 1), cutoff_state[7:].reshape(7, 1)
        ).items()
    })

    all_residuals = {**residuals, **event_residuals}
    maximum_residual = max(all_residuals.values())
    worst_component = max(all_residuals, key=all_residuals.get)
    phase_series = np.abs(left_states[1] + right_states[1] - 2.0 * math.pi)
    phase_index = int(np.argmax(phase_series))

    row: dict[str, Any] = {
        "pair_index": pair_index,
        "case_id_left": left_id,
        "case_id_right": right_id,
        "g4_prime": g4,
        "X_initial": X0,
        "Z_initial_left": Z0,
        "phase_offset_initial_left": delta0,
        "common_tau_end": tau_end,
        "comparison_points": COMPARISON_POINTS,
        "joint_solver_steps": len(solution.t),
        "phase_max_residual": float(phase_series[phase_index]),
        "phase_max_tau": float(sample_tau[phase_index]),
        "H0_event_count": len(h0_times),
        "H0_time": float(h0_times[0]) if len(h0_times) else float("nan"),
        "Hminus01_time": tau_end,
        "initial_H_ref_relative_difference": href_relative,
        "Friedmann_left_max_relative_residual": friedmann_left,
        "Friedmann_right_max_relative_residual": friedmann_right,
        **{f"reflection_{key}_residual": value for key, value in all_residuals.items()},
        "reflection_max_residual": maximum_residual,
        "reflection_worst_component": worst_component,
        "reflection_tolerance": REFLECTION_TOLERANCE,
    }
    write_csv(output_dir / f"reflection_pair_{pair_index}.csv", row)

    print(
        f"reflection {pair_index}: {left_id}/{right_id}; "
        f"max={maximum_residual:.3e} ({worst_component}); "
        f"phase_max={phase_series[phase_index]:.3e}@tau={sample_tau[phase_index]:.6g}; "
        f"steps={len(solution.t)}; Friedmann=({friedmann_left:.3e},{friedmann_right:.3e})",
        flush=True,
    )
    if (
        not math.isfinite(maximum_residual)
        or maximum_residual > REFLECTION_TOLERANCE
        or max(friedmann_left, friedmann_right) > solver.FRIEDMANN_TOLERANCE
    ):
        raise ArithmeticError(
            f"Joint reflected integration failed for {left_id}/{right_id}: "
            f"max={maximum_residual:.3e} in {worst_component}; "
            f"phase={phase_series[phase_index]:.3e}; "
            f"Friedmann=({friedmann_left:.3e},{friedmann_right:.3e}); "
            f"limit={REFLECTION_TOLERANCE:.3e}"
        )
    return row


def run_group(
    group_index: int,
    max_step_tau: float,
    output_dir: Path,
) -> list[dict[str, Any]]:
    if not 0 <= group_index < GROUP_COUNT:
        raise ValueError(f"group-index must be in [0, {GROUP_COUNT - 1}].")
    if not math.isfinite(max_step_tau) or max_step_tau <= 0.0:
        raise ValueError("cosmic-max-step must be finite and positive.")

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
            pair_index, pair, case_runner, solver, system, max_step_tau, output_dir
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
    parser.add_argument("--cosmic-max-step", type=float, default=DEFAULT_MAX_STEP_TAU)
    parser.add_argument("--output-dir", type=Path, default=ROOT / "research/data")
    args = parser.parse_args()
    run_group(args.group_index, args.cosmic_max_step, args.output_dir)


if __name__ == "__main__":
    main()
