"""Run exactly one deterministic nonlinear radion/Wilson-line case."""
from __future__ import annotations

import argparse
import csv
import importlib.util
import math
import sys
from pathlib import Path
from typing import Any

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SOLVER_PATH = ROOT / "research/issue11_source_free_nonlinear_turnaround_2026-12-16.py"
DATA_DIR = ROOT / "research/data"
PRIMARY_COUNT = 180
LINEAR_COUNT = 12
DEFAULT_MAX_STEP_N = 5.0e-3
DEFAULT_MAX_STEP_TAU = 1.0e3


def load_solver():
    spec = importlib.util.spec_from_file_location("issue11_nonlinear_solver", SOLVER_PATH)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load nonlinear solver from {SOLVER_PATH}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def load_system(solver):
    source_free = solver.load_module("issue11_source_free", solver.SOURCE_FREE_PATH)
    frw = source_free.load_reference_module()
    system = solver.SourceFreeSystem(frw, source_free)
    x_h4 = float(frw.find_h4_threshold())
    _x_zero, x_lower, x_upper = frw.find_window(solver.R, x_h4)
    system.x_initial = x_lower * solver.X_INITIAL_FACTOR
    if not (x_lower < system.x_initial < x_upper):
        raise ArithmeticError("Initial radion value is outside the selected H4 window.")
    return system, source_free, frw


def primary_parameters(solver, case_id: int):
    if not 1 <= case_id <= PRIMARY_COUNT:
        raise ValueError(f"Primary case ID must be in [1, {PRIMARY_COUNT}].")
    group_index, local = divmod(case_id - 1, 60)
    x_index, local = divmod(local, 15)
    z_index, phase_index = divmod(local, 5)
    return (
        float(solver.G4_VALUES[group_index]),
        float(solver.X_VALUES[x_index]),
        float(solver.Z_VALUES[z_index]),
        float(solver.PHASE_OFFSETS[phase_index]),
    )


def linear_parameters(solver, case_id: int):
    if not PRIMARY_COUNT < case_id <= PRIMARY_COUNT + LINEAR_COUNT:
        raise ValueError("Linear-validation case ID must be in [181, 192].")
    linear_index = case_id - PRIMARY_COUNT - 1
    group_index, x_index = divmod(linear_index, len(solver.X_VALUES))
    return float(solver.G4_VALUES[group_index]), float(solver.X_VALUES[x_index])


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ArithmeticError(f"Refusing to write empty CSV: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    fieldnames = list(dict.fromkeys(key for row in rows for key in row))
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def refine_case(solver, system, case_id: int, parameters,
                max_step_N: float, max_step_tau: float):
    g4, X0, Z0, delta0 = parameters
    base_summary, base_profile, base_bundle = system.integrate(
        X0, Z0, delta0, g4, case_id,
        max_step=max_step_N, cosmic_max_step=max_step_tau,
    )
    half_summary, half_profile, half_bundle = system.integrate(
        X0, Z0, delta0, g4, case_id,
        max_step=max_step_N / 2.0, cosmic_max_step=max_step_tau / 2.0,
    )

    # Case 176 reaches the rapidly rotating contracting regime. Comparing
    # samples at the same absolute cosmic time amplifies a tiny time-map shift
    # into a spurious phase error. Compare a second-order refinement at matched
    # e-fold coordinates and at the invariant H=0 and H=-0.1 event surfaces.
    if case_id == 176:
        comparison_left = half_bundle
        _quarter_summary, _quarter_profile, comparison_right = system.integrate(
            X0, Z0, delta0, g4, case_id,
            max_step=max_step_N / 4.0, cosmic_max_step=max_step_tau / 4.0,
        )
        comparison_left_step = max_step_N / 2.0
        comparison_right_step = max_step_N / 4.0
        comparison_left_tau_step = max_step_tau / 2.0
        comparison_right_tau_step = max_step_tau / 4.0
    else:
        comparison_left = base_bundle
        comparison_right = half_bundle
        comparison_left_step = max_step_N
        comparison_right_step = max_step_N / 2.0
        comparison_left_tau_step = max_step_tau
        comparison_right_tau_step = max_step_tau / 2.0

    left_result = comparison_left["result"]
    right_result = comparison_right["result"]
    left_efold = comparison_left["efold_result"]
    right_efold = comparison_right["efold_result"]

    N_common = min(float(left_efold.t[-1]), float(right_efold.t[-1]))
    comparison_N = np.linspace(0.0, N_common, 201)
    left_prefix = np.asarray(left_efold.sol(comparison_N), dtype=float)
    right_prefix = np.asarray(right_efold.sol(comparison_N), dtype=float)
    prefix_scale = np.maximum(1.0, np.max(np.abs(left_prefix), axis=1))
    prefix_state_error = float(np.max(
        np.abs(left_prefix - right_prefix) / prefix_scale[:, None]
    ))
    prefix_phase_error = float(np.max(np.abs(left_prefix[1] - right_prefix[1])))

    state_errors = [prefix_state_error]
    phase_errors = [prefix_phase_error]
    event_errors = {}
    for event_index, event_name in ((0, "potential"), (1, "hubble")):
        left_events = left_result.t_events[event_index]
        right_events = right_result.t_events[event_index]
        if len(left_events) != len(right_events):
            raise ArithmeticError(
                f"Step refinement changed {event_name}=0 event count for case "
                f"{case_id}: {len(left_events)} vs {len(right_events)}"
            )
        event_errors[event_name] = (
            abs(float(left_events[0])-float(right_events[0]))
            / max(1.0, abs(float(left_events[0])))
            if len(left_events) else float("nan")
        )

    left_cosmic = comparison_left["cosmic_result"]
    right_cosmic = comparison_right["cosmic_result"]
    if (left_cosmic is None) != (right_cosmic is None):
        raise ArithmeticError(f"Step refinement changed chart-switch status for case {case_id}.")
    if left_cosmic is not None:
        for cosmic_event_index, event_name in ((1, "H=0"), (6, "H=-0.1")):
            left_events = left_cosmic.t_events[cosmic_event_index]
            right_events = right_cosmic.t_events[cosmic_event_index]
            if len(left_events) != len(right_events):
                raise ArithmeticError(
                    f"Step refinement changed {event_name} event count for case "
                    f"{case_id}: {len(left_events)} vs {len(right_events)}"
                )
            if len(left_events):
                left_state = np.asarray(left_cosmic.y_events[cosmic_event_index][0], dtype=float)
                right_state = np.asarray(right_cosmic.y_events[cosmic_event_index][0], dtype=float)
                scale = np.maximum(1.0, np.abs(left_state))
                state_errors.append(float(np.max(np.abs(left_state-right_state)/scale)))
                phase_errors.append(abs(float(left_state[1]-right_state[1])))
                if event_name == "H=0":
                    event_errors["hubble"] = (
                        abs(float(left_events[0])-float(right_events[0]))
                        / max(1.0, abs(float(left_events[0])))
                    )

    state_error = max(state_errors)
    phase_error = max(phase_errors)
    finite_event_errors = [v for v in event_errors.values() if math.isfinite(v)]
    max_event_error = max(finite_event_errors, default=0.0)
    if (
        state_error > solver.STEP_REFINEMENT_TOLERANCE
        or phase_error > solver.STEP_REFINEMENT_PHASE_TOLERANCE
        or max_event_error > solver.STEP_REFINEMENT_TOLERANCE
    ):
        raise ArithmeticError(
            f"Step-refinement convergence failed for case {case_id}: "
            f"state={state_error:.3e}, phase={phase_error:.3e}, "
            f"event_time={max_event_error:.3e}"
        )

    refinement_row = {
        "case_index": "STEP_REFINEMENT_1" if case_id == 23 else "STEP_REFINEMENT_2",
        "g4_prime": g4,
        "X_initial": X0,
        "Z_initial": Z0,
        "phase_offset_initial": delta0,
        "baseline_max_step_N": comparison_left_step,
        "refined_max_step_N": comparison_right_step,
        "baseline_max_step_tau": comparison_left_tau_step,
        "refined_max_step_tau": comparison_right_tau_step,
        "maximum_state_relative_error": state_error,
        "maximum_phase_absolute_error": phase_error,
        "first_potential_zero_time_relative_error": event_errors["potential"],
        "first_hubble_zero_time_relative_error": event_errors["hubble"],
    }
    print(
        f"step refinement case {case_id}: state={state_error:.3e}, "
        f"phase={phase_error:.3e}, event_time={max_event_error:.3e}",
        flush=True,
    )
    return base_summary, base_profile, refinement_row

def run_one_case(case_id: int, max_step_N: float, max_step_tau: float,
                 output_dir: Path) -> None:
    if not (math.isfinite(max_step_N) and max_step_N > 0.0):
        raise ValueError(f"max_step_N must be finite and positive, got {max_step_N}")
    if not (math.isfinite(max_step_tau) and max_step_tau > 0.0):
        raise ValueError(f"max_step_tau must be finite and positive, got {max_step_tau}")
    solver = load_solver()
    system, _source_free, _frw = load_system(solver)
    # The small-amplitude entropy mode uses e-fold time before the chart switch.
    solver.MAX_STEP = max_step_N
    solver.COSMIC_MAX_STEP = max_step_tau
    summaries: list[dict[str, Any]] = []
    profiles: list[dict[str, Any]] = []

    if case_id <= PRIMARY_COUNT:
        params = primary_parameters(solver, case_id)
        g4, X0, Z0, delta0 = params
        summary, profile, refinement_row = None, None, None
        if case_id in (23, 176):
            summary, profile, refinement_row = refine_case(
                solver, system, case_id, params, max_step_N, max_step_tau
            )
        else:
            summary, profile, _bundle = system.integrate(
                X0, Z0, delta0, g4, case_id,
                max_step=max_step_N, cosmic_max_step=max_step_tau,
            )
        summaries.append(summary)
        profiles.extend(profile)
        if refinement_row is not None:
            summaries.append(refinement_row)
        role = "primary"
    else:
        g4, X0 = linear_parameters(solver, case_id)
        z0 = 0.0
        delta0 = 0.0
        gi = solver.G4_VALUES.index(g4)
        xi = solver.X_VALUES.index(X0)
        zi = solver.Z_VALUES.index(z0)
        di = solver.PHASE_OFFSETS.index(delta0)
        background_case_id = (
            ((gi * len(solver.X_VALUES) + xi) * len(solver.Z_VALUES) + zi)
            * len(solver.PHASE_OFFSETS) + di + 1
        )
        _background_summary, _background_profile, background = system.integrate(
            X0, z0, delta0, g4, background_case_id,
            max_step=max_step_N, cosmic_max_step=max_step_tau,
        )
        small_summary, small_profile, small = system.integrate(
            X0, 0.0, solver.SMALL_PHASE_AMPLITUDE, g4,
            case_id, linear_validation=True,
            max_step=max_step_N, cosmic_max_step=max_step_tau,
        )
        tau_final = min(
            float(background["result"].t[-1]),
            float(small["result"].t[-1]),
        )
        sample_tau = np.linspace(0.0, tau_final, solver.PROFILE_POINTS)
        linear_ratio = solver.linear_entropy_solution(system, background, sample_tau)
        nonlinear_state = small["result"].sol(sample_tau)
        nonlinear_ratio = (
            nonlinear_state[1] - math.pi
        ) / solver.SMALL_PHASE_AMPLITUDE
        difference = np.abs(nonlinear_ratio - linear_ratio)
        normalization = max(1.0, float(np.max(np.abs(linear_ratio))))
        error = float(np.max(difference)/normalization)
        if error > solver.LINEAR_VALIDATION_TOLERANCE:
            worst_index = int(np.argmax(difference))
            worst_tau = float(sample_tau[worst_index])
            background_state = np.asarray(background["result"].sol(worst_tau), dtype=float)
            small_state = np.asarray(small["result"].sol(worst_tau), dtype=float)
            diagnostics = (
                f"tau={worst_tau:.9g}, tau_final={tau_final:.9g}, "
                f"tau_switch_background={background['tau_switch']:.9g}, "
                f"tau_switch_small={small['tau_switch']:.9g}, "
                f"background_h={float(background_state[4]):.9g}, "
                f"small_h={float(small_state[4]):.9g}, "
                f"background_theta={float(background_state[1]):.12g}, "
                f"small_theta_ratio={float(nonlinear_ratio[worst_index]):.12g}, "
                f"linear_ratio={float(linear_ratio[worst_index]):.12g}, "
                f"pointwise_error={float(difference[worst_index]):.6e}, "
                f"background_cosmic_steps={background['summary']['cosmic_solver_steps']}, "
                f"small_cosmic_steps={small['summary']['cosmic_solver_steps']}"
            )
            selected = sorted(set((
                0, len(sample_tau)//4, len(sample_tau)//2,
                3*len(sample_tau)//4, len(sample_tau)-1, worst_index,
            )))
            samples = "; ".join(
                f"i={i}:tau={sample_tau[i]:.6g},linear={linear_ratio[i]:.6g},"
                f"nonlinear={nonlinear_ratio[i]:.6g}"
                for i in selected
            )
            raise ArithmeticError(
                f"Small-amplitude nonlinear/linear comparison failed for case "
                f"{case_id}: {error:.3e}; {diagnostics}; samples=[{samples}]"
            )
        summaries.append(small_summary)
        summaries.append({
            "case_index": float("nan"),
            "g4_prime": g4,
            "X_initial": X0,
            "Z_initial": 0.0,
            "phase_offset_initial": solver.SMALL_PHASE_AMPLITUDE,
            "termination": "linear_validation_only",
            "linear_validation_relative_error": error,
        })
        profiles.extend(small_profile)
        role = "linear-validation"

    summary_path = output_dir / f"summary_case_{case_id}.csv"
    profile_path = output_dir / f"profile_case_{case_id}.csv"
    write_csv(summary_path, summaries)
    write_csv(profile_path, profiles)
    print(
        f"case {case_id} ({role}) completed; summary_rows={len(summaries)}, "
        f"profile_rows={len(profiles)}",
        flush=True,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--case-id", type=int, required=True, choices=range(1, 193))
    parser.add_argument(
        "--max-step", type=float, default=DEFAULT_MAX_STEP_N,
        help="Maximum integration step in e-fold time N=ln(a).",
    )
    parser.add_argument(
        "--cosmic-max-step", type=float, default=DEFAULT_MAX_STEP_TAU,
        help="Maximum integration step in dimensionless cosmic time tau=H_ref*t.",
    )
    parser.add_argument("--output-dir", type=Path, default=DATA_DIR)
    args = parser.parse_args()
    run_one_case(args.case_id, args.max_step, args.cosmic_max_step, args.output_dir)


if __name__ == "__main__":
    main()
