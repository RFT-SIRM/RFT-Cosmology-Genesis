"""Convergence and runtime preflight on the previously slow nonlinear case 33."""
from __future__ import annotations

import csv
import importlib.util
import math
import sys
import time
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
SOLVER_PATH = ROOT / "research/issue11_source_free_nonlinear_turnaround_2026-12-16.py"


def load_solver():
    spec = importlib.util.spec_from_file_location("issue11_nonlinear_solver", SOLVER_PATH)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load nonlinear solver from {SOLVER_PATH}")
    module = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = module
    spec.loader.exec_module(module)
    return module


def main() -> None:
    solver = load_solver()
    source_free = solver.load_module("issue11_source_free", solver.SOURCE_FREE_PATH)
    frw = source_free.load_reference_module()
    system = solver.SourceFreeSystem(frw, source_free)
    x_h4 = float(frw.find_h4_threshold())
    _x_zero, x_lower, x_upper = frw.find_window(solver.R, x_h4)
    system.x_initial = x_lower * solver.X_INITIAL_FACTOR
    if not x_lower < system.x_initial < x_upper:
        raise ArithmeticError("Initial radion value is outside the selected H4 window.")

    kernel_residual = solver.potential_kernel_consistency_audit(
        frw, source_free, solver.X_FLOOR_FACTOR * system.x_initial, solver.X_CEILING
    )
    if kernel_residual > 1e-12:
        raise ArithmeticError(
            f"Potential-kernel discrepancy exceeds 1e-12: {kernel_residual:.3e}"
        )

    # Case 33 was the trajectory that kept a 30-case shard running until its
    # timeout. Compare the proposed 0.05 ceiling directly against the existing
    # 0.025 ceiling, without allowing constraint assertions to hide the fine run.
    parameters = (float(solver.G4_VALUES[0]), 0.40, -0.02, 0.0)
    validation_limits = (
        solver.FRIEDMANN_TOLERANCE,
        solver.CONSTRAINT_DERIVATIVE_TOLERANCE,
        solver.ANGULAR_MOMENTUM_TOLERANCE,
    )
    solver.FRIEDMANN_TOLERANCE = math.inf
    solver.CONSTRAINT_DERIVATIVE_TOLERANCE = math.inf
    solver.ANGULAR_MOMENTUM_TOLERANCE = math.inf

    results = []
    try:
        for max_step in (5.0e-2, 2.5e-2):
            started = time.perf_counter()
            summary, profile, bundle = system.integrate(
                parameters[1], parameters[2], parameters[3], parameters[0],
                33, max_step=max_step,
            )
            elapsed = time.perf_counter() - started
            results.append((summary, profile, bundle, elapsed))
            print(
                f"case 33 max_step={max_step:g}: elapsed={elapsed:.3f}s, "
                f"solver_steps={summary['solver_steps']}, "
                f"tau={summary['tau_final_Href_t']:.9g}, "
                f"V0={summary['potential_zero_crossings']}, "
                f"H0={summary['hubble_zero_crossings']}, "
                f"termination={summary['termination']}, "
                f"Friedmann={summary['friedmann_max_relative_residual']:.3e}, "
                f"dC={summary['constraint_derivative_max_relative_residual']:.3e}, "
                f"J={summary['canonical_angular_momentum_torque_max_relative_residual']:.3e}",
                flush=True,
            )
    finally:
        (
            solver.FRIEDMANN_TOLERANCE,
            solver.CONSTRAINT_DERIVATIVE_TOLERANCE,
            solver.ANGULAR_MOMENTUM_TOLERANCE,
        ) = validation_limits

    coarse_summary, coarse_profile, coarse_bundle, coarse_elapsed = results[0]
    fine_summary, _fine_profile, fine_bundle, fine_elapsed = results[1]
    coarse = coarse_bundle["result"]
    fine = fine_bundle["result"]
    for event_index, event_name in ((0, "potential"), (1, "Hubble")):
        if len(coarse.t_events[event_index]) != len(fine.t_events[event_index]):
            raise ArithmeticError(
                f"Case 33 changed the {event_name}=0 event count between 0.05 and 0.025."
            )

    tau_common = min(float(coarse.t[-1]), float(fine.t[-1]))
    sample_tau = np.linspace(0.0, tau_common, 401)
    coarse_states = coarse.sol(sample_tau)
    fine_states = fine.sol(sample_tau)
    state_scale = np.maximum(1.0, np.max(np.abs(coarse_states), axis=1))
    state_error = float(np.max(
        np.abs(coarse_states - fine_states) / state_scale[:, None]
    ))
    phase_error = float(np.max(np.abs(coarse_states[1] - fine_states[1])))

    event_errors = []
    for event_index, event_name in ((0, "potential"), (1, "Hubble")):
        coarse_events = coarse.t_events[event_index]
        fine_events = fine.t_events[event_index]
        if len(coarse_events):
            error = abs(float(coarse_events[0]) - float(fine_events[0])) / max(
                1.0, abs(float(coarse_events[0]))
            )
            event_errors.append(error)
            print(f"case 33 first {event_name}=0 relative error: {error:.3e}")
    event_error = max(event_errors, default=0.0)

    print(
        f"case 33 refinement 0.05 vs 0.025: state={state_error:.3e}, "
        f"phase={phase_error:.3e}, event_time={event_error:.3e}",
        flush=True,
    )

    # The production ceiling 0.05 is accepted only if both integrations meet
    # the existing invariant tolerances and their trajectories agree at the
    # existing step-refinement tolerances.
    invariant_checks = (
        ("Friedmann", coarse_summary["friedmann_max_relative_residual"],
         solver.FRIEDMANN_TOLERANCE),
        ("constraint derivative", coarse_summary["constraint_derivative_max_relative_residual"],
         solver.CONSTRAINT_DERIVATIVE_TOLERANCE),
        ("angular momentum/torque", coarse_summary["canonical_angular_momentum_torque_max_relative_residual"],
         solver.ANGULAR_MOMENTUM_TOLERANCE),
        ("fine Friedmann", fine_summary["friedmann_max_relative_residual"],
         solver.FRIEDMANN_TOLERANCE),
        ("fine constraint derivative", fine_summary["constraint_derivative_max_relative_residual"],
         solver.CONSTRAINT_DERIVATIVE_TOLERANCE),
        ("fine angular momentum/torque", fine_summary["canonical_angular_momentum_torque_max_relative_residual"],
         solver.ANGULAR_MOMENTUM_TOLERANCE),
    )
    failures = [
        f"{name}={value:.3e} > {limit:.3e}"
        for name, value, limit in invariant_checks
        if value > limit
    ]
    if state_error > solver.STEP_REFINEMENT_TOLERANCE:
        failures.append(
            f"state error={state_error:.3e} > {solver.STEP_REFINEMENT_TOLERANCE:.3e}"
        )
    if phase_error > solver.STEP_REFINEMENT_PHASE_TOLERANCE:
        failures.append(
            f"phase error={phase_error:.3e} > {solver.STEP_REFINEMENT_PHASE_TOLERANCE:.3e}"
        )
    if event_error > solver.STEP_REFINEMENT_TOLERANCE:
        failures.append(
            f"event-time error={event_error:.3e} > {solver.STEP_REFINEMENT_TOLERANCE:.3e}"
        )
    if failures:
        raise ArithmeticError("Case 33 max_step=0.05 preflight failed: " + "; ".join(failures))

    output_dir = ROOT / "research/data"
    output_dir.mkdir(parents=True, exist_ok=True)
    for path, rows in (
        (output_dir / "summary_case_33.csv", [coarse_summary]),
        (output_dir / "profile_case_33.csv", coarse_profile),
    ):
        fieldnames = list(dict.fromkeys(key for row in rows for key in row))
        with path.open("w", encoding="utf-8", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=fieldnames, lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        print(f"saved preflight output: {path}", flush=True)

    print(
        f"preflight passed: 0.05 elapsed={coarse_elapsed:.3f}s, "
        f"0.025 elapsed={fine_elapsed:.3f}s, "
        f"speed ratio={fine_elapsed / max(coarse_elapsed, 1e-12):.3f}, "
        f"kernel residual={kernel_residual:.3e}",
        flush=True,
    )


if __name__ == "__main__":
    main()
