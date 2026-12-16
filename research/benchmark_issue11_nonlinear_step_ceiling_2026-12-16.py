"""Convergence/runtime preflight on the previously slow nonlinear case 33."""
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
        raise ArithmeticError(f"Potential-kernel discrepancy exceeds 1e-12: {kernel_residual:.3e}")

    parameters = (float(solver.G4_VALUES[0]), 0.40, -0.02, 0.0)
    validation_limits = (
        solver.FRIEDMANN_TOLERANCE,
        solver.CONSTRAINT_DERIVATIVE_TOLERANCE,
        solver.ANGULAR_MOMENTUM_TOLERANCE,
    )
    results = []
    step_pairs = ((5.0e-3, 1.0e3), (2.5e-3, 5.0e2))
    for max_step_N, max_step_tau in step_pairs:
        print(
            f"case33 starting: max_step_N={max_step_N:g}, "
            f"max_step_tau={max_step_tau:g}",
            flush=True,
        )
        started = time.perf_counter()
        summary, profile, bundle = system.integrate(
            parameters[1], parameters[2], parameters[3], parameters[0],
            33, max_step=max_step_N, cosmic_max_step=max_step_tau,
        )
        elapsed = time.perf_counter() - started
        results.append((summary, profile, bundle, elapsed))
        print(
            f"case33 max_step_N={max_step_N:g}, max_step_tau={max_step_tau:g}: "
            f"elapsed={elapsed:.3f}s, steps={summary['solver_steps']}, "
            f"efold={summary['efold_solver_steps']}, "
            f"time_quadrature={summary['time_quadrature_steps']}, "
            f"cosmic={summary['cosmic_solver_steps']}, "
            f"tau={summary['tau_final_Href_t']:.9g}, "
            f"V0={summary['potential_zero_crossings']}, "
            f"H0={summary['hubble_zero_crossings']}, "
            f"termination={summary['termination']}, "
            f"Friedmann={summary['friedmann_max_relative_residual']:.3e}, "
            f"dC={summary['constraint_derivative_max_relative_residual']:.3e}, "
            f"J={summary['canonical_angular_momentum_torque_max_relative_residual']:.3e}",
            flush=True,
        )

    coarse_summary, coarse_profile, coarse_bundle, coarse_elapsed = results[0]
    fine_summary, _fine_profile, fine_bundle, fine_elapsed = results[1]
    coarse = coarse_bundle["result"]
    fine = fine_bundle["result"]
    for event_index, event_name in ((0, "potential"), (1, "Hubble")):
        if len(coarse.t_events[event_index]) != len(fine.t_events[event_index]):
            raise ArithmeticError(
                f"Case33 changed {event_name}=0 event count between coarse and fine integrations."
            )

    # Compare expansion at common N and the turnaround on the invariant H=0
    # surface. Fixed-tau phase comparisons are ill-conditioned in the late
    # free-rotor regime because tiny time-map shifts accumulate into phase.
    coarse_efold = coarse_bundle["efold_result"]
    fine_efold = fine_bundle["efold_result"]
    N_common = min(float(coarse_efold.t[-1]), float(fine_efold.t[-1]))
    N_sample = np.linspace(0.0, N_common, 401)
    coarse_prefix = np.asarray(coarse_efold.sol(N_sample), dtype=float)
    fine_prefix = np.asarray(fine_efold.sol(N_sample), dtype=float)
    prefix_scale = np.maximum(1.0, np.max(np.abs(coarse_prefix), axis=1))
    state_error = float(np.max(
        np.abs(coarse_prefix-fine_prefix) / prefix_scale[:, None]
    ))
    phase_error = float(np.max(np.abs(coarse_prefix[1]-fine_prefix[1])))

    coarse_h_events = coarse.t_events[1]
    fine_h_events = fine.t_events[1]
    if len(coarse_h_events) != len(fine_h_events):
        raise ArithmeticError("Case33 changed Hubble-zero event count between refinements.")
    if len(coarse_h_events):
        coarse_event_state = np.asarray(coarse.y_events[1][0], dtype=float)
        fine_event_state = np.asarray(fine.y_events[1][0], dtype=float)
        event_scale = np.maximum(1.0, np.abs(coarse_event_state))
        state_error = max(
            state_error,
            float(np.max(np.abs(coarse_event_state-fine_event_state)/event_scale)),
        )
        phase_error = max(
            phase_error,
            abs(float(coarse_event_state[1]-fine_event_state[1])),
        )
    else:
        tau_common = min(float(coarse.t[-1]), float(fine.t[-1]))
        sample_tau = np.linspace(0.0, tau_common, 401)
        coarse_states = coarse.sol(sample_tau)
        fine_states = fine.sol(sample_tau)
        state_scale = np.maximum(1.0, np.max(np.abs(coarse_states), axis=1))
        state_error = max(
            state_error,
            float(np.max(np.abs(coarse_states-fine_states)/state_scale[:, None])),
        )
        phase_error = max(
            phase_error,
            float(np.max(np.abs(coarse_states[1]-fine_states[1]))),
        )

    event_errors = []
    for event_index, event_name in ((0, "potential"), (1, "Hubble")):
        a, b = coarse.t_events[event_index], fine.t_events[event_index]
        if len(a):
            err = abs(float(a[0]) - float(b[0])) / max(1.0, abs(float(a[0])))
            event_errors.append(err)
            print(f"case33 first {event_name}=0 relative error: {err:.3e}")
    event_error = max(event_errors, default=0.0)
    print(
        f"case33 hybrid refinement: state={state_error:.3e}, "
        f"phase={phase_error:.3e}, event_time={event_error:.3e}",
        flush=True,
    )

    checks = (
        ("Friedmann coarse", coarse_summary["friedmann_max_relative_residual"], solver.FRIEDMANN_TOLERANCE),
        ("constraint derivative coarse", coarse_summary["constraint_derivative_max_relative_residual"], solver.CONSTRAINT_DERIVATIVE_TOLERANCE),
        ("angular momentum coarse", coarse_summary["canonical_angular_momentum_torque_max_relative_residual"], solver.ANGULAR_MOMENTUM_TOLERANCE),
        ("Friedmann fine", fine_summary["friedmann_max_relative_residual"], solver.FRIEDMANN_TOLERANCE),
        ("constraint derivative fine", fine_summary["constraint_derivative_max_relative_residual"], solver.CONSTRAINT_DERIVATIVE_TOLERANCE),
        ("angular momentum fine", fine_summary["canonical_angular_momentum_torque_max_relative_residual"], solver.ANGULAR_MOMENTUM_TOLERANCE),
    )
    failures = [
        f"{name}={value:.3e} > {tol:.3e}"
        for name, value, tol in checks if value > tol
    ]
    if state_error > solver.STEP_REFINEMENT_TOLERANCE:
        failures.append(f"state error={state_error:.3e} > {solver.STEP_REFINEMENT_TOLERANCE:.3e}")
    if phase_error > solver.STEP_REFINEMENT_PHASE_TOLERANCE:
        failures.append(f"phase error={phase_error:.3e} > {solver.STEP_REFINEMENT_PHASE_TOLERANCE:.3e}")
    if event_error > solver.STEP_REFINEMENT_TOLERANCE:
        failures.append(f"event-time error={event_error:.3e} > {solver.STEP_REFINEMENT_TOLERANCE:.3e}")
    if failures:
        raise ArithmeticError("Case33 hybrid preflight failed: " + "; ".join(failures))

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
        print(f"saved validated case33 output: {path}", flush=True)

    print(
        f"preflight passed: coarse={coarse_elapsed:.3f}s, fine={fine_elapsed:.3f}s, "
        f"fine/coarse runtime ratio={fine_elapsed / max(coarse_elapsed, 1e-12):.3f}, "
        f"kernel residual={kernel_residual:.3e}",
        flush=True,
    )


if __name__ == "__main__":
    main()
