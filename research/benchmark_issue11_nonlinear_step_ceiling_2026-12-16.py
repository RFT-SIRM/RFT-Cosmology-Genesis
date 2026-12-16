"""Convergence and runtime preflight on the previously slow nonlinear case 33."""
from __future__ import annotations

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

    # This was case 33 in the old 30-trajectory shard. It produced two
    # completed trajectories and then occupied the shard until its timeout.
    params = (float(solver.G4_VALUES[0]), 0.40, -0.02, 0.0)
    results = []
    for max_step in (1.25, 0.625):
        started = time.perf_counter()
        summary, _profile, bundle = system.integrate(
            params[1], params[2], params[3], params[0], 33, max_step=max_step
        )
        elapsed = time.perf_counter() - started
        results.append((summary, bundle, elapsed))
        print(
            f"case33 max_step={max_step:g}: elapsed={elapsed:.3f}s, "
            f"steps={summary['solver_steps']}, "
            f"tau={summary['tau_final_Href_t']:.9g}, "
            f"V0={summary['potential_zero_crossings']}, "
            f"H0={summary['hubble_zero_crossings']}, "
            f"termination={summary['termination']}",
            flush=True,
        )

    coarse_summary, coarse_bundle, _ = results[0]
    fine_summary, fine_bundle, _ = results[1]
    coarse = coarse_bundle["result"]
    fine = fine_bundle["result"]
    for event_index, name in ((0, "potential"), (1, "Hubble")):
        if len(coarse.t_events[event_index]) != len(fine.t_events[event_index]):
            raise ArithmeticError(f"Case 33 changed the {name}=0 event count.")

    tau_common = min(float(coarse.t[-1]), float(fine.t[-1]))
    sample_tau = np.linspace(0.0, tau_common, 401)
    coarse_states = coarse.sol(sample_tau)
    fine_states = fine.sol(sample_tau)
    scale = np.maximum(1.0, np.max(np.abs(coarse_states), axis=1))
    state_error = float(np.max(np.abs(coarse_states - fine_states) / scale[:, None]))
    phase_error = float(np.max(np.abs(coarse_states[1] - fine_states[1])))
    event_errors = []
    for event_index, name in ((0, "potential"), (1, "Hubble")):
        a = coarse.t_events[event_index]
        b = fine.t_events[event_index]
        if len(a):
            error = abs(float(a[0]) - float(b[0])) / max(1.0, abs(float(a[0])))
            event_errors.append(error)
            print(f"case33 first {name}=0 relative error: {error:.3e}")
    event_error = max(event_errors, default=0.0)
    print(
        f"case33 convergence: state={state_error:.3e}, "
        f"phase={phase_error:.3e}, event_time={event_error:.3e}",
        flush=True,
    )
    if (
        state_error > solver.STEP_REFINEMENT_TOLERANCE
        or phase_error > solver.STEP_REFINEMENT_PHASE_TOLERANCE
        or event_error > solver.STEP_REFINEMENT_TOLERANCE
    ):
        raise ArithmeticError(
            "Expanded max_step failed the existing convergence thresholds: "
            f"state={state_error:.3e}, phase={phase_error:.3e}, "
            f"event_time={event_error:.3e}"
        )
    ratio = results[0][2] / max(results[1][2], 1e-12)
    print(
        f"preflight passed; elapsed ratio (1.25/0.625)={ratio:.3f}; "
        f"potential-kernel residual={kernel_residual:.3e}",
        flush=True,
    )


if __name__ == "__main__":
    main()
