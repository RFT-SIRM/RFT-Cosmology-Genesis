"""The equations of motion commute with the reflection theta -> 2*pi - theta.

This is the exact statement behind the reflected-pair audits. It is checked
pointwise on the right-hand side, so it does not depend on integration length.
"""
import importlib.util
import math
import sys
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]


def _load(name, relative):
    spec = importlib.util.spec_from_file_location(name, ROOT / relative)
    module = importlib.util.module_from_spec(spec)
    sys.modules[name] = module
    spec.loader.exec_module(module)
    return module


def test_cosmic_time_rhs_is_reflection_equivariant():
    runner = _load("issue11_case_runner_eq", "research/run_issue11_source_free_nonlinear_case_2026-12-16.py")
    solver = runner.load_solver()
    system, _source_free, _frw = runner.load_system(solver)
    # state: u, theta, q, p, h, N, integrated torque
    sign = np.array([1.0, -1.0, 1.0, -1.0, 1.0, 1.0, -1.0])
    shift = np.array([0.0, 2.0 * math.pi, 0.0, 0.0, 0.0, 0.0, 0.0])
    rng = np.random.default_rng(1)
    for k in range(600):
        g4 = solver.G4_VALUES[k % len(solver.G4_VALUES)]
        state = np.array([
            math.log(system.x_initial * rng.uniform(0.6, 50.0)),
            math.pi + rng.uniform(-30.0, 30.0),
            rng.uniform(-1.0, 1.0),
            rng.uniform(-0.05, 0.05),
            rng.uniform(-0.1, 1.0),
            rng.uniform(-1.0, 3.0),
            0.0,
        ])
        h_ref = system.initial_state(0.1, 0.0, 0.0, g4)[1]
        left = np.array(system.rhs(0.0, sign * state + shift, g4, h_ref))
        right = sign * np.array(system.rhs(0.0, state, g4, h_ref))
        defect = np.abs(left - right) / np.maximum(1.0, np.abs(right))
        assert float(defect.max()) < 1e-11
