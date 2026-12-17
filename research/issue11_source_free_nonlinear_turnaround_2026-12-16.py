"""Nonlinear source-free radion/Wilson-line evolution through V=0 and H=0.

The system evolves only the two canonical scalar zero modes; no radiation
fluid or external source is present. On the expanding branch, the e-fold
chart reconstructs H algebraically from the scalar Friedmann constraint.
Before kinetic and negative-potential terms nearly cancel, the integrator
switches to signed cosmic time, where H is evolved continuously through
zero without dividing by H or V.
"""
from __future__ import annotations

import argparse
import csv
import importlib.util
import math
from functools import lru_cache
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from scipy.optimize import brentq
from types import SimpleNamespace

ROOT = Path(__file__).resolve().parents[1]
SOURCE_FREE_PATH = ROOT / "research/issue11_source_free_radion_wilson_frw_2026-12-16.py"
FRW_PATH = ROOT / "research/radion_frw_h4_tracker_integration_2026-12-12.py"
SUMMARY_OUT = ROOT / "research/data/issue11_source_free_nonlinear_turnaround_summary_2026-12-16.csv"
PROFILE_OUT = ROOT / "research/data/issue11_source_free_nonlinear_turnaround_profile_2026-12-16.csv"

R = 0.005
X_INITIAL_FACTOR = 1.02
G4_VALUES = (1.0e-8, math.sqrt(1.0e-15), 1.0e-7)
X_VALUES = (-0.20, 0.10, 0.40, 0.70)
Z_VALUES = (-0.02, 0.0, 0.02)
PHASE_OFFSETS = (-1.0, -0.3, 0.0, 0.3, 1.0)

# The integration is stopped only at explicit, documented field/time limits
# or after two e-folds of contraction. V=0 and H=0 are recorded, not terminal.
X_FLOOR_FACTOR = 0.5
X_CEILING = 1.0e8
EXPANSION_EFOLDS_LIMIT = 8.0
CONTRACTION_EFOLDS_LIMIT = 2.0
NEGATIVE_HUBBLE_LIMIT = -0.1
TAU_MAX = 1.0e7

RTOL = 2.0e-9
ATOL = 2.0e-11
MAX_STEP = 5.0e-3  # e-fold step; independently refined to 2.5e-3
COSMIC_MAX_STEP = 1.0e3  # adaptive signed-cosmic-time step after chart switch
COSMIC_SWITCH_ENERGY_RATIO = 0.05  # switch before kinetic/negative-potential cancellation drives H to zero
PROFILE_POINTS = 401

FRIEDMANN_TOLERANCE = 3.0e-7
CONSTRAINT_DERIVATIVE_TOLERANCE = 2.0e-6
ANGULAR_MOMENTUM_TOLERANCE = 3.0e-5
REFLECTION_TOLERANCE = 2.0e-6
LINEAR_VALIDATION_TOLERANCE = 2.0e-5
LINEAR_VALIDATION_MAX_PHASE_DEVIATION = 1.0e-3
LINEAR_VALIDATION_POINTS = 801
LINEAR_VALIDATION_MODE_CONVERGENCE_TOLERANCE = 2.0e-6
LINEAR_VALIDATION_LIOUVILLE_TOLERANCE = 2.0e-6
SMALL_PHASE_AMPLITUDE = 1.0e-5
STEP_REFINEMENT_TOLERANCE = 1.0e-5
STEP_REFINEMENT_PHASE_TOLERANCE = 1.0e-4

BETA = math.sqrt(2.0 / 3.0)
SQRT6 = math.sqrt(6.0)
TAU_PI = 2.0 * math.pi

# Cache immutable winding-number arrays by truncation length. The neutral
# sector has theta=0 exactly, so its trigonometric factors are identically
# (cos,sin)=(1,0); evaluating those arrays is unnecessary.
@lru_cache(maxsize=256)
def _winding_arrays(nmax: int):
    n = np.arange(1, nmax + 1, dtype=float)
    return n, n**3, n**5


def _series_full_cached(x: float, theta: float):
    """The reference charged winding series with cached integer powers."""
    if x <= 0.0:
        raise ValueError("The compactification parameter x must be positive.")
    theta = math.pi + math.remainder(theta - math.pi, TAU_PI)
    nmax = max(64, math.ceil(45.0 / x))
    n, n3, n5 = _winding_arrays(nmax)
    y = n * x
    exponential = np.exp(-y)
    cosine = np.cos(n * theta)
    sine = np.sin(n * theta)
    a_n = exponential * (1.0 + y + y * y / 3.0) / n5
    p = float(np.sum(a_n * cosine))
    p_x = float(np.sum(
        -x * (1.0 + y) * exponential * cosine / (3.0 * n3)
    ))
    p_theta = float(np.sum(-n * a_n * sine))
    p_thetatheta = float(np.sum(-n * n * a_n * cosine))
    if abs(math.sin(theta)) < 1e-14:
        p_theta = 0.0
    return p, p_x, p_theta, p_thetatheta


def _series_neutral_cached(x: float):
    """Exact theta=0 specialization of the reference winding series."""
    if x <= 0.0:
        raise ValueError("The compactification parameter x must be positive.")
    nmax = max(64, math.ceil(45.0 / x))
    n, n3, n5 = _winding_arrays(nmax)
    y = n * x
    exponential = np.exp(-y)
    a_n = exponential * (1.0 + y + y * y / 3.0) / n5
    p = float(np.sum(a_n))
    p_x = float(np.sum(
        -x * (1.0 + y) * exponential / (3.0 * n3)
    ))
    return p, p_x


def _potential_bundle_cached(frw, source_free, x: float, theta: float):
    charged = _series_full_cached(float(x), float(theta))
    ratio = float(source_free.R)
    neutral = _series_neutral_cached(ratio * float(x))
    U = -2.0 * float(frw.ZETA5) + charged[0] + 4.0 * neutral[0]
    U_x = charged[1] + 4.0 * ratio * neutral[1]
    return U, U_x, charged[2], charged[3]


def potential_kernel_consistency_audit(
    frw, source_free, x_min: float, x_max: float
) -> float:
    """Check reference agreement and reflection parity at large unwrapped phases."""
    max_kernel_residual = 0.0
    max_reflection_residual = 0.0
    offsets = (-1.0, -0.3, 0.0, 0.3, 1.0)
    x_samples = np.geomspace(x_min, x_max, 81)
    for x in x_samples:
        for offset in offsets:
            theta = math.pi + offset
            for phase in (theta, theta + 20.0 * TAU_PI):
                reference = source_free.potential_bundle(frw, float(x), phase)
                optimized = _potential_bundle_cached(frw, source_free, float(x), phase)
                for left, right in zip(reference, optimized):
                    residual = abs(float(left) - float(right)) / max(
                        1.0, abs(float(left)), abs(float(right))
                    )
                    max_kernel_residual = max(max_kernel_residual, residual)

    # The charged potential is even about theta=pi and its first derivative
    # is odd. Reducing theta modulo 2*pi about zero loses this parity at large
    # unwrapped angles through cancellation in floating-point remainder.
    # Exercise phases comparable to the longest trajectories in the turnaround
    # scan (30,000 turns, about 1.9e5 radians), not merely one-period inputs.
    large_turns = (0, 1_000, 30_000)
    parity_x_samples = np.geomspace(x_min, x_max, 9)
    for x in parity_x_samples:
        for offset in offsets:
            for turns in large_turns:
                theta = math.pi + offset + turns * TAU_PI
                reflected_theta = math.pi - (theta - math.pi)
                left = _potential_bundle_cached(frw, source_free, float(x), theta)
                right = _potential_bundle_cached(
                    frw, source_free, float(x), reflected_theta
                )
                parity_pairs = (
                    (left[0], right[0]),
                    (left[1], right[1]),
                    (left[2], -right[2]),
                    (left[3], right[3]),
                )
                for value, reflected_value in parity_pairs:
                    residual = abs(float(value) - float(reflected_value)) / max(
                        1.0, abs(float(value)), abs(float(reflected_value))
                    )
                    max_reflection_residual = max(
                        max_reflection_residual, residual
                    )

    if max_kernel_residual > 1e-12:
        raise ArithmeticError(
            "Cached winding-series kernel differs from the reference by "
            f"{max_kernel_residual:.3e} (> 1e-12)."
        )
    if max_reflection_residual > 5e-14:
        raise ArithmeticError(
            "Winding-series reflection parity failed at large unwrapped phase: "
            f"{max_reflection_residual:.3e} (> 5e-14)."
        )
    return max(max_kernel_residual, max_reflection_residual)


def load_module(name: str, path: Path):
    spec = importlib.util.spec_from_file_location(name, path)
    if spec is None or spec.loader is None:
        raise RuntimeError(f"Cannot load reference module: {path}")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def wrap_phase(theta: float) -> float:
    return math.atan2(math.sin(theta - math.pi), math.cos(theta - math.pi))


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ArithmeticError(f"Refusing to write empty CSV: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        fieldnames = list(dict.fromkeys(key for row in rows for key in row))
        writer = csv.DictWriter(stream, fieldnames=fieldnames, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


class SourceFreeSystem:
    def __init__(self, frw, source_free):
        self.frw = frw
        self.source_free = source_free
        self.M4 = float(frw.M4)
        self.M = float(frw.M_CHARGED)
        self.scale = float(frw.POTENTIAL_SCALE)

    def potential(self, x: float, theta: float):
        U, Ux, Utheta, Utt = _potential_bundle_cached(
            self.frw, self.source_free, float(x), float(theta)
        )
        x6 = float(x) ** 6
        V = self.scale * U / x6
        Vchi = (
            BETA * self.scale * (float(x) * Ux - 6.0 * U)
            / (self.M4 * x6)
        )
        Vtheta = self.scale * Utheta / x6
        Vtheta_theta = self.scale * Utt / x6
        return {
            "U": float(U), "Ux": float(Ux), "Utheta": float(Utheta),
            "Utheta_theta": float(Utt), "V": float(V), "Vchi": float(Vchi),
            "Vtheta": float(Vtheta), "Vtheta_theta": float(Vtheta_theta),
        }

    def geometry(self, x: float, g4: float) -> float:
        return self.M / (g4 * x)

    def initial_state(self, X0: float, Z0: float, delta0: float, g4: float):
        x0 = self.x_initial
        theta0 = math.pi + delta0
        kinetic_fraction0 = X0 * X0 + Z0 * Z0
        y20_reference = 1.0 - kinetic_fraction0
        if y20_reference <= 0.0:
            raise ArithmeticError(
                f"Invalid reference potential fraction for X0={X0}, Z0={Z0}."
            )
        V_reference = self.potential(x0, math.pi)["V"]
        if V_reference <= 0.0:
            raise ArithmeticError("The reference theta=pi initial potential is non-positive.")
        # One common H_ref is used for every trajectory. The actual initial
        # Hubble rate is then reconstructed from the scalar-only constraint.
        H_ref = math.sqrt(V_reference / (3.0 * self.M4**2))
        initial_potential = self.potential(x0, theta0)["V"]
        if initial_potential <= 0.0:
            raise ArithmeticError(
                f"Non-positive initial potential: X0={X0}, Z0={Z0}, delta0={delta0}"
            )
        v0 = initial_potential / (3.0 * self.M4**2 * H_ref**2)
        h0_sq = v0 / y20_reference
        if h0_sq <= 0.0:
            raise ArithmeticError("Initial Friedmann constraint gives H0^2 <= 0.")
        h0 = math.sqrt(h0_sq)
        # Preserve the requested physical X0 and Z0: q/h=X0 and p/h=Z0.
        q0 = float(X0) * h0
        p0 = float(Z0) * h0
        # State: u, theta, q, p, h, N, integrated torque on comoving angular momentum.
        y0 = np.array([
            math.log(x0), theta0, q0, p0, h0, 0.0, 0.0
        ], dtype=float)
        constraint = self.constraint(y0, g4, H_ref)
        if abs(constraint) > 2e-13:
            raise ArithmeticError(f"Initial Friedmann constraint failed: {constraint}")
        return y0, H_ref

    def constraint(self, state: np.ndarray, g4: float, H_ref: float) -> float:
        u, theta, q, p, h, _N, _torque = map(float, state)
        x = math.exp(u)
        V = self.potential(x, theta)["V"]
        v = V / (3.0 * self.M4**2 * H_ref**2)
        return h * h - q * q - p * p - v

    def rhs(self, _tau: float, state: np.ndarray, g4: float, H_ref: float):
        u, theta, q, p, h, N, torque_integral = map(float, state)
        x = math.exp(u)
        data = self.potential(x, theta)
        f = self.geometry(x, g4)

        # Cosmic-time equations in tau = H_ref * t.
        # No equation divides by H or V; h is signed and crosses zero smoothly.
        u_dot = 2.0 * q
        theta_dot = SQRT6 * self.M4 * p / f
        q_dot = (
            -3.0 * h * q
            - 2.0 * p * p
            - data["Vchi"] / (SQRT6 * self.M4 * H_ref**2)
        )
        p_dot = (
            -3.0 * h * p
            + 2.0 * q * p
            - data["Vtheta"] / (SQRT6 * self.M4 * f * H_ref**2)
        )
        h_dot = -3.0 * (q * q + p * p)
        N_dot = h

        # J_theta = a^3 f_theta^2 dot(theta) is proportional to
        # a^3 f_theta p. Its exact torque law is integrated as an auxiliary state.
        a3 = math.exp(3.0 * N)
        torque_dot = -a3 * data["Vtheta"] / (
            SQRT6 * self.M4 * H_ref**2
        )
        return [u_dot, theta_dot, q_dot, p_dot, h_dot, N_dot, torque_dot]

    def e_fold_rhs(self, N: float, state: np.ndarray, g4: float, H_ref: float):
        """Regular e-fold equations. Potential forces remain finite through V=0."""
        u, theta, X, Z, log_H, torque_integral = map(float, state)
        x = math.exp(u)
        data = self.potential(x, theta)
        f = self.geometry(x, g4)
        H = math.exp(log_H)
        h = H / H_ref
        if not (h > 0.0):
            raise ArithmeticError("The e-fold chart requires H > 0.")

        epsilon_h = 3.0 * (X * X + Z * Z)
        X_prime = (
            -3.0 * X - 2.0 * Z * Z
            - data["Vchi"] / (SQRT6 * self.M4 * H * H)
            + epsilon_h * X
        )
        Z_prime = (
            -3.0 * Z + 2.0 * X * Z
            - data["Vtheta"] / (SQRT6 * self.M4 * f * H * H)
            + epsilon_h * Z
        )
        torque_prime = -math.exp(3.0 * N) * data["Vtheta"] / (
            SQRT6 * self.M4 * H_ref * H_ref * h
        )
        return [
            2.0 * X,
            SQRT6 * self.M4 * Z / f,
            X_prime,
            Z_prime,
            -epsilon_h,
            torque_prime,
        ]

    def events(self, x0: float):
        def potential_zero(_tau, state):
            x = math.exp(float(state[0]))
            theta = float(state[1])
            return self.potential(x, theta)["U"]

        def hubble_zero(_tau, state):
            return float(state[4])

        def radial_zero_up(_tau, state):
            return float(state[2])

        def radial_zero_down(_tau, state):
            return float(state[2])

        def expansion_limit(_tau, state):
            return float(state[5]) - EXPANSION_EFOLDS_LIMIT

        def contraction_limit(_tau, state):
            return float(state[5]) + CONTRACTION_EFOLDS_LIMIT

        def negative_hubble_limit(_tau, state):
            return float(state[4]) - NEGATIVE_HUBBLE_LIMIT

        def lower_x_limit(_tau, state):
            return math.exp(float(state[0])) - X_FLOOR_FACTOR * x0

        def upper_x_limit(_tau, state):
            return math.exp(float(state[0])) - X_CEILING

        potential_zero.direction = -1
        potential_zero.terminal = False
        hubble_zero.direction = -1
        hubble_zero.terminal = False
        radial_zero_up.direction = 1
        radial_zero_up.terminal = False
        radial_zero_down.direction = -1
        radial_zero_down.terminal = False
        expansion_limit.direction = 1
        expansion_limit.terminal = True
        contraction_limit.direction = -1
        contraction_limit.terminal = True
        negative_hubble_limit.direction = -1
        negative_hubble_limit.terminal = True
        lower_x_limit.direction = -1
        lower_x_limit.terminal = True
        upper_x_limit.direction = 1
        upper_x_limit.terminal = True
        return (
            potential_zero, hubble_zero, radial_zero_up, radial_zero_down,
            expansion_limit, contraction_limit, negative_hubble_limit,
            lower_x_limit, upper_x_limit,
        )

    def integrate(self, X0: float, Z0: float, delta0: float, g4: float,
                  case_index: int, linear_validation: bool = False,
                  max_step: float = MAX_STEP,
                  cosmic_max_step: float = COSMIC_MAX_STEP,
                  cosmic_switch_energy_ratio: float = COSMIC_SWITCH_ENERGY_RATIO):
        """Constraint-preserving hybrid integration through V=0 and H=0.

        The expanding e-fold chart evolves the physical scaled velocities q,p
        and reconstructs h^2=q^2+p^2+V/(3 M4^2 H_ref^2) at every RHS call.
        Near the cancellation H^2 -> 0, the solver switches to signed cosmic
        time, where h is integrated directly through the turnaround.
        """
        if not (math.isfinite(max_step) and max_step > 0.0):
            raise ValueError("The e-fold maximum step must be finite and positive.")
        if not (math.isfinite(cosmic_max_step) and cosmic_max_step > 0.0):
            raise ValueError("The cosmic-time maximum step must be finite and positive.")

        initial, H_ref = self.initial_state(X0, Z0, delta0, g4)
        x0 = math.exp(float(initial[0]))
        q0 = float(initial[2])
        p0 = float(initial[3])
        h0 = float(initial[4])
        if h0 <= 0.0:
            raise ArithmeticError("The initial state must be on the expanding branch.")
        switch_ratio = float(cosmic_switch_energy_ratio)
        if not (math.isfinite(switch_ratio) and 0.0 < switch_ratio < 1.0):
            raise ValueError("The cosmic-time energy-ratio threshold must lie in (0, 1).")

        # E-fold state: (u, theta, q, p, integrated angular torque).
        efold_initial = np.array([
            float(initial[0]), float(initial[1]), q0, p0, 0.0
        ], dtype=float)

        def normalized_potential(u: float, theta: float) -> float:
            return self.potential(math.exp(float(u)), float(theta))["V"] / (
                3.0 * self.M4**2 * H_ref**2
            )

        def positive_hubble(state: np.ndarray) -> float:
            u, theta, q, p, _torque = map(float, state)
            h2 = q*q + p*p + normalized_potential(u, theta)
            if not math.isfinite(h2) or h2 <= 0.0:
                raise ArithmeticError(
                    f"Non-positive scalar energy in expanding e-fold chart: h^2={h2}"
                )
            return math.sqrt(h2)

        def e_fold_rhs_qp(N: float, state: np.ndarray):
            u, theta, q, p, _torque = map(float, state)
            x = math.exp(u)
            data = self.potential(x, theta)
            f = self.geometry(x, g4)
            h = positive_hubble(state)
            q_prime = (
                -3.0*q
                - 2.0*p*p/h
                - data["Vchi"] / (SQRT6*self.M4*H_ref**2*h)
            )
            p_prime = (
                -3.0*p
                + 2.0*q*p/h
                - data["Vtheta"] / (SQRT6*self.M4*f*H_ref**2*h)
            )
            torque_prime = -math.exp(3.0*N) * data["Vtheta"] / (
                SQRT6*self.M4*H_ref**2*h
            )
            return [
                2.0*q/h,
                SQRT6*self.M4*p/(f*h),
                q_prime,
                p_prime,
                torque_prime,
            ]

        def V_zero_N(_N, state):
            return self.potential(math.exp(float(state[0])), float(state[1]))["U"]

        def radial_up_N(_N, state):
            return float(state[2])

        def radial_down_N(_N, state):
            return float(state[2])

        def expansion_limit_N(N, _state):
            return float(N) - EXPANSION_EFOLDS_LIMIT

        def lower_x_limit_N(_N, state):
            return math.exp(float(state[0])) - X_FLOOR_FACTOR*x0

        def upper_x_limit_N(_N, state):
            return math.exp(float(state[0])) - X_CEILING

        def switch_to_cosmic_time(_N, state):
            u, theta, q, p, _torque = map(float, state)
            data = self.potential(math.exp(u), theta)
            if data["U"] >= 0.0:
                return 1.0
            kinetic = q*q + p*p
            if kinetic <= 0.0:
                return 1.0
            potential_fraction = data["V"] / (3.0*self.M4**2*H_ref**2)
            total = kinetic + potential_fraction
            return total/max(kinetic, abs(potential_fraction), 1e-300) - switch_ratio

        V_zero_N.direction = -1
        V_zero_N.terminal = False
        radial_up_N.direction = 1
        radial_up_N.terminal = False
        radial_down_N.direction = -1
        radial_down_N.terminal = False
        expansion_limit_N.direction = 1
        expansion_limit_N.terminal = True
        lower_x_limit_N.direction = -1
        lower_x_limit_N.terminal = True
        upper_x_limit_N.direction = 1
        upper_x_limit_N.terminal = True
        switch_to_cosmic_time.direction = -1
        switch_to_cosmic_time.terminal = True

        efold_result = solve_ivp(
            e_fold_rhs_qp,
            (0.0, EXPANSION_EFOLDS_LIMIT),
            efold_initial,
            method="DOP853",
            rtol=RTOL,
            atol=np.array([2e-11, 2e-11, 2e-14, 2e-14, 2e-12]),
            max_step=max_step,
            dense_output=True,
            events=(
                V_zero_N, radial_up_N, radial_down_N, expansion_limit_N,
                lower_x_limit_N, upper_x_limit_N, switch_to_cosmic_time,
            ),
        )
        if not efold_result.success:
            raise RuntimeError(
                f"Nonlinear case {case_index} e-fold stage failed: {efold_result.message}"
            )
        N_final_efold = float(efold_result.t[-1])
        if N_final_efold <= 0.0:
            raise ArithmeticError("The e-fold stage made no forward progress.")

        def tau_rhs(N, _tau_state):
            return [1.0/positive_hubble(efold_result.sol(float(N)))]

        tau_quadrature = solve_ivp(
            tau_rhs,
            (0.0, N_final_efold),
            [0.0],
            method="DOP853",
            rtol=2.0e-11,
            atol=1.0e-12,
            max_step=max_step/2.0,
            dense_output=True,
        )
        if not tau_quadrature.success:
            raise RuntimeError(
                f"Nonlinear case {case_index} time quadrature failed: "
                f"{tau_quadrature.message}"
            )
        tau_prefix = np.asarray(tau_quadrature.sol(efold_result.t)[0], dtype=float)
        if len(tau_prefix) < 2 or np.any(np.diff(tau_prefix) <= 0.0):
            raise ArithmeticError("The e-fold-to-cosmic-time map is not strictly increasing.")

        def inverse_tau(tau_values):
            """Invert the DOP853 time quadrature using its dense interpolant."""
            values = np.asarray(tau_values, dtype=float)
            scalar = values.ndim == 0
            flat = values.reshape(-1)
            inverse_values = np.empty(flat.size, dtype=float)
            n_nodes = np.asarray(efold_result.t, dtype=float)
            for index, target in enumerate(flat):
                target = float(target)
                if target <= float(tau_prefix[0]):
                    inverse_values[index] = float(n_nodes[0])
                    continue
                if target >= float(tau_prefix[-1]):
                    inverse_values[index] = float(n_nodes[-1])
                    continue
                right_index = int(np.searchsorted(tau_prefix, target, side="right"))
                left_index = right_index - 1
                left_n = float(n_nodes[left_index])
                right_n = float(n_nodes[right_index])
                if target == float(tau_prefix[left_index]):
                    inverse_values[index] = left_n
                    continue

                def residual(n_value):
                    return float(tau_quadrature.sol(float(n_value))[0]) - target

                inverse_values[index] = brentq(
                    residual, left_n, right_n,
                    xtol=5.0e-15,
                    rtol=4.0*np.finfo(float).eps,
                )
            reshaped = inverse_values.reshape(values.shape)
            return float(reshaped) if scalar else reshaped

        def tau_of_N(N_value: float) -> float:
            return float(tau_quadrature.sol(float(N_value))[0])

        def efold_state_to_cosmic(N_value: float, efold_state: np.ndarray) -> np.ndarray:
            u, theta, q, p, torque = map(float, efold_state)
            h = positive_hubble(efold_state)
            return np.array([u, theta, q, p, h, N_value, torque], dtype=float)

        efold_nodes = np.asarray(efold_result.y, dtype=float)
        h_nodes = np.array([
            positive_hubble(efold_nodes[:, i])
            for i in range(efold_nodes.shape[1])
        ], dtype=float)
        prefix_cosmic_states = np.vstack((
            efold_nodes[0], efold_nodes[1], efold_nodes[2], efold_nodes[3],
            h_nodes, np.asarray(efold_result.t), efold_nodes[4],
        ))

        has_switch = len(efold_result.t_events[6]) > 0
        cosmic_result = None
        tau_switch = float(tau_prefix[-1])
        if has_switch:
            N_switch = float(efold_result.t[-1])
            switch_state = efold_state_to_cosmic(N_switch, efold_result.y[:, -1])
            cosmic_result = solve_ivp(
                lambda tau, state: self.rhs(tau, state, g4, H_ref),
                (0.0, TAU_MAX),
                switch_state,
                method="DOP853",
                rtol=RTOL,
                atol=np.array([2e-11, 2e-11, 2e-14, 2e-14, 2e-14, 2e-11, 2e-12]),
                max_step=cosmic_max_step,
                dense_output=True,
                events=self.events(x0),
            )
            if not cosmic_result.success:
                raise RuntimeError(
                    f"Nonlinear case {case_index} cosmic-time stage failed: "
                    f"{cosmic_result.message}"
                )
            if len(cosmic_result.t) <= 1 and not any(
                len(event_times) for event_times in cosmic_result.t_events
            ):
                raise ArithmeticError(
                    f"Nonlinear case {case_index} made no progress after the chart switch."
                )

        def prefix_solution(tau_values):
            values = np.asarray(tau_values, dtype=float)
            scalar = values.ndim == 0
            flat = values.reshape(-1)
            N_values = np.asarray(inverse_tau(flat), dtype=float)
            efold_states = efold_result.sol(N_values)
            q_values = np.asarray(efold_states[2], dtype=float)
            p_values = np.asarray(efold_states[3], dtype=float)
            h_values = np.empty(flat.size, dtype=float)
            for i, (u_value, theta_value, q_value, p_value) in enumerate(zip(
                efold_states[0], efold_states[1], q_values, p_values
            )):
                v_value = normalized_potential(float(u_value), float(theta_value))
                h_values[i] = math.sqrt(q_value*q_value + p_value*p_value + v_value)
            states = np.vstack((
                efold_states[0], efold_states[1], q_values, p_values,
                h_values, N_values, efold_states[4],
            ))
            return states[:, 0] if scalar else states

        def hybrid_solution(tau_values):
            values = np.asarray(tau_values, dtype=float)
            scalar = values.ndim == 0
            flat = values.reshape(-1)
            states = np.empty((7, len(flat)), dtype=float)
            if cosmic_result is None:
                states[:] = prefix_solution(flat)
            else:
                prefix_mask = flat < tau_switch
                cosmic_mask = ~prefix_mask
                if np.any(prefix_mask):
                    states[:, prefix_mask] = prefix_solution(flat[prefix_mask])
                if np.any(cosmic_mask):
                    states[:, cosmic_mask] = cosmic_result.sol(
                        flat[cosmic_mask] - tau_switch
                    )
            return states[:, 0] if scalar else states

        combined_event_times: list[list[float]] = [[] for _ in range(9)]
        combined_event_states: list[list[np.ndarray]] = [[] for _ in range(9)]
        prefix_event_map = {0: 0, 1: 2, 2: 3, 3: 4, 4: 7, 5: 8}
        for prefix_index, combined_index in prefix_event_map.items():
            for event_N, event_state in zip(
                efold_result.t_events[prefix_index],
                efold_result.y_events[prefix_index],
            ):
                combined_event_times[combined_index].append(tau_of_N(float(event_N)))
                combined_event_states[combined_index].append(
                    efold_state_to_cosmic(float(event_N), np.asarray(event_state))
                )

        if cosmic_result is not None:
            for event_index in range(9):
                for event_tau, event_state in zip(
                    cosmic_result.t_events[event_index], cosmic_result.y_events[event_index]
                ):
                    combined_event_times[event_index].append(tau_switch + float(event_tau))
                    combined_event_states[event_index].append(np.asarray(event_state))

        final_t_events = []
        final_y_events = []
        for times, states_event in zip(combined_event_times, combined_event_states):
            paired = sorted(zip(times, states_event), key=lambda item: item[0])
            final_t_events.append(np.asarray([item[0] for item in paired], dtype=float))
            final_y_events.append(
                np.asarray([item[1] for item in paired], dtype=float).reshape(-1, 7)
            )

        if cosmic_result is None:
            combined_t = tau_prefix.copy()
            combined_y = prefix_cosmic_states.copy()
        else:
            combined_t = np.concatenate((
                tau_prefix[:-1], tau_switch + np.asarray(cosmic_result.t, dtype=float)
            ))
            combined_y = np.concatenate((
                prefix_cosmic_states[:, :-1], np.asarray(cosmic_result.y, dtype=float)
            ), axis=1)

        result = SimpleNamespace(
            t=combined_t,
            y=combined_y,
            sol=hybrid_solution,
            t_events=final_t_events,
            y_events=final_y_events,
            success=True,
            status=1 if any(len(event) for event in final_t_events) else 0,
            message="Constraint-preserving e-fold/signed-cosmic-time integration completed.",
            nfev=(
                efold_result.nfev
                + tau_quadrature.nfev
                + (cosmic_result.nfev if cosmic_result else 0)
            ),
        )

        tau_final = float(result.t[-1])
        sample_tau = np.linspace(0.0, tau_final, PROFILE_POINTS)
        states = result.sol(sample_tau)

        friedmann_max = 0.0
        constraint_derivative_max = 0.0
        momentum_residual_max = 0.0
        profile_rows: list[dict[str, Any]] = []
        u, theta, q, p, h, N, torque_integral = states

        initial_f = self.geometry(x0, g4)
        initial_j = initial_f*float(initial[3])

        for i, tau in enumerate(sample_tau):
            state = states[:, i]
            ui, ti, qi, pi, hi, Ni, torque_i = map(float, state)
            xi = math.exp(ui)
            data = self.potential(xi, ti)
            f = self.geometry(xi, g4)
            v = data["V"]/(3.0*self.M4**2*H_ref**2)
            constraint = hi*hi - qi*qi - pi*pi - v
            scale_c = max(hi*hi, qi*qi, pi*pi, abs(v), 1e-30)
            friedmann_max = max(friedmann_max, abs(constraint)/scale_c)

            rhs_i = self.rhs(float(tau), state, g4, H_ref)
            q_dot, p_dot, h_dot = rhs_i[2], rhs_i[3], rhs_i[4]
            v_dot = SQRT6*self.M4*(
                qi*data["Vchi"] + pi*data["Vtheta"]/f
            )/(3.0*self.M4**2*H_ref**2)
            c_dot = 2.0*hi*h_dot - 2.0*qi*q_dot - 2.0*pi*p_dot - v_dot
            scale_d = max(
                abs(2.0*hi*h_dot), abs(2.0*qi*q_dot),
                abs(2.0*pi*p_dot), abs(v_dot), 1e-25
            )
            constraint_derivative_max = max(
                constraint_derivative_max, abs(c_dot)/scale_d
            )

            j = math.exp(3.0*Ni)*f*pi
            momentum_error = j - initial_j - float(torque_i)
            momentum_scale = max(abs(j), abs(initial_j), abs(float(torque_i)), 1e-30)
            momentum_residual_max = max(
                momentum_residual_max, abs(momentum_error)/momentum_scale
            )

            rho = qi*qi + pi*pi + v
            w = (qi*qi + pi*pi - v)/rho if abs(rho) > 1e-14 else float("nan")
            U_pi = self.potential(xi, math.pi)["U"]
            barrier = abs(data["U"]-U_pi)/max(abs(U_pi), 1e-30)
            phase_velocity = SQRT6*self.M4*pi/f
            status_v = "positive" if data["V"] > 0.0 else "negative" if data["V"] < 0.0 else "zero"

            profile_rows.append({
                "case_index": case_index,
                "g4_prime": g4,
                "X_initial": X0,
                "Z_initial": Z0,
                "phase_offset_initial": delta0,
                "tau_Href_t": float(tau),
                "physical_time_GeV_inverse": float(tau/H_ref),
                "N_minus_N0": Ni,
                "x": xi,
                "theta_unwrapped": ti,
                "delta_theta_wrapped": wrap_phase(ti),
                "q_chi": qi,
                "p_theta": pi,
                "h_H_over_Href": hi,
                "H_GeV_signed": H_ref*hi,
                "V_GeV4": data["V"],
                "V_sign": status_v,
                "scalar_w": w,
                "canonical_angular_velocity_over_Href": phase_velocity,
                "phase_barrier_fraction_vs_theta_pi": barrier,
                "canonical_comoving_angular_momentum": j,
                "integrated_angular_torque": float(torque_i),
                "friedmann_constraint_relative_residual": abs(constraint)/scale_c,
            })

        def event_record(index: int):
            event_times = result.t_events[index]
            event_states = result.y_events[index]
            rows = []
            for event_tau, event_state in zip(event_times, event_states):
                eu, etheta, eq, ep, eh, eN, _Itorque = map(float, event_state)
                ex = math.exp(eu)
                event_potential = self.potential(ex, etheta)
                rows.append({
                    "tau": float(event_tau), "x": ex, "theta": etheta,
                    "q": eq, "p": ep, "h": eh, "N": eN,
                    "V_GeV4": event_potential["V"],
                })
            return rows

        v_events = event_record(0)
        h_events = event_record(1)
        q_up_events = event_record(2)
        q_down_events = event_record(3)
        termination = (
            "two_efolds_contraction" if len(result.t_events[5]) else
            "hubble_below_minus_0.1" if len(result.t_events[6]) else
            "x_below_half_initial" if len(result.t_events[7]) else
            "x_above_1e8" if len(result.t_events[8]) else
            "eight_efolds_expansion" if len(result.t_events[4]) else
            "maximum_cosmic_time"
        )

        x = np.exp(u)
        final_data = self.potential(float(x[-1]), float(theta[-1]))
        rho_final = float(q[-1]**2 + p[-1]**2 + final_data["V"]/(3.0*self.M4**2*H_ref**2))
        summary = {
            "case_index": case_index,
            "g4_prime": g4,
            "X_initial": X0,
            "Z_initial": Z0,
            "phase_offset_initial": delta0,
            "H_ref_GeV": H_ref,
            "H_initial_GeV": float(H_ref*initial[4]),
            "x_initial": x0,
            "x_final": float(x[-1]),
            "theta_final_unwrapped": float(theta[-1]),
            "phase_offset_final_wrapped": wrap_phase(float(theta[-1])),
            "N_final_minus_N0": float(N[-1]),
            "tau_final_Href_t": tau_final,
            "physical_time_final_GeV_inverse": float(tau_final/H_ref),
            "H_final_GeV_signed": float(H_ref*h[-1]),
            "V_final_GeV4": float(final_data["V"]),
            "termination": termination,
            "scalar_w_final": float(
                (q[-1]**2+p[-1]**2-final_data["V"]/(3.0*self.M4**2*H_ref**2))/rho_final
            ) if abs(rho_final) > 1e-14 else float("nan"),
            "maximum_abs_delta_theta_wrapped": float(
                max(abs(wrap_phase(float(value))) for value in theta)
            ),
            "phase_winding_turns": float((theta[-1]-float(initial[1]))/TAU_PI),
            "minimum_H_GeV": float(H_ref*np.min(h)),
            "maximum_H_GeV": float(H_ref*np.max(h)),
            "first_V_zero_tau": float(v_events[0]["tau"]) if v_events else float("nan"),
            "x_at_first_V_zero": float(v_events[0]["x"]) if v_events else float("nan"),
            "H_at_first_V_zero_GeV": float(H_ref*v_events[0]["h"]) if v_events else float("nan"),
            "N_at_first_V_zero": float(v_events[0]["N"]) if v_events else float("nan"),
            "first_H_zero_tau": float(h_events[0]["tau"]) if h_events else float("nan"),
            "x_at_first_H_zero": float(h_events[0]["x"]) if h_events else float("nan"),
            "V_at_first_H_zero_GeV4": float(h_events[0]["V_GeV4"]) if h_events else float("nan"),
            "theta_at_first_H_zero": float(h_events[0]["theta"]) if h_events else float("nan"),
            "N_at_first_H_zero": float(h_events[0]["N"]) if h_events else float("nan"),
            "first_radion_velocity_zero_up_tau": float(q_up_events[0]["tau"]) if q_up_events else float("nan"),
            "first_radion_velocity_zero_down_tau": float(q_down_events[0]["tau"]) if q_down_events else float("nan"),
            "potential_zero_crossings": len(v_events),
            "hubble_zero_crossings": len(h_events),
            "radion_velocity_zero_up_crossings": len(q_up_events),
            "radion_velocity_zero_down_crossings": len(q_down_events),
            "friedmann_max_relative_residual": friedmann_max,
            "constraint_derivative_max_relative_residual": constraint_derivative_max,
            "canonical_angular_momentum_torque_max_relative_residual": momentum_residual_max,
            "solver_steps": len(result.t),
            "efold_solver_steps": len(efold_result.t),
            "time_quadrature_steps": len(tau_quadrature.t),
            "cosmic_solver_steps": len(cosmic_result.t) if cosmic_result is not None else 0,
            "cosmic_switch_energy_ratio": switch_ratio,
            "max_step_N": max_step,
            "max_step_tau": cosmic_max_step,
            "is_linear_validation_case": bool(linear_validation),
        }

        if friedmann_max > FRIEDMANN_TOLERANCE:
            raise ArithmeticError(
                f"Friedmann constraint drift in case {case_index}: {friedmann_max}"
            )
        if constraint_derivative_max > CONSTRAINT_DERIVATIVE_TOLERANCE:
            raise ArithmeticError(
                f"Constraint derivative identity failed in case {case_index}: {constraint_derivative_max}"
            )
        if momentum_residual_max > ANGULAR_MOMENTUM_TOLERANCE:
            raise ArithmeticError(
                f"Angular momentum/torque balance failed in case {case_index}: {momentum_residual_max}"
            )

        result.efold_result = efold_result
        result.cosmic_result = cosmic_result
        result.tau_switch = tau_switch
        result.time_quadrature = tau_quadrature
        solution_bundle = {
            "result": result,
            "efold_result": efold_result,
            "cosmic_result": cosmic_result,
            "time_quadrature": tau_quadrature,
            "tau_switch": tau_switch,
            "H_ref": H_ref,
            "g4": g4,
            "X0": X0,
            "x0": x0,
            "initial": initial.copy(),
            "summary": summary,
            "max_step_N": max_step,
            "max_step_tau": cosmic_max_step,
            "switch_energy_ratio": switch_ratio,
        }
        return summary, profile_rows, solution_bundle

def linear_entropy_solution(
    system: SourceFreeSystem,
    background: dict[str, Any],
    N_final: float,
) -> tuple[np.ndarray, np.ndarray, dict[str, float]]:
    """Return the PR-24 covariant entropy transfer on the common expanding branch.

    The straight-background entropy variable Q_s=f_theta*delta(theta) obeys
        Q_s,NN + (3-epsilon_H) Q_s,N + (m_s^2/H^2) Q_s = 0
    for zero turn rate and K=0. For a zero initial coordinate angular
    velocity, PR-24 fixes (Q_s,Q_s,N)=(1,-2 X_0), and
        delta(theta)/delta(theta)_0 = (x/x_0) Q_s.
    The fundamental matrix is checked against Liouville's determinant law.
    Integration stops when the linear coordinate-phase displacement reaches
    the explicit perturbative bound, rather than extrapolating a linear mode
    into the nonlinear regime.
    """
    efold_result = background["efold_result"]
    H_ref = float(background["H_ref"])
    g4 = float(background["g4"])
    x0 = float(background["x0"])
    initial = np.asarray(background["initial"], dtype=float)
    q0 = float(initial[2])
    h0 = float(initial[4])
    X0 = q0/h0
    N_nodes = np.asarray(efold_result.t, dtype=float)

    if (
        N_nodes.ndim != 1
        or N_nodes.size < 2
        or np.any(np.diff(N_nodes) <= 0.0)
        or not np.all(np.isfinite(N_nodes))
    ):
        raise ArithmeticError("Linear entropy background has no valid increasing e-fold grid.")
    N0 = float(N_nodes[0])
    N1 = min(float(N_nodes[-1]), float(N_final))
    if not math.isfinite(N1) or N1 <= N0:
        raise ArithmeticError("Linear entropy validation has no common expanding interval.")
    if h0 <= 0.0:
        raise ArithmeticError("Linear entropy initial data require an expanding background.")

    background_states = np.asarray(efold_result.sol(N_nodes), dtype=float)
    u_nodes, _theta_nodes, q_nodes, p_nodes, _torque_nodes = background_states
    x_nodes = np.exp(u_nodes)
    epsilon_nodes = np.empty(N_nodes.size, dtype=float)
    mass_over_H2_nodes = np.empty(N_nodes.size, dtype=float)

    for index, (x_value, q_value, p_value) in enumerate(zip(
        x_nodes, q_nodes, p_nodes
    )):
        data = system.potential(float(x_value), math.pi)
        f_theta = system.geometry(float(x_value), g4)
        potential_fraction = data["V"]/(3.0*system.M4**2*H_ref**2)
        h2 = float(q_value*q_value + p_value*p_value + potential_fraction)
        if not math.isfinite(h2) or h2 <= 0.0:
            raise ArithmeticError(
                f"Linear entropy background has non-positive h^2={h2} "
                f"at N={N_nodes[index]:.9g}."
            )
        epsilon_nodes[index] = 3.0*(q_value*q_value+p_value*p_value)/h2
        # m_s^2/H_ref^2. Here q=H/H_ref * X, so the curvature
        # contribution -4 X^2 H^2 becomes -4 q^2 H_ref^2.
        mass_ref2 = (
            data["Vtheta_theta"]/(f_theta*f_theta*H_ref**2)
            - BETA*data["Vchi"]/(system.M4*H_ref**2)
            - 4.0*q_value*q_value
        )
        mass_over_H2_nodes[index] = mass_ref2/h2

    epsilon_spline = CubicSpline(N_nodes, epsilon_nodes)
    mass_spline = CubicSpline(N_nodes, mass_over_H2_nodes)
    x_spline = CubicSpline(N_nodes, x_nodes)
    gamma_spline = CubicSpline(N_nodes, 3.0-epsilon_nodes)

    def mode_rhs(N: float, state: np.ndarray):
        Q1, P1, Q2, P2 = map(float, state)
        friction = 3.0-float(epsilon_spline(float(N)))
        mass = float(mass_spline(float(N)))
        return [
            P1,
            -friction*P1-mass*Q1,
            P2,
            -friction*P2-mass*Q2,
        ]

    def leaves_linear_regime(N: float, state: np.ndarray) -> float:
        Q1, _P1, Q2, _P2 = map(float, state)
        phase_transfer = (
            float(x_spline(float(N)))/x0
        )*(Q1-2.0*X0*Q2)
        phase_deviation = SMALL_PHASE_AMPLITUDE*abs(phase_transfer)
        return LINEAR_VALIDATION_MAX_PHASE_DEVIATION-phase_deviation

    leaves_linear_regime.terminal = True
    leaves_linear_regime.direction = -1

    maximum_frequency = math.sqrt(max(float(np.max(np.abs(mass_over_H2_nodes))),1.0))
    requested_step = float(background.get("max_step_N",MAX_STEP))
    mode_step = min(requested_step,0.05/maximum_frequency)
    initial_mode_state = np.array([1.0,0.0,0.0,1.0],dtype=float)

    def integrate_mode(rtol: float, atol: float, max_step: float):
        solution = solve_ivp(
            mode_rhs,
            (N0,N1),
            initial_mode_state,
            method="DOP853",
            rtol=rtol,
            atol=atol,
            max_step=max_step,
            dense_output=True,
            events=leaves_linear_regime,
        )
        if not solution.success or solution.sol is None or solution.t.size < 2:
            raise RuntimeError(
                f"Covariant entropy-mode integration failed: {solution.message}"
            )
        return solution

    baseline = integrate_mode(RTOL/5.0,ATOL/5.0,mode_step)
    refined = integrate_mode(
        RTOL/50.0,ATOL/50.0,mode_step/2.0
    )
    baseline_stopped = bool(len(baseline.t_events[0]))
    refined_stopped = bool(len(refined.t_events[0]))
    if baseline_stopped != refined_stopped:
        raise ArithmeticError(
            "Linear-regime exit event is not stable under mode refinement."
        )

    N_end = min(float(baseline.t[-1]),float(refined.t[-1]))
    if N_end <= N0:
        raise ArithmeticError("Linear entropy mode made no forward e-fold progress.")
    N_samples = np.linspace(N0,N_end,LINEAR_VALIDATION_POINTS)
    baseline_states = np.asarray(baseline.sol(N_samples),dtype=float)
    refined_states = np.asarray(refined.sol(N_samples),dtype=float)
    mode_scale = max(1.0,float(np.max(np.abs(refined_states))))
    mode_convergence = float(np.max(np.abs(baseline_states-refined_states))/mode_scale)
    endpoint_convergence = (
        abs(float(baseline.t[-1])-float(refined.t[-1]))
        / max(1.0,abs(float(baseline.t[-1])))
    )
    mode_convergence = max(mode_convergence,endpoint_convergence)
    if (
        not math.isfinite(mode_convergence)
        or mode_convergence > LINEAR_VALIDATION_MODE_CONVERGENCE_TOLERANCE
    ):
        raise ArithmeticError(
            "Covariant entropy-mode step refinement failed: "
            f"{mode_convergence:.3e} > "
            f"{LINEAR_VALIDATION_MODE_CONVERGENCE_TOLERANCE:.3e}"
        )

    Q1,P1,Q2,P2 = baseline_states
    x_samples = np.asarray(x_spline(N_samples),dtype=float)
    phase_transfer = (x_samples/x0)*(Q1-2.0*X0*Q2)
    max_phase_deviation = SMALL_PHASE_AMPLITUDE*float(np.max(np.abs(phase_transfer)))
    if max_phase_deviation > LINEAR_VALIDATION_MAX_PHASE_DEVIATION*(1.0+2.0e-6):
        raise ArithmeticError(
            "Linear entropy solution exceeded its perturbative phase bound: "
            f"{max_phase_deviation:.3e}"
        )

    expected_determinant = np.exp(-np.array([
        gamma_spline.integrate(N0,float(N_value))
        for N_value in N_samples
    ],dtype=float))
    determinant = Q1*P2-Q2*P1
    liouville_residual = float(np.max(
        np.abs(determinant-expected_determinant)
        / np.maximum(np.abs(expected_determinant),1e-300)
    ))
    if (
        not math.isfinite(liouville_residual)
        or liouville_residual > LINEAR_VALIDATION_LIOUVILLE_TOLERANCE
    ):
        raise ArithmeticError(
            "Covariant entropy-mode Liouville identity failed: "
            f"{liouville_residual:.3e} > "
            f"{LINEAR_VALIDATION_LIOUVILLE_TOLERANCE:.3e}"
        )

    diagnostics = {
        "linear_validation_N_final": N_end,
        "linear_validation_max_abs_phase_deviation": max_phase_deviation,
        "linear_validation_mode_convergence_relative_error": mode_convergence,
        "linear_validation_liouville_max_relative_residual": liouville_residual,
        "linear_validation_sample_points": float(len(N_samples)),
    }
    return N_samples, phase_transfer, diagnostics


def shard_groups(shard_index: int) -> set[tuple[int, int]]:
    """Return the two complete (g4, X0) groups assigned to one shard."""
    if not 0 <= shard_index < 6:
        raise ValueError(f"Shard index must be in [0, 5], got {shard_index}.")
    gi = shard_index // 2
    first_xi = 2 * (shard_index % 2)
    return {(gi, first_xi), (gi, first_xi + 1)}


def validate_shard_partitioning() -> None:
    """Check complete, disjoint coverage and shard-local reflection partners."""
    all_groups = {
        (gi, xi)
        for gi in range(len(G4_VALUES))
        for xi in range(len(X_VALUES))
    }
    assigned_groups: list[tuple[int, int]] = []
    assigned_cases: list[int] = []
    total_orbits = 0
    for shard in range(6):
        groups = shard_groups(shard)
        if len(groups) != 2:
            raise ArithmeticError(f"Shard {shard} does not contain exactly two groups.")
        assigned_groups.extend(sorted(groups))
        shard_cases: set[int] = set()
        for gi, xi in groups:
            local_cases = {
                ((gi * len(X_VALUES) + xi) * len(Z_VALUES) + zi)
                * len(PHASE_OFFSETS) + di + 1
                for zi in range(len(Z_VALUES))
                for di in range(len(PHASE_OFFSETS))
            }
            for zi in range(len(Z_VALUES)):
                for di in range(len(PHASE_OFFSETS)):
                    case_id = (
                        ((gi * len(X_VALUES) + xi) * len(Z_VALUES) + zi)
                        * len(PHASE_OFFSETS) + di + 1
                    )
                    partner_id = (
                        ((gi * len(X_VALUES) + xi) * len(Z_VALUES)
                         + (len(Z_VALUES) - 1 - zi))
                        * len(PHASE_OFFSETS)
                        + (len(PHASE_OFFSETS) - 1 - di) + 1
                    )
                    if partner_id not in local_cases:
                        raise ArithmeticError(
                            f"Missing reflection partner in shard {shard}: "
                            f"{case_id} -> {partner_id}"
                        )
            if len(local_cases) != 15:
                raise ArithmeticError("A (g4, X0) group must contain 15 primary cases.")
            shard_cases.update(local_cases)
            total_orbits += (len(local_cases) + 1) // 2
        if len(shard_cases) != 30:
            raise ArithmeticError(f"Shard {shard} contains {len(shard_cases)} primary cases.")
        assigned_cases.extend(sorted(shard_cases))

    if len(assigned_groups) != len(set(assigned_groups)) or set(assigned_groups) != all_groups:
        raise ArithmeticError("Shard groups overlap or do not cover all (g4, X0) pairs.")
    expected_cases = set(range(
        1,
        len(G4_VALUES) * len(X_VALUES) * len(Z_VALUES) * len(PHASE_OFFSETS) + 1,
    ))
    if len(assigned_cases) != 180 or set(assigned_cases) != expected_cases:
        raise ArithmeticError("Shard primary-case partition is incomplete or overlapping.")
    if total_orbits != 96:
        raise ArithmeticError(f"Expected 96 reflection orbits, got {total_orbits}.")
    linear_ids = {
        180 + gi * len(X_VALUES) + xi + 1
        for gi in range(len(G4_VALUES))
        for xi in range(len(X_VALUES))
    }
    if linear_ids != set(range(181, 193)) or linear_ids & expected_cases:
        raise ArithmeticError("Linear-validation profile IDs overlap or are incomplete.")
    print(
        "Partition audit passed: 6 shards, 30 primary cases per shard, "
        "180 unique primary IDs, 12 linear IDs, 96 reflection orbits."
    )


def main(shard_index: int | None = None) -> None:
    source_free = load_module("issue11_source_free", SOURCE_FREE_PATH)
    frw = source_free.load_reference_module()
    system = SourceFreeSystem(frw, source_free)

    x_h4 = float(frw.find_h4_threshold())
    _x_zero, x_lower, x_upper = frw.find_window(R, x_h4)
    system.x_initial = x_lower * X_INITIAL_FACTOR
    if not (x_lower < system.x_initial < x_upper):
        raise ArithmeticError("Initial x is outside the selected H4/tracker window.")

    derivative_audit = source_free.derivative_consistency_audit(
        frw, (system.x_initial, math.sqrt(system.x_initial*x_upper), x_upper)
    )
    kernel_residual = potential_kernel_consistency_audit(
        frw, source_free, X_FLOOR_FACTOR * system.x_initial, X_CEILING
    )
    print("SOURCE-FREE NONLINEAR RADION/WILSON-LINE COSMIC-TIME AUDIT")
    print(f"r={R:.6g}; x0={system.x_initial:.9f}; local H4 interval=[{x_lower:.9f},{x_upper:.9f}]")
    print(f"g4 grid={G4_VALUES}; X0 grid={X_VALUES}; Z0 grid={Z_VALUES}; delta grid={PHASE_OFFSETS}")
    print("No radiation fluid or external source; equations continue through V=0 and H=0.")
    print(f"Potential derivative/source residual: {max(derivative_audit.values()):.3e}")
    print(f"Potential-kernel / large-phase reflection residual: {kernel_residual:.3e} (kernel limit 1e-12; parity limit 5e-14)")

    all_groups = [(gi, xi) for gi in range(len(G4_VALUES)) for xi in range(len(X_VALUES))]
    validate_shard_partitioning()
    if shard_index is None:
        selected_groups = set(all_groups)
        summary_path = SUMMARY_OUT
        profile_path = PROFILE_OUT
        shard_label = "full-grid"
    else:
        selected_groups = shard_groups(shard_index)
        summary_path = SUMMARY_OUT.with_name(
            f"{SUMMARY_OUT.stem}_shard_{shard_index}{SUMMARY_OUT.suffix}"
        )
        profile_path = PROFILE_OUT.with_name(
            f"{PROFILE_OUT.stem}_shard_{shard_index}{PROFILE_OUT.suffix}"
        )
        shard_label = f"shard {shard_index}/5"

    total_primary = (
        len(G4_VALUES) * len(X_VALUES) * len(Z_VALUES) * len(PHASE_OFFSETS)
    )
    expected_primary = len(selected_groups) * len(Z_VALUES) * len(PHASE_OFFSETS)
    print(f"Execution partition: {shard_label}; selected (g4, X0) groups={sorted(selected_groups)}")
    print(f"Primary trajectories in this execution: {expected_primary}/{total_primary}")

    summaries: list[dict[str, Any]] = []
    profiles: list[dict[str, Any]] = []
    bundles: dict[tuple, dict[str, Any]] = {}
    completed_primary = 0

    for gi, g4 in enumerate(G4_VALUES):
        for xi, X0 in enumerate(X_VALUES):
            if (gi, xi) not in selected_groups:
                continue
            for zi, Z0 in enumerate(Z_VALUES):
                for di, delta0 in enumerate(PHASE_OFFSETS):
                    completed_primary += 1
                    case_index = (
                        ((gi * len(X_VALUES) + xi) * len(Z_VALUES) + zi)
                        * len(PHASE_OFFSETS) + di + 1
                    )
                    summary, profile, bundle = system.integrate(
                        float(X0), float(Z0), float(delta0), float(g4), case_index
                    )
                    summaries.append(summary)
                    profiles.extend(profile)
                    key = (float(g4), float(X0), float(Z0), float(delta0))
                    bundles[key] = bundle
                    print(
                        f"[{completed_primary}/{expected_primary}] case={case_index}; "
                        f"g4={g4:.6g}, X0={X0:+.2f}, Z0={Z0:+.2f}, "
                        f"delta0={delta0:+.2f}; tau={summary['tau_final_Href_t']:.6g}, "
                        f"steps={summary['solver_steps']}, "
                        f"V0={summary['potential_zero_crossings']}, "
                        f"H0={summary['hubble_zero_crossings']}, "
                        f"end={summary['termination']}",
                        flush=True,
                    )
                    if completed_primary % 10 == 0 or completed_primary == expected_primary:
                        write_csv(summary_path, summaries)
                        write_csv(profile_path, profiles)
                        print(
                            f"checkpoint saved: {completed_primary}/{expected_primary} "
                            f"trajectories for {shard_label}",
                            flush=True,
                        )

    # Keep each step-refinement trajectory in the same shard as its baseline.
    step_refinement_rows = []
    refinement_cases = (
        (float(G4_VALUES[0]), 0.10, 0.0, 0.0),
        (float(G4_VALUES[-1]), 0.70, 0.02, -1.0),
    )
    for refinement_index, key in enumerate(refinement_cases, start=1):
        g4, X0, Z0, delta0 = key
        group = (G4_VALUES.index(g4), X_VALUES.index(X0))
        if group not in selected_groups:
            continue
        base_bundle = bundles[key]
        _refined_summary, _refined_profile, refined_bundle = system.integrate(
            X0, Z0, delta0, g4, total_primary + refinement_index,
            max_step=MAX_STEP / 2.0,
            cosmic_max_step=COSMIC_MAX_STEP / 2.0,
        )
        base_result = base_bundle["result"]
        refined_result = refined_bundle["result"]
        tau_common = min(float(base_result.t[-1]), float(refined_result.t[-1]))
        comparison_tau = np.linspace(0.0, tau_common, 201)
        base_states = base_result.sol(comparison_tau)
        refined_states = refined_result.sol(comparison_tau)
        state_scale = np.maximum(1.0, np.max(np.abs(base_states), axis=1))
        state_relative_error = float(np.max(
            np.abs(base_states - refined_states) / state_scale[:, None]
        ))
        phase_absolute_error = float(np.max(
            np.abs(base_states[1] - refined_states[1])
        ))
        event_time_errors = {}
        for event_index, event_name in ((0, "potential"), (1, "hubble")):
            base_events = base_result.t_events[event_index]
            refined_events = refined_result.t_events[event_index]
            if len(base_events) != len(refined_events):
                raise ArithmeticError(
                    f"Step refinement changed the number of {event_name}=0 events "
                    f"for {key}: {len(base_events)} versus {len(refined_events)}"
                )
            event_time_errors[event_name] = (
                abs(float(base_events[0]) - float(refined_events[0]))
                / max(1.0, abs(float(base_events[0])))
                if len(base_events) else float("nan")
            )
        finite_event_errors = [
            value for value in event_time_errors.values() if math.isfinite(value)
        ]
        max_event_time_error = max(finite_event_errors, default=0.0)
        step_refinement_rows.append({
            "g4_prime": g4,
            "X_initial": X0,
            "Z_initial": Z0,
            "phase_offset_initial": delta0,
            "baseline_max_step": MAX_STEP,
            "refined_max_step": MAX_STEP / 2.0,
            "maximum_state_relative_error": state_relative_error,
            "maximum_phase_absolute_error": phase_absolute_error,
            "first_potential_zero_time_relative_error": event_time_errors["potential"],
            "first_hubble_zero_time_relative_error": event_time_errors["hubble"],
        })
        if (
            state_relative_error > STEP_REFINEMENT_TOLERANCE
            or phase_absolute_error > STEP_REFINEMENT_PHASE_TOLERANCE
            or max_event_time_error > STEP_REFINEMENT_TOLERANCE
        ):
            raise ArithmeticError(
                f"Nonlinear step-refinement convergence failed for {key}: "
                f"state={state_relative_error:.3e}, phase={phase_absolute_error:.3e}, "
                f"event_time={max_event_time_error:.3e}"
            )
        print(
            f"step refinement {refinement_index}: state={state_relative_error:.3e}, "
            f"phase={phase_absolute_error:.3e}, event_time={max_event_time_error:.3e}",
            flush=True,
        )

    # Small-amplitude checks are also colocated with their straight backgrounds.
    linear_validation_rows = []
    for gi, g4 in enumerate(G4_VALUES):
        for xi, X0 in enumerate(X_VALUES):
            if (gi, xi) not in selected_groups:
                continue
            base_key = (float(g4), float(X0), 0.0, 0.0)
            base_bundle = bundles[base_key]
            small_index = total_primary + gi * len(X_VALUES) + xi + 1
            small_summary, small_profile, small_bundle = system.integrate(
                float(X0), 0.0, SMALL_PHASE_AMPLITUDE, float(g4),
                small_index, linear_validation=True
            )
            summaries.append(small_summary)
            profiles.extend(small_profile)

            tau_final = min(
                float(base_bundle["result"].t[-1]),
                float(small_bundle["result"].t[-1]),
            )
            sample_tau = np.linspace(0.0, tau_final, PROFILE_POINTS)
            linear_ratio = linear_entropy_solution(system, base_bundle, sample_tau)
            nonlinear_state = small_bundle["result"].sol(sample_tau)
            nonlinear_ratio = (
                nonlinear_state[1] - math.pi
            ) / SMALL_PHASE_AMPLITUDE
            relative_error = float(
                np.max(np.abs(nonlinear_ratio - linear_ratio))
                / max(1.0, float(np.max(np.abs(linear_ratio))))
            )
            linear_validation_rows.append({
                "g4_prime": float(g4),
                "X_initial": float(X0),
                "small_initial_phase": SMALL_PHASE_AMPLITUDE,
                "tau_common_end": float(tau_final),
                "maximum_linear_vs_nonlinear_relative_error": relative_error,
            })
            if relative_error > LINEAR_VALIDATION_TOLERANCE:
                raise ArithmeticError(
                    f"Small-amplitude nonlinear/linear comparison failed: "
                    f"g4={g4}, X0={X0}, residual={relative_error}"
                )

    # Reflected pairs are contained in each complete (g4, X0) group.
    max_reflection = {
        "u": 0.0, "theta_sum": 0.0, "q": 0.0, "p_sum": 0.0, "h": 0.0, "N": 0.0
    }
    visited: set[tuple] = set()
    unique_orbits = 0
    for key, bundle in bundles.items():
        if key in visited:
            continue
        g4, X0, Z0, delta0 = key
        partner_key = (g4, X0, -Z0, -delta0)
        if partner_key not in bundles:
            raise ArithmeticError(f"Missing reflected nonlinear partner: {key}")
        partner = bundles[partner_key]
        visited.add(key)
        visited.add(partner_key)
        unique_orbits += 1
        tau_end = min(
            float(bundle["result"].t[-1]),
            float(partner["result"].t[-1]),
        )
        times = np.linspace(0.0, tau_end, 301)
        a = bundle["result"].sol(times)
        b = partner["result"].sol(times)
        max_reflection["u"] = max(max_reflection["u"], float(np.max(np.abs(a[0]-b[0]))))
        max_reflection["theta_sum"] = max(
            max_reflection["theta_sum"], float(np.max(np.abs(a[1]+b[1]-2.0*math.pi)))
        )
        max_reflection["q"] = max(max_reflection["q"], float(np.max(np.abs(a[2]-b[2]))))
        max_reflection["p_sum"] = max(
            max_reflection["p_sum"], float(np.max(np.abs(a[3]+b[3])))
        )
        max_reflection["h"] = max(max_reflection["h"], float(np.max(np.abs(a[4]-b[4]))))
        max_reflection["N"] = max(max_reflection["N"], float(np.max(np.abs(a[5]-b[5]))))

    if len(visited) != len(bundles):
        raise ArithmeticError("The nonlinear reflection audit did not visit every trajectory.")
    reflection_max = max(max_reflection.values())
    if reflection_max > REFLECTION_TOLERANCE:
        raise ArithmeticError(f"Nonlinear reflection symmetry failed: {max_reflection}")

    for row in linear_validation_rows:
        summaries.append({
            "case_index": float("nan"),
            "g4_prime": row["g4_prime"],
            "X_initial": row["X_initial"],
            "Z_initial": 0.0,
            "phase_offset_initial": row["small_initial_phase"],
            "termination": "linear_validation_only",
            "linear_validation_relative_error": row["maximum_linear_vs_nonlinear_relative_error"],
        })

    finite_step_event_errors = [
        float(row[name])
        for row in step_refinement_rows
        for name in (
            "first_potential_zero_time_relative_error",
            "first_hubble_zero_time_relative_error",
        )
        if math.isfinite(float(row[name]))
    ]
    summary_global = {
        "total_nonlinear_trajectories": len(bundles) + len(linear_validation_rows),
        "unique_reflection_orbits": unique_orbits,
        "first_V_zero_found": sum(math.isfinite(float(r["first_V_zero_tau"])) for r in summaries if r.get("termination") != "linear_validation_only" and "first_V_zero_tau" in r),
        "first_H_zero_found": sum(math.isfinite(float(r["first_H_zero_tau"])) for r in summaries if r.get("termination") != "linear_validation_only" and "first_H_zero_tau" in r),
        "max_friedmann_residual": max(float(r["friedmann_max_relative_residual"]) for r in summaries if "friedmann_max_relative_residual" in r),
        "max_constraint_derivative_residual": max(float(r["constraint_derivative_max_relative_residual"]) for r in summaries if "constraint_derivative_max_relative_residual" in r),
        "max_angular_momentum_residual": max(float(r["canonical_angular_momentum_torque_max_relative_residual"]) for r in summaries if "canonical_angular_momentum_torque_max_relative_residual" in r),
        "max_reflection_residual": reflection_max,
        "max_small_amplitude_linear_error": max(float(r["maximum_linear_vs_nonlinear_relative_error"]) for r in linear_validation_rows),
        "max_step_refinement_relative_error": max(
            (float(r["maximum_state_relative_error"]) for r in step_refinement_rows),
            default=0.0,
        ),
        "max_step_refinement_phase_absolute_error": max(
            (float(r["maximum_phase_absolute_error"]) for r in step_refinement_rows),
            default=0.0,
        ),
        "max_step_refinement_event_time_relative_error": max(
            finite_step_event_errors, default=0.0
        ),
    }

    for refinement_index, row in enumerate(step_refinement_rows, start=1):
        summaries.append({
            "case_index": f"STEP_REFINEMENT_{refinement_index}",
            **row,
        })

    if shard_index is None:
        final_row = {
            "case_index": "GLOBAL_AUDIT",
            **summary_global,
            **{f"reflection_{key}_max_residual": value for key, value in max_reflection.items()},
        }
    else:
        final_row = {
            "case_index": "SHARD_AUDIT",
            "shard_index": shard_index,
            "primary_trajectory_count": len(bundles),
            "linear_validation_count": len(linear_validation_rows),
            "step_refinement_count": len(step_refinement_rows),
            **summary_global,
            **{f"reflection_{key}_max_residual": value for key, value in max_reflection.items()},
        }
    summaries.append(final_row)

    write_csv(summary_path, summaries)
    write_csv(profile_path, profiles)

    print(f"completed nonlinear trajectories in {shard_label}: {len(bundles) + len(linear_validation_rows)}")
    print(f"unique reflection orbits checked in {shard_label}: {unique_orbits}")
    print(f"trajectories reaching V=0: {summary_global['first_V_zero_found']}")
    print(f"trajectories reaching H=0: {summary_global['first_H_zero_found']}")
    print(f"maximum relative Friedmann residual: {summary_global['max_friedmann_residual']:.9e}")
    print(f"maximum constraint derivative residual: {summary_global['max_constraint_derivative_residual']:.9e}")
    print(f"maximum angular momentum/torque residual: {summary_global['max_angular_momentum_residual']:.9e}")
    print(f"maximum reflection residual: {reflection_max:.9e}")
    print(f"maximum small-amplitude linear comparison error: {summary_global['max_small_amplitude_linear_error']:.9e}")
    print(f"maximum step-refinement state error: {summary_global['max_step_refinement_relative_error']:.9e}")
    print(f"maximum step-refinement event-time error: {summary_global['max_step_refinement_event_time_relative_error']:.9e}")
    print(f"wrote {profile_path}")
    print(f"wrote {summary_path}")
    print(
        "SCOPE: classical homogeneous nonlinear two-field evolution on a finite "
        "field/time domain; no radiation bath, quantum production, or thermalization."
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(
        description="Run the full nonlinear grid or one deterministic CI shard."
    )
    parser.add_argument(
        "--shard-index", type=int, default=None,
        help="Optional matrix shard index in [0, 5].",
    )
    parser.add_argument(
        "--validate-partitioning", action="store_true",
        help="Validate deterministic shard coverage without running integrations.",
    )
    arguments = parser.parse_args()
    if arguments.validate_partitioning:
        validate_shard_partitioning()
    else:
        main(shard_index=arguments.shard_index)
