import csv
import importlib.util
import math
from pathlib import Path

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp

script = Path("research/radion_wilson_twofield_nonlinear_2026-12-13.py")
spec = importlib.util.spec_from_file_location("nonlinear", script)
nl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nl)

background, x0, x1, u0, u1 = nl.st.prepare_background()
N0 = float(background["solution"].sol(u0)[3])
N1 = float(background["solution"].sol(u1)[3])

threshold = 1e-10

cases = [
    (1e-8, math.pi / 4, 0.0),
    (1e-8, math.pi / 2, 0.0),
    (1e-8, 0.0, 0.01),
    (math.sqrt(1e-15), math.pi / 4, 0.0),
    (math.sqrt(1e-15), math.pi / 2, 0.0),
    (math.sqrt(1e-15), 0.0, 0.01),
    (1e-7, math.pi / 4, 0.0),
    (1e-7, math.pi / 2, 0.0),
    (1e-7, 0.0, 0.01),
]

rows = []

def hubble(state):
    u, theta, X, Z, omega = state
    x = math.exp(float(u))
    y2 = 1.0 - X * X - Z * Z - omega

    if y2 <= 0.0:
        raise ArithmeticError("Non-positive Y squared.")

    U = nl.potential_value(x, float(theta))
    V = nl.SCALE * U / x**6

    if V <= 0.0:
        raise ArithmeticError("Non-positive potential.")

    return math.sqrt(V / (3.0 * nl.M4**2 * y2))


for g4, delta0, speed0 in cases:
    initial, initial_data = nl.make_initial_conditions(
        math.pi + delta0,
        speed0,
        g4,
        background,
        u0,
    )

    f0 = nl.M / (g4 * x0)
    H0 = initial_data["H_initial"]

    def phase_event(N, state):
        x = math.exp(float(state[0]))
        return nl.frw.phase_fraction(x, nl.R) - threshold

    phase_event.direction = -1
    phase_event.terminal = False

    result = solve_ivp(
        lambda N, y: nl.twofield_rhs(N, y, g4),
        (N0, N1),
        initial,
        method="DOP853",
        rtol=2e-11,
        atol=2e-13,
        max_step=0.002,
        dense_output=True,
        events=phase_event,
    )

    if not result.success or result.t[-1] < N1 - 1e-10:
        raise RuntimeError(
            f"Integration failed: {g4}, {delta0}, {speed0}"
        )

    if len(result.t_events[0]) == 0:
        raise RuntimeError(
            f"Threshold was not crossed: {g4}, {delta0}, {speed0}"
        )

    Nc = float(result.t_events[0][0])
    state_c = result.sol(Nc)

    uc, theta_c, Xc, Zc, omegac = state_c
    xc = math.exp(float(uc))
    fc = nl.M / (g4 * xc)
    Hc = hubble(state_c)

    grid = np.linspace(Nc, N1, 4001)
    states = result.sol(grid)

    u = states[0]
    theta = states[1]
    X = states[2]
    Z = states[3]
    omega = states[4]

    x = np.exp(u)
    f = nl.M / (g4 * x)
    H = np.array([
        hubble(states[:, i])
        for i in range(states.shape[1])
    ])

    theta_prime_actual = nl.SQRT6 * nl.M4 * Z / f

    j_cross = (
        math.exp(3.0 * (Nc - N0))
        * (fc / f0)
        * (Hc / H0)
        * float(Zc)
    )

    j_actual = (
        np.exp(3.0 * (grid - N0))
        * (f / f0)
        * (H / H0)
        * Z
    )

    Z_free = (
        float(Zc)
        * np.exp(-3.0 * (grid - Nc))
        * (fc / f)
        * (Hc / H)
    )

    Z_free_from_j = (
        j_cross
        * np.exp(-3.0 * (grid - N0))
        * (f0 / f)
        * (H0 / H)
    )

    normalization_residual = float(np.max(
        np.abs(Z_free - Z_free_from_j)
    ))

    theta_prime_free = nl.SQRT6 * nl.M4 * Z_free / f

    theta_free = float(theta_c) + cumulative_trapezoid(
        theta_prime_free,
        grid,
        initial=0.0,
    )

    phase_error = theta - theta_free
    theta_prime_error = theta_prime_actual - theta_prime_free

    momentum_relative_span = (
        float(np.max(j_actual) - np.min(j_actual))
        / max(abs(j_cross), 1e-30)
    )

    momentum_final_relative_error = (
        abs(float(j_actual[-1]) - j_cross)
        / max(abs(j_cross), 1e-30)
    )

    max_theta_prime_relative_error = (
        float(np.max(np.abs(theta_prime_error)))
        / max(float(np.max(np.abs(theta_prime_actual))), 1e-30)
    )

    Uc, _, Utheta_c = nl.potential_bundle(xc, float(theta_c))
    Ufinal, _, Utheta_final = nl.potential_bundle(
        float(x[-1]), float(theta[-1])
    )

    row = {
        "g4": g4,
        "initial_delta_theta": delta0,
        "initial_speed_ratio": speed0,
        "N_threshold": Nc,
        "N_remaining": N1 - Nc,
        "Z_at_threshold": float(Zc),
        "normalized_J_at_threshold": j_cross,
        "relative_J_span_after_threshold": momentum_relative_span,
        "final_relative_J_error": momentum_final_relative_error,
        "max_Z_normalization_residual": normalization_residual,
        "free_phase_final": float(theta_free[-1]),
        "actual_phase_final": float(theta[-1]),
        "free_phase_final_error": float(phase_error[-1]),
        "max_abs_phase_error": float(np.max(np.abs(phase_error))),
        "max_relative_theta_prime_error": max_theta_prime_relative_error,
        "actual_theta_prime_final": float(theta_prime_actual[-1]),
        "free_theta_prime_final": float(theta_prime_free[-1]),
        "phase_torque_ratio_at_threshold": abs(Utheta_c) / Uc,
        "phase_torque_ratio_final": abs(Utheta_final) / Ufinal,
    }
    rows.append(row)

    print(
        f"\ng4={g4:.6e} "
        f"delta0={delta0:+.5f} "
        f"v0={speed0:+.5f}"
    )
    print(f"  threshold N = {Nc:.9f}")
    print(f"  Z at threshold = {float(Zc):+.12e}")
    print(f"  normalized J at threshold = {j_cross:+.12e}")
    print(f"  relative J span = {momentum_relative_span:.6e}")
    print(f"  final relative J error = {momentum_final_relative_error:.6e}")
    print(f"  final phase error = {phase_error[-1]:+.12e} rad")
    print(f"  maximum phase error = {np.max(np.abs(phase_error)):.12e} rad")
    print(f"  max relative theta' error = {max_theta_prime_relative_error:.6e}")
    print(f"  actual theta' final = {theta_prime_actual[-1]:+.12e}")
    print(f"  predicted theta' final = {theta_prime_free[-1]:+.12e}")
    print(f"  |Utheta|/U at threshold = {abs(Utheta_c)/Uc:.6e}")
    print(f"  |Utheta|/U final = {abs(Utheta_final)/Ufinal:.6e}")

    if normalization_residual > 1e-10:
        raise ArithmeticError("Two free-rotor normalizations disagree.")

    if momentum_relative_span > 2e-5:
        raise ArithmeticError("Angular momentum is not sufficiently conserved.")

out = Path(
    "research/data/"
    "radion_wilson_free_rotor_corrected_2026-12-13.csv"
)

with out.open("w", encoding="utf-8", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=list(rows[0].keys()),
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(rows)

print("\nPASS: free-rotor normalization cross-checked in two equivalent forms.")
print("PASS: canonical angular momentum monitored after threshold.")
print("SCOPE: finite-time homogeneous two-field FRW evolution.")
print(f"CSV written: {out}")
