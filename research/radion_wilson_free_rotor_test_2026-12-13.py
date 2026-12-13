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

for g4, delta0, speed0 in cases:
    theta0 = math.pi + delta0

    initial, initial_data = nl.make_initial_conditions(
        theta0, speed0, g4, background, u0
    )

    x_initial = math.exp(u0)
    f_initial = nl.M / (g4 * x_initial)
    H_initial = initial_data["H_initial"]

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
        rtol=2e-10,
        atol=2e-12,
        max_step=0.002,
        dense_output=True,
        events=phase_event,
    )

    if not result.success or result.t[-1] < N1 - 1e-10:
        raise RuntimeError(
            f"Integration failed for {g4}, {delta0}, {speed0}: "
            f"{result.message}"
        )

    if len(result.t_events[0]) == 0:
        raise RuntimeError(
            f"Phase barrier threshold was not crossed: "
            f"{g4}, {delta0}, {speed0}"
        )

    N_cross = float(result.t_events[0][0])
    cross = result.sol(N_cross)

    u_cross, theta_cross, X_cross, Z_cross, omega_cross = cross
    x_cross = math.exp(float(u_cross))
    f_cross = nl.M / (g4 * x_cross)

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

    H_cross = hubble(cross)

    N_grid = np.linspace(N_cross, N1, 4001)
    states = result.sol(N_grid)

    actual_theta = states[1]
    X = states[2]
    Z = states[3]
    omega = states[4]
    u = states[0]

    f_values = nl.M / (g4 * np.exp(u))
    H_values = np.array([
        hubble(states[:, i])
        for i in range(states.shape[1])
    ])

    J_normalized = (
        np.exp(3.0 * (N_grid - N0))
        * (f_values / f_initial)
        * (H_values / H_initial)
        * Z
    )

    J_cross = (
        math.exp(3.0 * (N_cross - N0))
        * (f_cross / f_initial)
        * (H_cross / H_initial)
        * float(Z_cross)
    )

    Z_free = (
        J_cross
        * np.exp(-3.0 * (N_grid - N_cross))
        * (f_cross / f_values)
        * (H_cross / H_values)
    )

    theta_prime_free = nl.SQRT6 * nl.M4 * Z_free / f_values
    theta_prime_actual = nl.SQRT6 * nl.M4 * Z / f_values

    theta_free = float(theta_cross) + cumulative_trapezoid(
        theta_prime_free,
        N_grid,
        initial=0.0,
    )

    theta_difference = actual_theta - theta_free

    j_scale = max(abs(J_cross), 1e-30)
    j_relative_span = (
        float(np.max(J_normalized) - np.min(J_normalized)) / j_scale
    )

    late_proper_path = cumulative_trapezoid(
        nl.SQRT6 * np.abs(Z),
        N_grid,
        initial=0.0,
    )[-1]

    late_coordinate_path = cumulative_trapezoid(
        np.abs(theta_prime_actual),
        N_grid,
        initial=0.0,
    )[-1]

    late_net_turns = (
        float(actual_theta[-1]) - float(theta_cross)
    ) / (2.0 * math.pi)

    row = {
        "g4": g4,
        "initial_delta_theta": delta0,
        "initial_speed_ratio": speed0,
        "N_threshold": N_cross,
        "N_remaining": N1 - N_cross,
        "J_normalized_at_threshold": J_cross,
        "J_normalized_final": float(J_normalized[-1]),
        "J_relative_span_late": j_relative_span,
        "theta_free_final": float(theta_free[-1]),
        "theta_actual_final": float(actual_theta[-1]),
        "free_rotation_final_error": float(theta_difference[-1]),
        "free_rotation_max_abs_error": float(
            np.max(np.abs(theta_difference))
        ),
        "final_theta_prime_actual": float(theta_prime_actual[-1]),
        "final_theta_prime_free": float(theta_prime_free[-1]),
        "proper_angular_path_after_threshold_over_M4": float(
            late_proper_path
        ),
        "coordinate_total_variation_after_threshold_turns": float(
            late_coordinate_path / (2.0 * math.pi)
        ),
        "net_coordinate_turns_after_threshold": float(late_net_turns),
    }
    rows.append(row)

    print(
        f"\ng4={g4:.6e} "
        f"delta0={delta0:+.5f} "
        f"v0={speed0:+.5f}"
    )
    print(f"  threshold N = {N_cross:.9f}")
    print(f"  remaining e-folds = {N1-N_cross:.9f}")
    print(f"  relative angular-momentum span = {j_relative_span:.6e}")
    print(f"  free-rotation final phase error = {theta_difference[-1]:+.6e} rad")
    print(f"  maximum free-rotation phase error = {np.max(np.abs(theta_difference)):.6e} rad")
    print(f"  final actual theta' = {theta_prime_actual[-1]:+.6e}")
    print(f"  final predicted theta' = {theta_prime_free[-1]:+.6e}")
    print(f"  proper angular path / M4 = {late_proper_path:.6e}")
    print(f"  coordinate variation / 2pi = {late_coordinate_path/(2*math.pi):.6e}")

out = Path(
    "research/data/"
    "radion_wilson_free_rotor_test_2026-12-13.csv"
)

with out.open("w", encoding="utf-8", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=list(rows[0].keys()),
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(rows)

print("\nPASS: post-threshold trajectories compared with constant-angular-momentum evolution.")
print("SCOPE: finite-time homogeneous two-field FRW evolution.")
print(f"CSV written: {out}")
