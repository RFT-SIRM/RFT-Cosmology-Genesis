import csv
import importlib.util
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp, cumulative_trapezoid

script = Path("research/radion_wilson_twofield_nonlinear_2026-12-13.py")
spec = importlib.util.spec_from_file_location("nonlinear", script)
nl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nl)

background, x0, x1, u0, u1 = nl.st.prepare_background()
N0 = float(background["solution"].sol(u0)[3])
N1 = float(background["solution"].sol(u1)[3])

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

times = np.linspace(N0, N1, 2401)
rows = []

for g4, delta0, speed0 in cases:
    theta0 = math.pi + delta0

    initial, initial_data = nl.make_initial_conditions(
        theta0, speed0, g4, background, u0
    )

    x_initial = math.exp(u0)
    f_initial = nl.M / (g4 * x_initial)
    H_initial = initial_data["H_initial"]

    momentum_scale = (
        nl.SQRT6 * nl.M4 * f_initial * H_initial
    )

    def augmented_rhs(N, state):
        base_state = state[:5]
        u, theta, X, Z, omega_r = base_state

        result = nl.twofield_rhs(N, base_state, g4)

        x = math.exp(u)
        y2 = 1.0 - X * X - Z * Z - omega_r

        if y2 <= 0.0:
            raise ArithmeticError("Non-positive Y squared.")

        U, _, Utheta = nl.potential_bundle(x, theta)
        V = nl.SCALE * U / x**6
        Vtheta = nl.SCALE * Utheta / x**6
        H = math.sqrt(V / (3.0 * nl.M4**2 * y2))

        torque_rate = (
            -math.exp(3.0 * (N - N0))
            * Vtheta
            / (H * momentum_scale)
        )

        return result + [torque_rate]

    initial_augmented = list(initial) + [float(initial[3])]

    solution = solve_ivp(
        augmented_rhs,
        (N0, N1),
        initial_augmented,
        method="DOP853",
        t_eval=times,
        rtol=2e-10,
        atol=2e-12,
        max_step=0.005,
    )

    if not solution.success or len(solution.t) != len(times):
        raise RuntimeError(
            f"Momentum audit failed: {g4}, {delta0}, {speed0}: "
            f"{solution.message}"
        )

    u = solution.y[0]
    theta = solution.y[1]
    X = solution.y[2]
    Z = solution.y[3]
    omega_r = solution.y[4]
    momentum_integrated = solution.y[5]

    x = np.exp(u)
    y2 = 1.0 - X**2 - Z**2 - omega_r

    U_values = np.empty(len(times))
    Utheta_values = np.empty(len(times))
    H_values = np.empty(len(times))
    f_values = nl.M / (g4 * x)
    phase_fraction_values = np.empty(len(times))
    theta_prime_values = nl.SQRT6 * nl.M4 * Z / f_values

    for i in range(len(times)):
        U, _, Utheta = nl.potential_bundle(
            float(x[i]), float(theta[i])
        )

        if U <= 0.0 or y2[i] <= 0.0:
            raise ArithmeticError("Trajectory left positive physical branch.")

        V = nl.SCALE * U / x[i]**6
        H_values[i] = math.sqrt(
            V / (3.0 * nl.M4**2 * y2[i])
        )

        U_values[i] = U
        Utheta_values[i] = Utheta
        phase_fraction_values[i] = nl.frw.phase_fraction(
            float(x[i]), nl.R
        )

    momentum_algebraic = (
        np.exp(3.0 * (times - N0))
        * (f_values / f_initial)
        * (H_values / H_initial)
        * Z
    )

    momentum_residual = float(np.max(np.abs(
        momentum_algebraic - momentum_integrated
    )))

    threshold_indices = np.flatnonzero(
        phase_fraction_values <= 1e-10
    )

    if len(threshold_indices):
        late_index = int(threshold_indices[0])
        late_momentum = momentum_algebraic[late_index:]
        late_span = float(
            np.max(late_momentum) - np.min(late_momentum)
        )
        late_fraction = late_span / max(
            float(np.max(np.abs(momentum_algebraic))),
            1e-30,
        )
        N_late_start = float(times[late_index])
    else:
        late_fraction = float("nan")
        late_span = float("nan")
        N_late_start = float("nan")

    proper_angular_path = cumulative_trapezoid(
        nl.SQRT6 * np.abs(Z),
        times,
        initial=0.0,
    )

    coordinate_path = cumulative_trapezoid(
        np.abs(theta_prime_values),
        times,
        initial=0.0,
    )

    row = {
        "g4": g4,
        "initial_delta_theta": delta0,
        "initial_speed_ratio": speed0,
        "final_delta_theta": math.atan2(
            math.sin(float(theta[-1]) - math.pi),
            math.cos(float(theta[-1]) - math.pi),
        ),
        "final_theta_prime": float(theta_prime_values[-1]),
        "final_Z": float(Z[-1]),
        "max_Z_squared": float(np.max(Z**2)),
        "final_Z_squared": float(Z[-1]**2),
        "final_phase_fraction": float(phase_fraction_values[-1]),
        "final_abs_Utheta_over_U": float(
            abs(Utheta_values[-1]) / U_values[-1]
        ),
        "final_f_over_M4": float(f_values[-1] / nl.M4),
        "final_momentum_algebraic": float(momentum_algebraic[-1]),
        "final_momentum_integrated": float(momentum_integrated[-1]),
        "max_momentum_balance_residual": momentum_residual,
        "N_phase_fraction_below_1e-10": N_late_start,
        "late_momentum_relative_span": late_fraction,
        "late_momentum_absolute_span": late_span,
        "proper_angular_path_over_M4": float(proper_angular_path[-1]),
        "coordinate_total_variation_turns": float(
            coordinate_path[-1] / (2.0 * math.pi)
        ),
        "net_coordinate_turns": float(
            (theta[-1] - theta[0]) / (2.0 * math.pi)
        ),
    }

    rows.append(row)

    print(
        f"\ng4={g4:.6e} "
        f"delta0={delta0:+.5f} "
        f"v0={speed0:+.5f}"
    )
    print(
        f"  final phase fraction = "
        f"{row['final_phase_fraction']:.6e}"
    )
    print(
        f"  max Z^2 = {row['max_Z_squared']:.6e}"
    )
    print(
        f"  final |theta'| = {abs(row['final_theta_prime']):.6e}"
    )
    print(
        f"  proper angular path / M4 = "
        f"{row['proper_angular_path_over_M4']:.6e}"
    )
    print(
        f"  coordinate total variation / 2pi = "
        f"{row['coordinate_total_variation_turns']:.6e}"
    )
    print(
        f"  late momentum relative span = "
        f"{row['late_momentum_relative_span']:.6e}"
    )
    print(
        f"  momentum balance residual = "
        f"{row['max_momentum_balance_residual']:.6e}"
    )

    if momentum_residual > 2e-6:
        raise ArithmeticError(
            "Canonical angular momentum balance did not converge."
        )

out = Path(
    "research/data/"
    "radion_wilson_angular_momentum_audit_2026-12-13.csv"
)

with out.open("w", encoding="utf-8", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=list(rows[0].keys()),
        lineterminator="\n",
    )
    writer.writeheader()
    writer.writerows(rows)

print("\nPASS: canonical angular momentum balance checked.")
print("PASS: proper field-space angular path computed.")
print("SCOPE: finite-time homogeneous two-field FRW evolution.")
print(f"CSV written: {out}")
