import csv
import importlib.util
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp


SOURCE = Path(
    "research/radion_frw_h4_tracker_integration_2026-12-12.py"
)

spec = importlib.util.spec_from_file_location("radion_frw", SOURCE)
frw = importlib.util.module_from_spec(spec)

if spec is None or spec.loader is None:
    raise RuntimeError("Cannot load the existing FRW research module.")

spec.loader.exec_module(frw)


R = 0.005
G4_VALUES = (1e-12, 1e-10, 1e-8, 1e-7, 1e-6)
INITIAL_AMPLITUDE = 1e-6
GRID_SIZE = 801
MAX_STEP = 0.002


def prepare_background():
    x_h4 = frw.find_h4_threshold()
    _, x_lower, x_upper = frw.find_window(R, x_h4)
    background = frw.integrate_frw(R, x_lower, x_upper)

    u_lower = math.log(x_lower)
    u_upper = math.log(x_upper)

    return background, x_lower, x_upper, u_lower, u_upper


def background_at(u, background):
    x = math.exp(u)

    X, Y, omega_r, N = background["solution"].sol(u)

    if X <= 0.0 or Y <= 0.0 or omega_r <= 0.0:
        raise ArithmeticError("Background left its physical branch.")

    w, _, _, _, utt = frw.W_data(x, R)
    potential = frw.POTENTIAL_SCALE * w
    v_theta_theta = frw.POTENTIAL_SCALE * utt / x**6

    if potential <= 0.0 or v_theta_theta <= 0.0:
        raise ArithmeticError(
            f"Non-positive potential curvature at x={x}"
        )

    H = math.sqrt(
        potential / (3.0 * frw.M4**2 * Y**2)
    )

    A = (
        x / frw.M_CHARGED
        * math.sqrt(v_theta_theta) / H
    )

    beta = math.sqrt(2.0 / 3.0)
    lam = frw.lambda_eff(x, R)

    epsilon_h = 3.0 * X**2 + 2.0 * omega_r

    geometry_term = (
        3.0 * beta * lam * Y**2 - 4.0 * X**2
    )

    theta_friction = 3.0 - 4.0 * X - epsilon_h
    entropy_friction = 3.0 - epsilon_h

    return {
        "x": x,
        "X": float(X),
        "Y": float(Y),
        "Omega_r": float(omega_r),
        "N": float(N),
        "lambda": float(lam),
        "epsilon_H": float(epsilon_h),
        "A": float(A),
        "g4_critical": 1.0 / A,
        "geometry_term": float(geometry_term),
        "theta_friction_N": float(theta_friction),
        "entropy_friction_N": float(entropy_friction),
        "phase_fraction": float(frw.phase_fraction(x, R)),
    }


def crossing_N(N, ratio):
    indices = np.flatnonzero(ratio <= 1.0)

    if len(indices) == 0:
        return None

    i = int(indices[0])

    if i == 0:
        return 0.0

    left = math.log(float(ratio[i - 1]))
    right = math.log(float(ratio[i]))

    if left == right:
        return float(N[i])

    fraction = -left / (right - left)

    return float(
        N[i - 1] + fraction * (N[i] - N[i - 1])
    )


def integrate_transverse(g4, background, u_grid, x_lower):
    first = background_at(float(u_grid[0]), background)
    X0 = first["X"]

    amp = INITIAL_AMPLITUDE

    # State order:
    # theta_1, theta_N_1, Q_1, Q_N_1,
    # theta_2, theta_N_2, Q_2, Q_N_2.
    #
    # The second solution starts with zero angular displacement
    # and nonzero angular velocity.

    initial_state = np.array([
        amp, 0.0, amp, -2.0 * X0 * amp,
        0.0, amp, 0.0, amp,
    ])

    def rhs(u, state):
        b = background_at(float(u), background)

        X = b["X"]
        A = b["A"]

        angular_mass = (g4 * A)**2

        entropy_mass = (
            angular_mass + b["geometry_term"]
        )

        theta_friction = b["theta_friction_N"]
        entropy_friction = b["entropy_friction_N"]

        du_dN = 2.0 * X

        derivative = np.zeros(8)

        for offset in (0, 4):
            theta = state[offset]
            theta_n = state[offset + 1]

            q = state[offset + 2]
            q_n = state[offset + 3]

            derivative[offset] = theta_n / du_dN

            derivative[offset + 1] = (
                -theta_friction * theta_n
                - angular_mass * theta
            ) / du_dN

            derivative[offset + 2] = q_n / du_dN

            derivative[offset + 3] = (
                -entropy_friction * q_n
                - entropy_mass * q
            ) / du_dN

        return derivative

    solution = solve_ivp(
        rhs,
        (float(u_grid[0]), float(u_grid[-1])),
        initial_state,
        method="DOP853",
        rtol=1e-9,
        atol=1e-13,
        max_step=MAX_STEP,
        dense_output=True,
    )

    if not solution.success:
        raise RuntimeError(
            f"g4={g4}: transverse integration failed: "
            f"{solution.message}"
        )

    states = solution.sol(u_grid)

    return states


def main():
    amp = INITIAL_AMPLITUDE
    background, x_lower, x_upper, u_lower, u_upper = (
        prepare_background()
    )

    u_grid = np.linspace(u_lower, u_upper, GRID_SIZE)
    x_initial = x_lower

    bg_rows = [
        background_at(float(u), background)
        for u in u_grid
    ]

    N = np.array([b["N"] for b in bg_rows])
    X = np.array([b["X"] for b in bg_rows])
    A = np.array([b["A"] for b in bg_rows])

    if not np.all(np.diff(N) > 0.0):
        raise ArithmeticError("Background e-fold coordinate is not increasing.")

    dlnA_dN = np.gradient(np.log(A), N)

    profile_rows = []
    summary_rows = []

    print("RADION-WILSON TRANSVERSE STABILITY")
    print(f"r = {R}")
    print(f"x window = [{x_lower:.9f}, {x_upper:.9f}]")
    print(f"FRW duration = {N[-1]:.9f} e-folds")

    print(
        "A_start = {:.9e}, A_end = {:.9e}".format(
            A[0], A[-1]
        )
    )

    for g4 in G4_VALUES:
        states = integrate_transverse(
            g4, background, u_grid, x_initial
        )

        theta1 = states[0]
        theta_n1 = states[1]
        q1 = states[2]
        q_n1 = states[3]

        theta2 = states[4]
        theta_n2 = states[5]
        q2 = states[6]
        q_n2 = states[7]

        angular_ratio = g4 * A
        angular_mass = angular_ratio**2

        geometry = np.array([
            b["geometry_term"] for b in bg_rows
        ])

        entropy_mass = angular_mass + geometry

        q1_from_theta = (x_initial / np.exp(u_grid)) * theta1
        qn1_from_theta = (
            x_initial / np.exp(u_grid)
        ) * (theta_n1 - 2.0 * X * theta1)

        q2_from_theta = (x_initial / np.exp(u_grid)) * theta2
        qn2_from_theta = (
            x_initial / np.exp(u_grid)
        ) * (theta_n2 - 2.0 * X * theta2)

        identity_residual = max(
            float(np.max(np.abs(q1 - q1_from_theta))),
            float(np.max(np.abs(q_n1 - qn1_from_theta))),
            float(np.max(np.abs(q2 - q2_from_theta))),
            float(np.max(np.abs(q_n2 - qn2_from_theta))),
        )

        identity_scale = max(
            amp,
            float(np.max(np.abs(q1))),
            float(np.max(np.abs(q2))),
            float(np.max(np.abs(q1_from_theta))),
            float(np.max(np.abs(q2_from_theta))),
        )

        identity_relative = identity_residual / identity_scale

        if identity_relative > 2e-6:
            raise ArithmeticError(
                f"Q=f*delta_theta consistency failed for g4={g4}: "
                f"{identity_relative}"
            )

        eta_adiabatic = (
            np.abs(dlnA_dN)
            / np.maximum(angular_ratio, 1e-300)
        )

        n_cross = crossing_N(N, angular_ratio)

        summary_rows.append({
            "g4": g4,
            "mtheta_over_H_start": float(angular_ratio[0]),
            "mtheta_over_H_end": float(angular_ratio[-1]),
            "angular_mass2_over_H2_start": float(angular_mass[0]),
            "angular_mass2_over_H2_end": float(angular_mass[-1]),
            "first_N_where_mtheta_over_H_le_1": (
                "" if n_cross is None else n_cross
            ),
            "entropy_mass2_over_H2_min": float(
                np.min(entropy_mass)
            ),
            "entropy_mass2_over_H2_max": float(
                np.max(entropy_mass)
            ),
            "theta_friction_N_min": min(
                b["theta_friction_N"] for b in bg_rows
            ),
            "theta_friction_N_max": max(
                b["theta_friction_N"] for b in bg_rows
            ),
            "max_adiabaticity_parameter": float(
                np.max(eta_adiabatic)
            ),
            "theta_basis1_final_over_initial": float(
                theta1[-1] / amp
            ),
            "theta_basis1_max_abs_over_initial": float(
                np.max(np.abs(theta1)) / amp
            ),
            "theta_basis1_final_N_velocity_over_initial": float(
                theta_n1[-1] / amp
            ),
            "canonical_Q_basis1_final_over_initial": float(
                q1[-1] / amp
            ),
            "canonical_Q_basis1_max_abs_over_initial": float(
                np.max(np.abs(q1)) / amp
            ),
            "theta_basis2_final": float(theta2[-1] / amp),
            "theta_basis2_final_N_velocity": float(
                theta_n2[-1] / amp
            ),
            "Q_theta_identity_relative_residual": identity_relative,
        })

        for i, b in enumerate(bg_rows):
            profile_rows.append({
                "g4": g4,
                "x": b["x"],
                "N": b["N"],
                "X": b["X"],
                "Y": b["Y"],
                "Omega_r": b["Omega_r"],
                "lambda": b["lambda"],
                "epsilon_H": b["epsilon_H"],
                "A_potential_mass_over_g4H": b["A"],
                "g4_critical_for_mtheta_over_H_eq_1":
                    b["g4_critical"],
                "mtheta_over_H": float(angular_ratio[i]),
                "angular_mass2_over_H2": float(angular_mass[i]),
                "field_space_contribution_to_ms2_over_H2":
                    float(geometry[i]),
                "full_entropy_mass2_over_H2":
                    float(entropy_mass[i]),
                "theta_friction_coefficient_N":
                    b["theta_friction_N"],
                "adiabaticity_parameter": float(
                    eta_adiabatic[i]
                ),
                "phase_fraction": b["phase_fraction"],
                "delta_theta_basis1_over_initial":
                    float(theta1[i] / amp),
                "canonical_Q_basis1_over_initial":
                    float(q1[i] / amp),
            })

        print(f"\ng4 = {g4:.1e}")
        print(
            "  m_theta/H: {:.6e} -> {:.6e}".format(
                angular_ratio[0], angular_ratio[-1]
            )
        )
        print(
            "  min/max m_s^2/H^2: {:.6e} / {:.6e}".format(
                np.min(entropy_mass), np.max(entropy_mass)
            )
        )
        print(
            "  theta final / initial = {:.8e}".format(
                theta1[-1] / amp
            )
        )
        print(
            "  canonical Q final / initial = {:.8e}".format(
                q1[-1] / amp
            )
        )
        print(
            "  Q=f*delta_theta relative residual = {:.3e}".format(
                identity_relative
            )
        )

        if n_cross is None:
            print("  m_theta/H does not cross below one in this window.")
        else:
            print(
                "  first m_theta/H <= 1 at N = {:.8f}".format(
                    n_cross
                )
            )

    out = Path("research/data")
    out.mkdir(parents=True, exist_ok=True)

    outputs = [
        (
            "radion_wilson_transverse_stability_profile_2026-12-12.csv",
            profile_rows,
        ),
        (
            "radion_wilson_transverse_stability_summary_2026-12-12.csv",
            summary_rows,
        ),
    ]

    for filename, rows in outputs:
        path = out / filename

        with path.open("w", encoding="utf-8", newline="") as f:
            writer = csv.DictWriter(
                f,
                fieldnames=list(rows[0].keys()),
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(rows)

        print(f"CSV written: {path}")

    print("\nPASS: direct angular perturbation integration.")
    print("PASS: independent canonical entropy-mode integration.")
    print("PASS: Q_s = f_theta * delta_theta consistency.")
    print(
        "SCOPE: linear superhorizon perturbations around theta=pi; "
        "no radiation perturbations or full CMB modes."
    )


if __name__ == "__main__":
    main()
