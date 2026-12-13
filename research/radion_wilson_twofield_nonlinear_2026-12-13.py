import csv
import importlib.util
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

stability_path = Path(
    "research/radion_wilson_transverse_stability_2026-12-12.py"
)
spec = importlib.util.spec_from_file_location("stability", stability_path)
st = importlib.util.module_from_spec(spec)
spec.loader.exec_module(st)

frw = st.frw
R = st.R
M4 = frw.M4
M = frw.M_CHARGED
SCALE = frw.POTENTIAL_SCALE
BETA = math.sqrt(2.0 / 3.0)
SQRT32 = math.sqrt(3.0 / 2.0)
SQRT6 = math.sqrt(6.0)
TWO_PI = 2.0 * math.pi


def series_fast(x, theta):
    if x <= 0.0:
        raise ValueError("Series argument must be positive.")

    theta = math.remainder(theta, TWO_PI)
    nmax = max(64, math.ceil(45.0 / x))
    n = np.arange(1, nmax + 1, dtype=float)
    y = n * x
    exponential = np.exp(-y)
    cosine = np.cos(n * theta)
    sine = np.sin(n * theta)

    an = (
        exponential
        * (1.0 + y + y * y / 3.0)
        / n**5
    )

    p = float(np.sum(an * cosine))
    px = float(np.sum(
        -x * (1.0 + y) * exponential * cosine / (3.0 * n**3)
    ))
    pxx = float(np.sum(
        (y * y - y - 1.0) * exponential * cosine / (3.0 * n**3)
    ))
    ptheta = float(np.sum(-n * an * sine))
    pthetatheta = float(np.sum(-n * n * an * cosine))

    if abs(math.sin(theta)) < 1e-14:
        ptheta = 0.0

    return p, px, pxx, ptheta, pthetatheta


def potential_bundle(x, theta):
    charged = series_fast(x, theta)
    neutral = series_fast(R * x, 0.0)

    u = -2.0 * frw.ZETA5 + charged[0] + 4.0 * neutral[0]
    ux = charged[1] + 4.0 * R * neutral[1]
    utheta = charged[3]

    return u, ux, utheta


def potential_value(x, theta):
    return potential_bundle(x, theta)[0]


def field_slopes(x, theta, g4):
    u, ux, utheta = potential_bundle(x, theta)

    if u <= 0.0:
        raise ArithmeticError("Potential left the positive branch.")

    w = u / x**6
    wx = ux / x**6 - 6.0 * u / x**7

    if w <= 0.0:
        raise ArithmeticError("Radion potential is non-positive.")

    f = M / (g4 * x)
    lambda_chi = -BETA * x * wx / w
    lambda_theta = -M4 * utheta / (f * u)

    return lambda_chi, lambda_theta, u, f


def twofield_rhs(N, state, g4):
    u, theta, X, Z, omega_r = state
    x = math.exp(u)

    lambda_chi, lambda_theta, u_potential, f = field_slopes(
        x, theta, g4
    )

    y2 = 1.0 - X * X - Z * Z - omega_r

    if y2 <= 0.0:
        raise ArithmeticError(
            f"Friedmann constraint lost its positive-potential branch: "
            f"N={N}, Y^2={y2}"
        )

    epsilon_h = 3.0 * (X * X + Z * Z) + 2.0 * omega_r

    Xprime = (
        -3.0 * X
        - 2.0 * Z * Z
        + SQRT32 * lambda_chi * y2
        + epsilon_h * X
    )

    Zprime = (
        -3.0 * Z
        + 2.0 * X * Z
        + SQRT32 * lambda_theta * y2
        + epsilon_h * Z
    )

    omega_prime = omega_r * (-4.0 + 2.0 * epsilon_h)
    theta_prime = SQRT6 * M4 * Z / f

    return [
        2.0 * X,
        theta_prime,
        Xprime,
        Zprime,
        omega_prime,
    ]


def make_initial_conditions(
    theta0,
    canonical_speed_ratio,
    g4,
    background,
    u0,
):
    base = background["solution"].sol(u0)
    Xbase = float(base[0])
    Ybase = float(base[1])
    omega_base = float(base[2])

    x0 = math.exp(u0)
    u_base = potential_value(x0, math.pi)
    V_base = SCALE * u_base / x0**6

    H_base = math.sqrt(
        V_base / (3.0 * M4 * M4 * Ybase * Ybase)
    )

    chi_dot_base = SQRT6 * M4 * H_base * Xbase
    rho_r_base = 3.0 * M4 * M4 * H_base * H_base * omega_base

    angular_canonical_velocity = (
        SQRT6 * M4 * H_base * canonical_speed_ratio
    )

    u_initial = potential_value(x0, theta0)
    V_initial = SCALE * u_initial / x0**6

    if V_initial <= 0.0:
        raise ArithmeticError("Initial angular potential is non-positive.")

    H_initial_sq = (
        0.5 * chi_dot_base**2
        + 0.5 * angular_canonical_velocity**2
        + V_initial
        + rho_r_base
    ) / (3.0 * M4 * M4)

    if H_initial_sq <= 0.0:
        raise ArithmeticError("Initial Hubble parameter is not real.")

    H_initial = math.sqrt(H_initial_sq)

    X_initial = chi_dot_base / (SQRT6 * M4 * H_initial)
    Z_initial = angular_canonical_velocity / (SQRT6 * M4 * H_initial)
    omega_initial = rho_r_base / (3.0 * M4 * M4 * H_initial_sq)
    Y2_initial = V_initial / (3.0 * M4 * M4 * H_initial_sq)

    closure = (
        X_initial * X_initial
        + Z_initial * Z_initial
        + omega_initial
        + Y2_initial
    )

    if Y2_initial <= 0.0 or abs(closure - 1.0) > 2e-12:
        raise ArithmeticError(
            f"Initial Friedmann constraint failed: {closure}"
        )

    return np.array([
        u0,
        theta0,
        X_initial,
        Z_initial,
        omega_initial,
    ]), {
        "H_base": H_base,
        "H_initial": H_initial,
        "X_initial": X_initial,
        "Z_initial": Z_initial,
        "Omega_r_initial": omega_initial,
        "Y2_initial": Y2_initial,
        "chi_dot_preserved": chi_dot_base,
        "rho_r_preserved": rho_r_base,
    }


def check_series_source(x, theta):
    fast = series_fast(x, theta)
    reference = frw.series_bundle(x, theta)

    for fast_index, source_index in (
        (0, 0),
        (1, 1),
        (2, 2),
        (4, 3),
    ):
        a = fast[fast_index]
        b = float(reference[source_index])
        tolerance = 3e-13 * max(1.0, abs(b))

        if abs(a - b) > tolerance:
            raise ArithmeticError(
                f"Vectorized series mismatch: x={x}, theta={theta}, "
                f"component={source_index}, difference={a-b}"
            )


def derivative_checks(x0, x1):
    x_values = (x0, math.sqrt(x0 * x1), x1)

    for x in x_values:
        check_series_source(x, math.pi)
        check_series_source(x, 0.73)

        check_series_source(R * x, 0.0)

        source = frw.potential_data(x, R)
        reconstructed = potential_bundle(x, math.pi)

        for got, expected in zip(
            (reconstructed[0], reconstructed[1]),
            (source[0], source[1]),
        ):
            if abs(got - expected) > 3e-13 * max(1.0, abs(expected)):
                raise ArithmeticError(
                    f"Potential reconstruction mismatch at x={x}"
                )

    for x in (x0, math.sqrt(x0 * x1)):
        theta = 0.73
        h = 1e-5 * x

        ux = potential_bundle(x, theta)[1]
        ux_fd = (
            potential_value(x + h, theta)
            - potential_value(x - h, theta)
        ) / (2.0 * h)

        rel_x = abs(ux - ux_fd) / max(abs(ux), 1e-12)

        if rel_x > 3e-6:
            raise ArithmeticError(
                f"Radial derivative finite-difference check failed: {rel_x}"
            )

    theta = 0.73
    htheta = 1e-5
    ut = potential_bundle(x0, theta)[2]
    ut_fd = (
        potential_value(x0, theta + htheta)
        - potential_value(x0, theta - htheta)
    ) / (2.0 * htheta)

    rel_theta = abs(ut - ut_fd) / max(abs(ut), 1e-12)

    if rel_theta > 3e-6:
        raise ArithmeticError(
            f"Angular derivative finite-difference check failed: {rel_theta}"
        )

    if potential_bundle(x0, math.pi)[2] != 0.0:
        raise ArithmeticError("Reflection symmetry at theta=pi failed.")

    print("PASS: vectorized series agrees with source series_bundle().")
    print("PASS: U and Ux reproduce potential_data().")
    print(f"PASS: radial derivative finite difference, relative error={rel_x:.3e}.")
    print(f"PASS: angular derivative finite difference, relative error={rel_theta:.3e}.")
    print("PASS: exact reflection-symmetric angular derivative at theta=pi.")


def baseline_reproduction(background, u0, u1, g4):
    base0 = background["solution"].sol(u0)
    N0 = float(base0[3])
    N1 = float(background["solution"].sol(u1)[3])

    initial, _ = make_initial_conditions(
        math.pi, 0.0, g4, background, u0
    )

    times = np.linspace(N0, N1, 601)

    result = solve_ivp(
        lambda N, y: twofield_rhs(N, y, g4),
        (N0, N1),
        initial,
        method="DOP853",
        t_eval=times,
        rtol=2e-10,
        atol=2e-12,
        max_step=0.01,
    )

    if not result.success or len(result.t) != len(times):
        raise RuntimeError(
            f"Two-field baseline integration failed: {result.message}"
        )

    errors = {
        "N": 0.0,
        "X": 0.0,
        "Y": 0.0,
        "Omega_r": 0.0,
        "theta": float(np.max(np.abs(result.y[1] - math.pi))),
        "Z": float(np.max(np.abs(result.y[3]))),
    }

    for i, t in enumerate(result.t):
        u = float(result.y[0, i])
        u_eval = min(max(u, u0), u1)
        ref = background["solution"].sol(u_eval)

        X = float(result.y[2, i])
        Z = float(result.y[3, i])
        omega = float(result.y[4, i])
        y2 = 1.0 - X * X - Z * Z - omega

        if y2 <= 0.0:
            raise ArithmeticError("Baseline two-field Y^2 became non-positive.")

        Y = math.sqrt(y2)

        errors["N"] = max(errors["N"], abs(float(ref[3]) - float(t)))
        errors["X"] = max(errors["X"], abs(X - float(ref[0])))
        errors["Y"] = max(errors["Y"], abs(Y - float(ref[1])))
        errors["Omega_r"] = max(
            errors["Omega_r"], abs(omega - float(ref[2]))
        )

    print("\n========== ONE-FIELD LIMIT CONTROL ==========")
    for name, value in errors.items():
        print(f"max {name} residual = {value:.6e}")

    if max(errors.values()) > 3e-6:
        raise ArithmeticError(
            "Two-field theta=pi limit does not reproduce the existing FRW solution."
        )

    print("PASS: theta=pi, Z=0 reproduces the existing FRW background.")
    return N0, N1


def wrap_phase_difference(theta):
    return math.atan2(
        math.sin(theta - math.pi),
        math.cos(theta - math.pi),
    )


def run_scan(background, u0, N0, N1):
    angle_offsets = np.linspace(-math.pi, math.pi, 9)[:-1]
    speed_ratios = (-0.02, -0.01, 0.0, 0.01, 0.02)
    couplings = (1e-8, math.sqrt(1e-15), 1e-7)

    times = np.linspace(N0, N1, 401)
    rows = []

    for g4 in couplings:
        print(f"\n========== NONLINEAR SCAN g4={g4:.8e} ==========")

        for delta0 in angle_offsets:
            theta0 = math.pi + float(delta0)

            for speed_ratio in speed_ratios:
                row = {
                    "g4": float(g4),
                    "initial_delta_theta": float(delta0),
                    "initial_theta": float(theta0),
                    "initial_canonical_speed_ratio": float(speed_ratio),
                }

                try:
                    initial, initial_data = make_initial_conditions(
                        theta0,
                        float(speed_ratio),
                        float(g4),
                        background,
                        u0,
                    )

                    result = solve_ivp(
                        lambda N, y: twofield_rhs(N, y, g4),
                        (N0, N1),
                        initial,
                        method="DOP853",
                        t_eval=times,
                        rtol=2e-8,
                        atol=2e-10,
                        max_step=0.015,
                    )

                    row["solver_success"] = bool(result.success)
                    row["solver_message"] = result.message
                    row["N_final"] = float(result.t[-1])

                    if not result.success or len(result.t) != len(times):
                        row["status"] = "integration_incomplete"
                        rows.append(row)
                        continue

                    u = result.y[0]
                    theta = result.y[1]
                    X = result.y[2]
                    Z = result.y[3]
                    omega = result.y[4]

                    y2 = 1.0 - X * X - Z * Z - omega

                    if np.min(y2) <= 0.0:
                        row["status"] = "left_positive_Y_branch"
                        rows.append(row)
                        continue

                    xf = math.exp(float(u[-1]))
                    thetaf = float(theta[-1])
                    deltaf = wrap_phase_difference(thetaf)
                    ff = M / (g4 * xf)
                    theta_prime_final = SQRT6 * M4 * float(Z[-1]) / ff

                    U_final = potential_value(xf, thetaf)
                    U_zero = potential_value(xf, 0.0)
                    U_pi = potential_value(xf, math.pi)

                    barrier_ratio = (
                        (U_zero - U_pi) / U_pi
                        if U_pi > 0.0 else float("nan")
                    )

                    row.update({
                        "status": "completed",
                        "x_final": xf,
                        "theta_final_unwrapped": thetaf,
                        "theta_final_wrapped": thetaf % TWO_PI,
                        "final_delta_to_pi": deltaf,
                        "phase_turns": (thetaf - theta0) / TWO_PI,
                        "Z_initial": float(initial[3]),
                        "Z_final": float(Z[-1]),
                        "max_abs_Z": float(np.max(np.abs(Z))),
                        "theta_prime_final": theta_prime_final,
                        "Omega_r_final": float(omega[-1]),
                        "X_final": float(X[-1]),
                        "Y2_final": float(y2[-1]),
                        "min_Y2": float(np.min(y2)),
                        "U_final": float(U_final),
                        "phase_barrier_ratio_final": float(barrier_ratio),
                        "H_initial_over_H_base": (
                            initial_data["H_initial"] / initial_data["H_base"]
                        ),
                    })

                except Exception as exc:
                    row["status"] = "exception"
                    row["error"] = repr(exc)

                rows.append(row)

                print(
                    f"delta0={delta0:+.3f} "
                    f"v0={speed_ratio:+.3f} "
                    f"status={row['status']} "
                    f"delta_final={row.get('final_delta_to_pi', float('nan')):+.5f} "
                    f"Z_final={row.get('Z_final', float('nan')):+.3e}"
                )

    return rows


def main():
    background, x0, x1, u0, u1 = st.prepare_background()

    print("========== BACKGROUND ==========")
    print(f"r = {R}")
    print(f"x interval = {x0:.12f} .. {x1:.12f}")
    print(f"N duration = {background['N_end']:.12f}")

    derivative_checks(x0, x1)

    g4_control = 1e-8
    N0, N1 = baseline_reproduction(
        background, u0, u1, g4_control
    )

    rows = run_scan(background, u0, N0, N1)

    out = Path(
        "research/data/"
        "radion_wilson_nonlinear_initial_scan_2026-12-13.csv"
    )

    fieldnames = sorted({
        key
        for row in rows
        for key in row.keys()
    })

    with out.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=fieldnames,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    print("\n========== SCAN SUMMARY ==========")

    for g4 in (1e-8, math.sqrt(1e-15), 1e-7):
        subset = [
            row for row in rows
            if row["g4"] == float(g4)
        ]
        completed = [
            row for row in subset
            if row.get("status") == "completed"
        ]
        failed = len(subset) - len(completed)

        print(
            f"g4={g4:.8e} "
            f"completed={len(completed)}/{len(subset)} "
            f"failed={failed}"
        )

        if completed:
            offsets = [
                row["final_delta_to_pi"]
                for row in completed
            ]
            print(
                f"  final wrapped offset range = "
                f"{min(offsets):+.6f} .. {max(offsets):+.6f} rad"
            )

    print(f"\nCSV written: {out}")
    print("SCOPE: finite-time homogeneous two-field FRW scan.")
    print("No asymptotic basin claim is made by this finite-interval scan.")


if __name__ == "__main__":
    main()
