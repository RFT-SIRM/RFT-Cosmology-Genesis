import csv
import importlib.util
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

script = Path("research/radion_wilson_twofield_nonlinear_2026-12-13.py")
spec = importlib.util.spec_from_file_location("nonlinear", script)
nl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nl)

frw = nl.frw
background, x_lower, x_upper, u_lower, u_upper = nl.st.prepare_background()

N0 = float(background["solution"].sol(u_lower)[3])
N_old = float(background["solution"].sol(u_upper)[3])

U_upper = float(frw.potential_data(x_upper, nl.R)[0])

x_zero = brentq(
    lambda x: float(frw.potential_data(x, nl.R)[0]),
    x_upper,
    600.0,
    xtol=1e-12,
    rtol=1e-13,
)
u_zero = math.log(x_zero)

print("========== EXTENDED BACKGROUND ==========")
print(f"r = {nl.R}")
print(f"old x upper = {x_upper:.12f}")
print(f"U at old upper = {U_upper:.12e}")
print(f"first zero x = {x_zero:.12f}")
print(f"zero / old upper = {x_zero/x_upper:.9f}")
print(f"additional ln(x) = {u_zero-u_upper:.9f}")
print(f"old endpoint N = {N_old:.9f}")


def regular_rhs(N, state, g4):
    u, theta, X, Z, omega_r, logH = state

    x = math.exp(u)
    H = math.exp(logH)
    H2 = H * H
    f = nl.M / (g4 * x)

    U, Ux, Utheta = nl.potential_bundle(x, theta)

    V = nl.SCALE * U / x**6
    Vchi = (
        nl.BETA * nl.SCALE
        * (x * Ux - 6.0 * U)
        / (nl.M4 * x**6)
    )
    Vtheta = nl.SCALE * Utheta / x**6

    epsilon_h = 3.0 * (X * X + Z * Z) + 2.0 * omega_r

    Xprime = (
        -(3.0 - epsilon_h) * X
        - 2.0 * Z * Z
        - Vchi / (nl.SQRT6 * nl.M4 * H2)
    )

    Zprime = (
        -(3.0 - epsilon_h) * Z
        + 2.0 * X * Z
        - Vtheta / (nl.SQRT6 * nl.M4 * f * H2)
    )

    theta_prime = nl.SQRT6 * nl.M4 * Z / f
    omega_prime = omega_r * (-4.0 + 2.0 * epsilon_h)
    logH_prime = -epsilon_h

    return [
        2.0 * X,
        theta_prime,
        Xprime,
        Zprime,
        omega_prime,
        logH_prime,
    ]


def friedmann_residual(state, g4):
    u, theta, X, Z, omega_r, logH = state

    x = math.exp(float(u))
    H = math.exp(float(logH))
    U = nl.potential_value(x, float(theta))
    V = nl.SCALE * U / x**6

    y2 = V / (3.0 * nl.M4**2 * H**2)

    return X * X + Z * Z + omega_r + y2 - 1.0, y2, V, H


def integrate_case(g4, delta0, speed0):
    initial5, initial_data = nl.make_initial_conditions(
        math.pi + delta0,
        speed0,
        g4,
        background,
        u_lower,
    )

    initial = np.array([
        *initial5,
        math.log(initial_data["H_initial"]),
    ], dtype=float)

    def old_window_event(N, state):
        return state[0] - u_upper

    old_window_event.direction = 1
    old_window_event.terminal = False

    def zero_event(N, state):
        return state[0] - u_zero

    zero_event.direction = 1
    zero_event.terminal = True

    result = solve_ivp(
        lambda N, y: regular_rhs(N, y, g4),
        (N0, N0 + 20.0),
        initial,
        method="DOP853",
        rtol=2e-10,
        atol=2e-12,
        max_step=0.005,
        dense_output=True,
        events=(old_window_event, zero_event),
    )

    if not result.success:
        raise RuntimeError(
            f"Integration failed for g4={g4}, delta={delta0}, "
            f"speed={speed0}: {result.message}"
        )

    reached_zero = len(result.t_events[1]) > 0
    reached_old = len(result.t_events[0]) > 0

    if not reached_zero:
        return {
            "g4": g4,
            "initial_delta_theta": delta0,
            "initial_speed_ratio": speed0,
            "status": "zero_not_reached",
            "N_last": float(result.t[-1]),
            "x_last": math.exp(float(result.y[0, -1])),
            "minimum_H": float(np.min(np.exp(result.y[5]))),
            "solver_message": result.message,
        }

    Nz = float(result.t_events[1][0])
    state_z = result.y_events[1][0]

    closure_values = []
    for i in range(result.y.shape[1]):
        residual, _, _, _ = friedmann_residual(
            result.y[:, i], g4
        )
        closure_values.append(abs(residual))

    residual_z, y2_z, V_z, H_z = friedmann_residual(state_z, g4)
    closure_max = max(
        max(closure_values),
        abs(residual_z),
    )

    uz, thetaz, Xz, Zz, omegaz, logHz = state_z
    xz = math.exp(float(uz))
    fz = nl.M / (g4 * xz)

    rho_r_z = 3.0 * nl.M4**2 * H_z**2 * omegaz
    kinetic_z = 3.0 * nl.M4**2 * H_z**2 * (
        Xz * Xz + Zz * Zz
    )

    barrier_zero = (
        nl.series_fast(xz, 0.0)[0]
        - nl.series_fast(xz, math.pi)[0]
    )

    delta_V_zero = nl.SCALE * barrier_zero / xz**6

    row = {
        "g4": g4,
        "initial_delta_theta": delta0,
        "initial_speed_ratio": speed0,
        "status": "reached_first_zero",
        "N_at_zero": Nz,
        "additional_N_after_old_endpoint": Nz - N_old,
        "x_at_zero": xz,
        "U_at_zero": nl.potential_value(xz, float(thetaz)),
        "V_at_zero_GeV4": V_z,
        "H_at_zero_GeV": H_z,
        "X_at_zero": float(Xz),
        "Z_at_zero": float(Zz),
        "Omega_r_at_zero": float(omegaz),
        "Y2_at_zero": float(y2_z),
        "theta_at_zero_unwrapped": float(thetaz),
        "theta_at_zero_wrapped": float(thetaz % (2.0 * math.pi)),
        "rho_r_at_zero_GeV4": float(rho_r_z),
        "kinetic_density_at_zero_GeV4": float(kinetic_z),
        "friedmann_max_abs_residual": float(closure_max),
        "minimum_H_GeV": float(np.min(np.exp(result.y[5]))),
        "phase_barrier_delta_U_at_zero": float(barrier_zero),
        "phase_barrier_delta_V_at_zero_GeV4": float(delta_V_zero),
        "f_theta_over_M4_at_zero": float(fz / nl.M4),
        "old_window_crossed": bool(reached_old),
        "old_window_N": (
            float(result.t_events[0][0])
            if reached_old else float("nan")
        ),
    }

    if closure_max > 2e-6:
        raise ArithmeticError(
            f"Friedmann constraint drift too large: {closure_max}"
        )

    if H_z <= 0.0 or not math.isfinite(H_z):
        raise ArithmeticError("H is not finite and positive at the zero.")

    if abs(xz - x_zero) > 2e-7:
        raise ArithmeticError("Zero-crossing event does not match root.")

    if reached_old and delta0 == 0.0 and speed0 == 0.0:
        N_old_new = float(result.t_events[0][0])
        state_old = result.y_events[0][0]

        ref = background["solution"].sol(u_upper)
        Xref, Yref, Oref, Nref = map(float, ref)

        Xn, Zn, On = map(float, (
            state_old[2],
            state_old[3],
            state_old[4],
        ))
        Y2n = 1.0 - Xn * Xn - Zn * Zn - On

        Uref = float(frw.potential_data(x_upper, nl.R)[0])
        Vref = nl.SCALE * Uref / x_upper**6
        Href = math.sqrt(
            Vref / (3.0 * nl.M4**2 * Yref**2)
        )
        Hnew = math.exp(float(state_old[5]))

        baseline_error = max(
            abs(N_old_new - Nref),
            abs(Xn - Xref),
            abs(math.sqrt(Y2n) - Yref),
            abs(On - Oref),
            abs(Hnew - Href) / Href,
        )

        row["old_window_baseline_max_relative_error"] = baseline_error

        print(
            f"  baseline old-window reproduction error = "
            f"{baseline_error:.6e}"
        )

        if baseline_error > 3e-6:
            raise ArithmeticError(
                "Regular physical system failed to reproduce old FRW solution."
            )

    return row


def main():
    cases = []

    for g4 in (1e-8, math.sqrt(1e-15), 1e-7):
        cases.extend([
            (g4, 0.0, 0.0),
            (g4, math.pi / 4.0, 0.0),
            (g4, math.pi / 2.0, 0.0),
            (g4, 0.0, 0.01),
        ])

    rows = []

    for g4, delta0, speed0 in cases:
        print(
            f"\nCASE g4={g4:.8e} "
            f"delta0={delta0:+.6f} speed0={speed0:+.5f}"
        )

        row = integrate_case(g4, delta0, speed0)
        rows.append(row)

        print(f"  status = {row['status']}")

        if row["status"] == "reached_first_zero":
            print(f"  N at zero = {row['N_at_zero']:.9f}")
            print(f"  x at zero = {row['x_at_zero']:.9f}")
            print(f"  H at zero = {row['H_at_zero_GeV']:.9e} GeV")
            print(f"  Y^2 at zero = {row['Y2_at_zero']:+.6e}")
            print(
                f"  Friedmann residual = "
                f"{row['friedmann_max_abs_residual']:.6e}"
            )
            print(
                f"  phase at zero = "
                f"{row['theta_at_zero_wrapped']:.9f} rad"
            )

    out = Path(
        "research/data/"
        "radion_wilson_twofield_zero_crossing_2026-12-13.csv"
    )

    fields = sorted({
        key for row in rows for key in row.keys()
    })

    with out.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    print("\n========== SUMMARY ==========")
    completed = [
        row for row in rows
        if row["status"] == "reached_first_zero"
    ]
    print(f"reached first zero = {len(completed)}/{len(rows)}")

    if completed:
        print(
            "N at zero range = "
            f"{min(r['N_at_zero'] for r in completed):.9f} .. "
            f"{max(r['N_at_zero'] for r in completed):.9f}"
        )
        print(
            "maximum Friedmann residual = "
            f"{max(r['friedmann_max_abs_residual'] for r in completed):.6e}"
        )
        print(
            "H at zero range [GeV] = "
            f"{min(r['H_at_zero_GeV'] for r in completed):.6e} .. "
            f"{max(r['H_at_zero_GeV'] for r in completed):.6e}"
        )

    print(f"\nCSV written: {out}")
    print("SCOPE: regular homogeneous two-field evolution up to the first radion-potential zero.")
    print("No post-zero continuation is claimed.")


if __name__ == "__main__":
    main()
