import csv
import importlib.util
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

path = Path("research/radion_wilson_twofield_nonlinear_2026-12-13.py")
spec = importlib.util.spec_from_file_location("nonlinear", path)
nl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nl)

frw = nl.frw
R = nl.R
M4 = nl.M4
SCALE = nl.SCALE
BETA = nl.BETA
SQRT6 = nl.SQRT6

background, x_lower, x_upper, u_lower, u_upper = nl.st.prepare_background()

N0 = float(background["solution"].sol(u_lower)[3])
N_old = float(background["solution"].sol(u_upper)[3])

base = background["solution"].sol(u_lower)
X_base, Y_base, omega_base = map(float, base[:3])

V_base = SCALE * nl.potential_value(x_lower, math.pi) / x_lower**6
H_ref = math.sqrt(V_base / (3.0 * M4**2 * Y_base**2))

x_zero = brentq(
    lambda x: float(frw.potential_data(x, R)[0]),
    x_upper,
    600.0,
    xtol=1e-12,
    rtol=1e-13,
)

u_zero = math.log(x_zero)

print("========== PHYSICAL NORMALIZATION ==========")
print(f"r = {R}")
print(f"x initial = {x_lower:.12f}")
print(f"old endpoint x = {x_upper:.12f}")
print(f"first zero x at theta=pi = {x_zero:.12f}")
print(f"H_ref = {H_ref:.12e} GeV")
print(f"baseline X = {X_base:.12e}")
print(f"baseline Omega_r = {omega_base:.12e}")
print(f"old endpoint N = {N_old:.12f}")


def physical_state_data(state, g4):
    u, theta, q, p, radiation = map(float, state)

    x = math.exp(u)
    f = nl.M / (g4 * x)

    U, Ux, Utheta = nl.potential_bundle(x, theta)

    V = SCALE * U / x**6
    Vchi = (
        BETA * SCALE
        * (x * Ux - 6.0 * U)
        / (M4 * x**6)
    )
    Vtheta = SCALE * Utheta / x**6

    v = V / (3.0 * M4**2 * H_ref**2)
    h2 = q*q + p*p + radiation + v

    if not math.isfinite(h2) or h2 <= 0.0:
        raise ArithmeticError(
            f"H^2 became non-positive: x={x}, theta={theta}, h2={h2}"
        )

    h = math.sqrt(h2)

    return {
        "x": x,
        "f": f,
        "U": U,
        "V": V,
        "Vchi": Vchi,
        "Vtheta": Vtheta,
        "v": v,
        "h": h,
        "h2": h2,
        "H": H_ref * h,
        "X": q / h,
        "Z": p / h,
        "Omega_r": radiation / h2,
        "Y2": v / h2,
        "epsilon_H": (
            3.0 * (q*q + p*p) + 2.0 * radiation
        ) / h2,
    }


def physical_rhs(N, state, g4):
    data = physical_state_data(state, g4)

    u, theta, q, p, radiation = map(float, state)
    x = data["x"]
    f = data["f"]
    h = data["h"]

    Vchi = data["Vchi"]
    Vtheta = data["Vtheta"]

    qprime = (
        -3.0 * q
        - 2.0 * p*p / h
        - Vchi / (SQRT6 * M4 * H_ref**2 * h)
    )

    pprime = (
        -3.0 * p
        + 2.0 * q * p / h
        - Vtheta / (SQRT6 * M4 * f * H_ref**2 * h)
    )

    uprime = 2.0 * q / h
    thetaprime = SQRT6 * M4 * p / (f * h)
    radiation_prime = -4.0 * radiation

    return [
        uprime,
        thetaprime,
        qprime,
        pprime,
        radiation_prime,
    ]


def raychaudhuri_residual(state, g4):
    u, theta, q, p, radiation = map(float, state)
    data = physical_state_data(state, g4)

    rhs = physical_rhs(0.0, state, g4)
    qprime = rhs[2]
    pprime = rhs[3]
    radiation_prime = rhs[4]

    h = data["h"]
    Vchi = data["Vchi"]
    Vtheta = data["Vtheta"]
    f = data["f"]

    vprime = (
        SQRT6 * M4
        * (q * Vchi + p * Vtheta / f)
        / (3.0 * M4**2 * H_ref**2 * h)
    )

    h2prime_from_energy = (
        2.0 * q * qprime
        + 2.0 * p * pprime
        + radiation_prime
        + vprime
    )

    epsilon = data["epsilon_H"]
    h2prime_raychaudhuri = -2.0 * epsilon * data["h2"]

    scale = max(
        abs(h2prime_from_energy),
        abs(h2prime_raychaudhuri),
        1e-30,
    )

    return abs(
        h2prime_from_energy - h2prime_raychaudhuri
    ) / scale


def make_initial_state(theta0, speed_ratio):
    q0 = X_base
    p0 = float(speed_ratio)
    radiation0 = omega_base

    initial = np.array([
        u_lower,
        theta0,
        q0,
        p0,
        radiation0,
    ], dtype=float)

    data = physical_state_data(initial, 1e-8)

    return initial, data


def integrate_case(g4, delta0, speed_ratio):
    theta0 = math.pi + delta0
    initial, initial_data = make_initial_state(
        theta0, speed_ratio
    )

    def zero_event(N, state):
        return float(
            nl.potential_value(
                math.exp(float(state[0])),
                float(state[1]),
            )
        )

    zero_event.direction = -1
    zero_event.terminal = True

    result = solve_ivp(
        lambda N, state: physical_rhs(N, state, g4),
        (N0, N0 + 20.0),
        initial,
        method="DOP853",
        rtol=2e-10,
        atol=2e-12,
        max_step=0.002,
        dense_output=True,
        events=zero_event,
    )

    if not result.success:
        raise RuntimeError(
            f"Integration failed: {result.message}"
        )

    reached_zero = len(result.t_events[0]) > 0

    if not reached_zero:
        final = result.y[:, -1]
        data = physical_state_data(final, g4)

        return {
            "g4": g4,
            "initial_delta_theta": delta0,
            "initial_speed_ratio": speed_ratio,
            "status": "zero_not_reached",
            "N_last": float(result.t[-1]),
            "x_last": data["x"],
            "H_last_GeV": data["H"],
        }

    Nz = float(result.t_events[0][0])
    state_z = result.y_events[0][0]
    data_z = physical_state_data(state_z, g4)

    sample_times = np.linspace(N0, Nz, 1001)
    ray_errors = []
    minimum_h2 = float("inf")

    for N in sample_times:
        state = result.sol(float(N))
        data = physical_state_data(state, g4)
        ray_errors.append(raychaudhuri_residual(state, g4))
        minimum_h2 = min(minimum_h2, data["h2"])

    ray_errors.append(raychaudhuri_residual(state_z, g4))

    closure_residuals = []
    for N in sample_times:
        state = result.sol(float(N))
        item = physical_state_data(state, g4)

        closure = (
            item["X"]**2
            + item["Z"]**2
            + item["Omega_r"]
            + item["Y2"]
            - 1.0
        )
        closure_residuals.append(abs(closure))

    row = {
        "g4": g4,
        "initial_delta_theta": delta0,
        "initial_speed_ratio": speed_ratio,
        "status": "reached_first_zero",
        "N_at_zero": Nz,
        "additional_N_after_old_endpoint": Nz - N_old,
        "x_at_zero": data_z["x"],
        "U_at_zero": data_z["U"],
        "H_at_zero_GeV": data_z["H"],
        "h2_at_zero": data_z["h2"],
        "X_at_zero": data_z["X"],
        "Z_at_zero": data_z["Z"],
        "Omega_r_at_zero": data_z["Omega_r"],
        "Y2_at_zero": data_z["Y2"],
        "theta_at_zero_unwrapped": float(state_z[1]),
        "theta_at_zero_wrapped": float(state_z[1] % (2.0 * math.pi)),
        "f_over_M4_at_zero": data_z["f"] / M4,
        "minimum_h2": minimum_h2,
        "max_raychaudhuri_relative_residual": max(ray_errors),
        "max_friedmann_closure_residual": max(closure_residuals),
        "solver_steps": len(result.t),
    }

    if data_z["H"] <= 0.0:
        raise ArithmeticError("H is not positive at the potential zero.")

    if abs(data_z["x"] - x_zero) > 2e-6:
        raise ArithmeticError(
            f"Unexpected zero location: {data_z['x']} vs {x_zero}"
        )

    if max(ray_errors) > 2e-7:
        raise ArithmeticError(
            f"Raychaudhuri consistency failed: {max(ray_errors)}"
        )

    if max(closure_residuals) > 2e-12:
        raise ArithmeticError("Algebraic Friedmann closure failed.")

    if delta0 == 0.0 and speed_ratio == 0.0:
        state_old = result.sol(N_old)
        data_old = physical_state_data(state_old, g4)

        reference = background["solution"].sol(u_upper)
        X_ref, Y_ref, omega_ref = map(float, reference[:3])

        H_ref_old = math.sqrt(
            SCALE * nl.potential_value(x_upper, math.pi)
            / (x_upper**6 * 3.0 * M4**2 * Y_ref**2)
        )

        baseline_error = max(
            abs(float(state_old[0]) - u_upper),
            abs(data_old["X"] - X_ref),
            abs(math.sqrt(data_old["Y2"]) - Y_ref),
            abs(data_old["Omega_r"] - omega_ref),
            abs(data_old["H"] - H_ref_old) / H_ref_old,
        )

        row["old_window_baseline_max_error"] = baseline_error

        print(
            f"  old-window baseline maximum error = "
            f"{baseline_error:.6e}"
        )

        if baseline_error > 3e-6:
            raise ArithmeticError(
                "Physical variables failed to reproduce old FRW background."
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

    for g4, delta0, speed_ratio in cases:
        print(
            f"\nCASE g4={g4:.8e} "
            f"delta0={delta0:+.6f} "
            f"speed0={speed_ratio:+.5f}"
        )

        row = integrate_case(g4, delta0, speed_ratio)
        rows.append(row)

        print(f"  status = {row['status']}")

        if row["status"] == "reached_first_zero":
            print(f"  N at zero = {row['N_at_zero']:.12f}")
            print(f"  x at zero = {row['x_at_zero']:.12f}")
            print(f"  H at zero = {row['H_at_zero_GeV']:.12e} GeV")
            print(f"  Y^2 at zero = {row['Y2_at_zero']:.12e}")
            print(
                f"  max Raychaudhuri residual = "
                f"{row['max_raychaudhuri_relative_residual']:.6e}"
            )
            print(
                f"  max Friedmann closure residual = "
                f"{row['max_friedmann_closure_residual']:.6e}"
            )

    out = Path(
        "research/data/"
        "radion_wilson_twofield_zero_crossing_physical_2026-12-13.csv"
    )

    fields = sorted({key for row in rows for key in row})

    with out.open("w", encoding="utf-8", newline="") as f:
        writer = csv.DictWriter(
            f,
            fieldnames=fields,
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(rows)

    completed = [
        row for row in rows
        if row["status"] == "reached_first_zero"
    ]

    print("\n========== SUMMARY ==========")
    print(f"reached first zero = {len(completed)}/{len(rows)}")

    if completed:
        print(
            f"N at zero = "
            f"{min(r['N_at_zero'] for r in completed):.12f} .. "
            f"{max(r['N_at_zero'] for r in completed):.12f}"
        )
        print(
            f"H at zero [GeV] = "
            f"{min(r['H_at_zero_GeV'] for r in completed):.12e} .. "
            f"{max(r['H_at_zero_GeV'] for r in completed):.12e}"
        )
        print(
            f"maximum Raychaudhuri residual = "
            f"{max(r['max_raychaudhuri_relative_residual'] for r in completed):.6e}"
        )

    print(f"\nCSV written: {out}")
    print("PASS: H is reconstructed algebraically from the Friedmann constraint.")
    print("SCOPE: homogeneous two-field evolution up to the first potential zero.")
    print("No continuation beyond the first zero is claimed.")


if __name__ == "__main__":
    main()
