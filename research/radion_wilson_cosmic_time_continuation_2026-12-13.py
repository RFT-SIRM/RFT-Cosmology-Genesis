import csv
import importlib.util
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

source = Path("research/radion_wilson_twofield_nonlinear_2026-12-13.py")
spec = importlib.util.spec_from_file_location("nonlinear", source)
nl = importlib.util.module_from_spec(spec)
spec.loader.exec_module(nl)

frw = nl.frw
M4 = nl.M4
R = nl.R
SCALE = nl.SCALE
BETA = nl.BETA
SQRT6 = nl.SQRT6

background, x_lower, x_upper, u_lower, u_upper = nl.st.prepare_background()

base = background["solution"].sol(u_lower)
X_base, Y_base, omega_base = map(float, base[:3])

V_base = SCALE * nl.potential_value(x_lower, math.pi) / x_lower**6
H_ref = math.sqrt(V_base / (3.0 * M4**2 * Y_base**2))

N0 = float(base[3])
N_old = float(background["solution"].sol(u_upper)[3])

print("========== COSMIC-TIME NORMALIZATION ==========")
print(f"r = {R}")
print(f"H_ref = {H_ref:.15e} GeV")
print(f"x_initial = {x_lower:.12f}")
print(f"old FRW endpoint N = {N_old:.12f}")
print(f"baseline X_initial = {X_base:.12e}")
print(f"baseline Omega_r_initial = {omega_base:.12e}")


def physical_data(state, g4):
    u, theta, q, p, radiation, h, N = map(float, state)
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

    constraint = h*h - q*q - p*p - radiation - v

    return {
        "x": x,
        "f": f,
        "U": U,
        "V": V,
        "Vchi": Vchi,
        "Vtheta": Vtheta,
        "v": v,
        "h": h,
        "H": H_ref * h,
        "q": q,
        "p": p,
        "radiation": radiation,
        "N": N,
        "constraint": constraint,
        "X": q / h if h != 0 else float("nan"),
        "Z": p / h if h != 0 else float("nan"),
        "Omega_r": radiation / (h*h) if h != 0 else float("nan"),
    }


def cosmic_rhs(tau, state, g4):
    u, theta, q, p, radiation, h, N = map(float, state)

    data = physical_data(state, g4)
    f = data["f"]
    Vchi = data["Vchi"]
    Vtheta = data["Vtheta"]

    u_dot = 2.0 * q
    theta_dot = SQRT6 * M4 * p / f

    q_dot = (
        -3.0 * h * q
        -2.0 * p*p
        -Vchi / (SQRT6 * M4 * H_ref**2)
    )

    p_dot = (
        -3.0 * h * p
        +2.0 * q * p
        -Vtheta / (SQRT6 * M4 * H_ref**2 * f)
    )

    radiation_dot = -4.0 * h * radiation
    h_dot = -3.0 * (q*q + p*p) -2.0 * radiation
    N_dot = h

    return [
        u_dot,
        theta_dot,
        q_dot,
        p_dot,
        radiation_dot,
        h_dot,
        N_dot,
    ]


def make_initial_state(theta0, speed_ratio, g4):
    q0 = X_base
    p0 = float(speed_ratio)
    radiation0 = omega_base

    x0 = x_lower
    U0 = nl.potential_value(x0, theta0)
    V0 = SCALE * U0 / x0**6
    v0 = V0 / (3.0 * M4**2 * H_ref**2)

    h2 = q0*q0 + p0*p0 + radiation0 + v0

    if h2 <= 0.0:
        raise ArithmeticError("Initial Hubble squared is non-positive.")

    h0 = math.sqrt(h2)

    state = np.array([
        u_lower,
        theta0,
        q0,
        p0,
        radiation0,
        h0,
        N0,
    ], dtype=float)

    residual = physical_data(state, g4)["constraint"]

    if abs(residual) > 2e-12:
        raise ArithmeticError(
            f"Initial Friedmann constraint failed: {residual}"
        )

    return state


def make_events():
    def potential_zero(tau, state):
        x = math.exp(float(state[0]))
        return nl.potential_value(x, float(state[1]))

    potential_zero.direction = -1
    potential_zero.terminal = False

    def turnaround(tau, state):
        return float(state[5])

    turnaround.direction = -1
    turnaround.terminal = False

    def old_window(tau, state):
        return float(state[6]) - N_old

    old_window.direction = 1
    old_window.terminal = False

    def radion_turnaround(tau, state):
        return float(state[2])

    radion_turnaround.direction = -1
    radion_turnaround.terminal = False

    def contraction_limit(tau, state):
        return float(state[6]) - (N0 - 2.0)

    contraction_limit.direction = -1
    contraction_limit.terminal = True

    def negative_hubble_limit(tau, state):
        return float(state[5]) + 0.1

    negative_hubble_limit.direction = -1
    negative_hubble_limit.terminal = True

    def small_radius_limit(tau, state):
        return float(state[0]) - math.log(x_lower * 0.5)

    small_radius_limit.direction = -1
    small_radius_limit.terminal = True

    return (
        potential_zero,
        turnaround,
        old_window,
        radion_turnaround,
        contraction_limit,
        negative_hubble_limit,
        small_radius_limit,
    )


def constraint_audit(result, g4):
    sample_times = np.linspace(
        float(result.t[0]),
        float(result.t[-1]),
        2001,
    )

    max_abs = 0.0
    max_relative = 0.0
    max_constraint_derivative = 0.0

    for tau in sample_times:
        state = result.sol(float(tau))
        data = physical_data(state, g4)

        u, theta, q, p, radiation, h, N = state

        absolute = abs(data["constraint"])
        scale = max(
            h*h,
            q*q,
            p*p,
            abs(radiation),
            abs(data["v"]),
            1e-30,
        )

        max_abs = max(max_abs, absolute)
        max_relative = max(max_relative, absolute / scale)

        rhs = cosmic_rhs(tau, state, g4)
        q_dot = rhs[2]
        p_dot = rhs[3]
        radiation_dot = rhs[4]
        h_dot = rhs[5]

        v_dot = (
            SQRT6 * M4
            * (
                q * data["Vchi"]
                + p * data["Vtheta"] / data["f"]
            )
            / (3.0 * M4**2 * H_ref**2)
        )

        energy_dot = (
            2.0 * q * q_dot
            + 2.0 * p * p_dot
            + radiation_dot
            + v_dot
        )

        constraint_dot = 2.0 * h * h_dot - energy_dot

        derivative_scale = max(
            abs(2.0 * h * h_dot),
            abs(energy_dot),
            1e-30,
        )

        max_constraint_derivative = max(
            max_constraint_derivative,
            abs(constraint_dot) / derivative_scale,
        )

    return max_abs, max_relative, max_constraint_derivative


def compare_old_background(result, g4):
    events = result.t_events
    if len(events[2]) == 0:
        return float("nan")

    tau_old = float(events[2][0])
    state_old = result.y_events[2][0]
    data = physical_data(state_old, g4)

    reference = background["solution"].sol(u_upper)
    X_ref, Y_ref, omega_ref, N_ref = map(float, reference)

    errors = [
        abs(float(state_old[0]) - u_upper),
        abs(data["X"] - X_ref),
        abs(math.sqrt(max(data["v"], 0.0)) / data["h"] - Y_ref),
        abs(data["Omega_r"] - omega_ref),
        abs(float(state_old[6]) - N_ref),
    ]

    return max(errors)


def event_value(result, event_index):
    if len(result.t_events[event_index]) == 0:
        return None
    return float(result.t_events[event_index][0])


def integrate_case(g4, delta0, speed_ratio):
    initial = make_initial_state(
        math.pi + delta0,
        speed_ratio,
        g4,
    )

    events = make_events()

    result = solve_ivp(
        lambda tau, state: cosmic_rhs(tau, state, g4),
        (0.0, 1.0e8),
        initial,
        method="DOP853",
        rtol=2e-10,
        atol=2e-12,
        max_step=1000.0,
        dense_output=True,
        events=events,
    )

    if not result.success:
        raise RuntimeError(
            f"Cosmic-time integration failed: {result.message}"
        )

    final_state = result.y[:, -1]
    final = physical_data(final_state, g4)

    max_abs, max_relative, max_cdot = constraint_audit(
        result, g4
    )

    old_error = compare_old_background(result, g4)

    turnaround_tau = event_value(result, 1)
    zero_tau = event_value(result, 0)
    radion_turn_tau = event_value(result, 3)

    turnaround_state = (
        result.y_events[1][0]
        if turnaround_tau is not None else None
    )

    row = {
        "g4": g4,
        "initial_delta_theta": delta0,
        "initial_speed_ratio": speed_ratio,
        "integration_status": result.message,
        "tau_final": float(result.t[-1]),
        "N_final": final["N"],
        "x_final": final["x"],
        "h_final": final["h"],
        "H_final_GeV": final["H"],
        "theta_final_unwrapped": float(final_state[1]),
        "theta_final_wrapped": float(final_state[1] % (2.0 * math.pi)),
        "q_final": final["q"],
        "p_final": final["p"],
        "radiation_final": final["radiation"],
        "potential_final_GeV4": final["V"],
        "friedmann_abs_residual_max": max_abs,
        "friedmann_relative_residual_max": max_relative,
        "constraint_derivative_relative_max": max_cdot,
        "old_window_baseline_error": old_error,
        "tau_first_potential_zero": zero_tau,
        "tau_H_zero": turnaround_tau,
        "N_at_H_zero": (
            float(turnaround_state[6])
            if turnaround_state is not None else float("nan")
        ),
        "x_at_H_zero": (
            math.exp(float(turnaround_state[0]))
            if turnaround_state is not None else float("nan")
        ),
        "q_zero_event_tau": radion_turn_tau,
        "tau_at_end": float(result.t[-1]),
        "termination": (
            "contraction_by_2_efolds"
            if len(result.t_events[4]) else
            "h_reached_minus_0.1"
            if len(result.t_events[5]) else
            "x_below_half_initial"
            if len(result.t_events[6]) else
            "maximum_cosmic_time"
        ),
    }

    if max_relative > 2e-7:
        raise ArithmeticError(
            f"Friedmann constraint drift: {max_relative}"
        )

    if max_cdot > 2e-7:
        raise ArithmeticError(
            f"Constraint derivative identity failed: {max_cdot}"
        )

    if delta0 == 0.0 and speed_ratio == 0.0:
        if not math.isfinite(old_error) or old_error > 3e-6:
            raise ArithmeticError(
                f"Old FRW baseline mismatch: {old_error}"
            )

    print(
        f"\ng4={g4:.6e} delta0={delta0:+.5f} "
        f"speed0={speed_ratio:+.5f}"
    )
    print(f"  termination = {row['termination']}")
    print(f"  first potential zero tau = {zero_tau}")
    print(f"  H turnaround tau = {turnaround_tau}")
    print(f"  final N = {final['N']:.12e}")
    print(f"  final x = {final['x']:.12e}")
    print(f"  final h = {final['h']:+.12e}")
    print(f"  final H = {final['H']:+.12e} GeV")
    print(f"  max relative Friedmann residual = {max_relative:.6e}")
    print(f"  max relative constraint derivative = {max_cdot:.6e}")

    if math.isfinite(old_error):
        print(f"  old-window reproduction error = {old_error:.6e}")

    if turnaround_state is not None:
        print(
            f"  x at turnaround = "
            f"{row['x_at_H_zero']:.12e}"
        )
        print(
            f"  N at turnaround = "
            f"{row['N_at_H_zero']:.12e}"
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

    for case in cases:
        rows.append(integrate_case(*case))

    out = Path(
        "research/data/"
        "radion_wilson_cosmic_time_continuation_2026-12-13.csv"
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

    turnarounds = [
        row for row in rows
        if math.isfinite(row["tau_H_zero"])
    ]

    print("\n========== COSMIC-TIME SUMMARY ==========")
    print(f"cases = {len(rows)}")
    print(f"H turnaround found = {len(turnarounds)}/{len(rows)}")

    if turnarounds:
        print(
            "N at turnaround range = "
            f"{min(r['N_at_H_zero'] for r in turnarounds):.12e} .. "
            f"{max(r['N_at_H_zero'] for r in turnarounds):.12e}"
        )
        print(
            "x at turnaround range = "
            f"{min(r['x_at_H_zero'] for r in turnarounds):.12e} .. "
            f"{max(r['x_at_H_zero'] for r in turnarounds):.12e}"
        )

    print(f"\nCSV written: {out}")
    print("PASS: cosmic-time equations integrated without division by H.")
    print("SCOPE: homogeneous two-field FRW evolution through V=0, where reached.")
    print("No post-singularity continuation is claimed.")


if __name__ == "__main__":
    main()
