import csv
import importlib.util
import math
import sys
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

SOURCE = Path("research/radion_wilson_cosmic_time_continuation_2026-12-13.py")
spec = importlib.util.spec_from_file_location("cosmic", SOURCE)
cosmic = importlib.util.module_from_spec(spec)
if spec is None or spec.loader is None:
    raise RuntimeError("Cannot load the established cosmic-time model.")
spec.loader.exec_module(cosmic)

R = float(cosmic.R)
M4 = float(cosmic.M4)
SQRT6 = float(cosmic.SQRT6)
H_REF = float(cosmic.H_ref)
X_LOWER = float(cosmic.x_lower)

G4_VALUES = (1e-8, math.sqrt(1e-15), 1e-7)
DELTA_VALUES = np.linspace(-math.pi, math.pi, 8, endpoint=False)
SPEED_VALUES = (-0.20, -0.10, -0.05, 0.05, 0.10, 0.20)

RTOL = 2e-8
ATOL = np.array([1e-10, 1e-10, 1e-12, 1e-12, 1e-12, 1e-10])
MAX_STEP = 5000.0
T_END = 1e8


def build_fast_potential():
    original_bundle = cosmic.nl.potential_bundle
    log_t = np.linspace(math.log(R * X_LOWER), math.log(45.0), 12000)
    t_grid = np.exp(log_t)
    neutral_p = np.zeros_like(t_grid)
    neutral_dp_dt = np.zeros_like(t_grid)

    for n in range(1, 1501):
        y = n * t_grid
        e = np.exp(-y)
        neutral_p += e * (1.0 + y + y * y / 3.0) / n**5
        neutral_dp_dt += -t_grid * (1.0 + y) * e / (3.0 * n**3)

    p_spline = CubicSpline(log_t, neutral_p)
    dlog_p_spline = CubicSpline(log_t, t_grid * neutral_dp_dt)
    zeta5 = float(cosmic.nl.frw.ZETA5)

    def fast_bundle(x, theta):
        x = float(x)
        theta = math.remainder(float(theta), 2.0 * math.pi)
        if x < X_LOWER:
            raise ValueError("The fast series is validated only for x >= X_LOWER.")

        charged_p = 0.0
        charged_px = 0.0
        charged_ptheta = 0.0
        for n in range(1, 5):
            y = n * x
            e = math.exp(-y)
            c = math.cos(n * theta)
            s = math.sin(n * theta)
            a = e * (1.0 + y + y * y / 3.0) / n**5
            charged_p += a * c
            charged_px += -x * (1.0 + y) * e * c / (3.0 * n**3)
            charged_ptheta += -n * a * s

        t = R * x
        if t >= 45.0:
            neutral = 0.0
            neutral_dx = 0.0
        else:
            lt = math.log(t)
            neutral = float(p_spline(lt))
            neutral_dx = float(dlog_p_spline(lt)) / x

        u = -2.0 * zeta5 + charged_p + 4.0 * neutral
        ux = charged_px + 4.0 * neutral_dx
        return u, ux, charged_ptheta

    max_errors = np.zeros(3)
    for x in np.geomspace(X_LOWER, 1000.0, 13):
        for theta in np.linspace(0.0, 2.0 * math.pi, 13, endpoint=False):
            exact = original_bundle(float(x), float(theta))
            approximate = fast_bundle(float(x), float(theta))
            for j in range(3):
                max_errors[j] = max(
                    max_errors[j], abs(float(exact[j]) - float(approximate[j]))
                )

    if float(np.max(max_errors)) > 1e-10:
        raise ArithmeticError(
            f"Fast-potential validation failed: {max_errors.tolist()}"
        )

    cosmic.nl.potential_bundle = fast_bundle
    cosmic.nl.potential_value = lambda x, theta: fast_bundle(x, theta)[0]
    return max_errors


def unpack(state, g4):
    u, theta, q, p, h, N = map(float, state)
    probe = [u, theta, q, p, 0.0, h, N]
    probe_data = cosmic.physical_data(probe, g4)
    radiation = float(probe_data["constraint"])
    legacy = [u, theta, q, p, radiation, h, N]
    data = cosmic.physical_data(legacy, g4)
    return radiation, legacy, data


def make_events(g4, initial):
    x_initial = math.exp(float(initial[0]))
    N_initial = float(initial[5])

    def potential_zero(tau, state):
        return cosmic.nl.potential_value(
            math.exp(float(state[0])), float(state[1])
        )
    potential_zero.direction = -1
    potential_zero.terminal = False

    def hubble_zero(tau, state):
        return float(state[4])
    hubble_zero.direction = -1
    hubble_zero.terminal = False

    def radiation_zero(tau, state):
        return unpack(state, g4)[0]
    radiation_zero.direction = -1
    radiation_zero.terminal = True

    def contraction_limit(tau, state):
        return float(state[5]) - (N_initial - 2.0)
    contraction_limit.direction = -1
    contraction_limit.terminal = True

    def negative_hubble_limit(tau, state):
        return float(state[4]) + 0.1
    negative_hubble_limit.direction = -1
    negative_hubble_limit.terminal = True

    def small_radius_limit(tau, state):
        return float(state[0]) - math.log(0.5 * x_initial)
    small_radius_limit.direction = -1
    small_radius_limit.terminal = True

    return [
        potential_zero, hubble_zero, radiation_zero,
        contraction_limit, negative_hubble_limit, small_radius_limit,
    ]


def integrate_case(g4, delta, speed, rtol=RTOL, atol=ATOL, max_step=MAX_STEP):
    full_initial = cosmic.make_initial_state(
        math.pi + float(delta), float(speed), float(g4)
    )
    initial = np.array([
        full_initial[0], full_initial[1], full_initial[2],
        full_initial[3], full_initial[5], full_initial[6],
    ], dtype=float)

    radiation_initial, _, _ = unpack(initial, g4)
    if radiation_initial <= 0.0:
        raise ArithmeticError("Initial reconstructed radiation is non-positive.")

    def rhs(tau, state):
        _, legacy, _ = unpack(state, g4)
        full = cosmic.cosmic_rhs(tau, legacy, g4)
        return [full[0], full[1], full[2], full[3], full[5], full[6]]

    result = solve_ivp(
        rhs, (0.0, T_END), initial, method="DOP853",
        rtol=rtol, atol=atol, max_step=max_step,
        dense_output=True, events=make_events(g4, initial),
    )
    if not result.success:
        raise RuntimeError(
            f"g4={g4} delta={delta} speed={speed}: {result.message}"
        )

    def event_state(index):
        if len(result.t_events[index]) == 0:
            return None, None
        return float(result.t_events[index][0]), result.y_events[index][0]

    tau_v, state_v = event_state(0)
    tau_h, state_h = event_state(1)
    tau_r, _ = event_state(2)
    if tau_h is None:
        raise ArithmeticError(
            f"No H=0 crossing: g4={g4}, delta={delta}, speed={speed}"
        )
    if tau_r is not None:
        raise ArithmeticError(
            f"Radiation reached zero: g4={g4}, delta={delta}, speed={speed}"
        )

    radiation_h, _, data_h = unpack(state_h, g4)
    hdot_h = cosmic.cosmic_rhs(tau_h, unpack(state_h, g4)[1], g4)[5]

    max_friedmann = 0.0
    max_continuity_rel = 0.0
    min_radiation = float("inf")
    for tau in np.linspace(float(result.t[0]), float(result.t[-1]), 401):
        state = result.sol(float(tau))
        radiation, legacy, data = unpack(state, g4)
        u, theta, q, p, h, N = map(float, state)
        min_radiation = min(min_radiation, radiation)
        max_friedmann = max(max_friedmann, abs(float(data["constraint"])))

        full_rhs = cosmic.cosmic_rhs(float(tau), legacy, g4)
        q_dot, p_dot, h_dot = full_rhs[2], full_rhs[3], full_rhs[5]
        v_dot = (
            SQRT6 * M4
            * (q * data["Vchi"] + p * data["Vtheta"] / data["f"])
            / (3.0 * M4 * M4 * H_REF * H_REF)
        )
        rho_dot_constraint = (
            2.0 * h * h_dot - 2.0 * q * q_dot - 2.0 * p * p_dot - v_dot
        )
        rho_dot_fluid = -4.0 * h * radiation
        scale = max(
            abs(rho_dot_constraint), abs(rho_dot_fluid),
            abs(2.0 * h * h_dot), abs(2.0 * q * q_dot),
            abs(2.0 * p * p_dot), abs(v_dot), 1e-30,
        )
        max_continuity_rel = max(
            max_continuity_rel,
            abs(rho_dot_constraint - rho_dot_fluid) / scale,
        )

    if min_radiation <= 0.0:
        raise ArithmeticError("Non-positive radiation on trajectory.")
    if max_friedmann > 2e-7 or max_continuity_rel > 2e-7:
        raise ArithmeticError(
            f"Constraint audit failed: {max_friedmann}, {max_continuity_rel}"
        )

    termination = (
        "radiation_zero" if len(result.t_events[2]) else
        "contraction_by_2_efolds" if len(result.t_events[3]) else
        "h_minus_0.1" if len(result.t_events[4]) else
        "radius_below_half_initial" if len(result.t_events[5]) else
        "maximum_cosmic_time"
    )
    if termination != "h_minus_0.1":
        raise ArithmeticError(f"Unexpected termination: {termination}")

    return {
        "g4": float(g4),
        "initial_delta_theta": float(delta),
        "initial_speed_ratio": float(speed),
        "tau_first_V_zero": float(tau_v) if tau_v is not None else float("nan"),
        "tau_H_zero": float(tau_h),
        "N_H_zero": float(state_h[5]),
        "x_H_zero": float(data_h["x"]),
        "V_H_zero_GeV4": float(data_h["V"]),
        "radiation_H_zero": float(radiation_h),
        "h_dot_H_zero": float(hdot_h),
        "minimum_radiation": float(min_radiation),
        "maximum_Friedmann_residual": float(max_friedmann),
        "maximum_relative_radiation_continuity_residual": float(max_continuity_rel),
        "h_final": float(result.y[4, -1]),
        "tau_final": float(result.t[-1]),
        "solver_steps": int(len(result.t)),
        "solver_function_evaluations": int(result.nfev),
        "termination": termination,
    }


def relative_difference(a, b):
    return abs(float(a) - float(b)) / max(abs(float(a)), abs(float(b)), 1e-30)


def reflection_audit(rows):
    lookup = {}
    for row in rows:
        key = (
            round(row["g4"], 14),
            round(row["initial_delta_theta"], 12),
            round(row["initial_speed_ratio"], 12),
        )
        lookup[key] = row

    fields = (
        "tau_H_zero", "N_H_zero", "x_H_zero", "V_H_zero_GeV4",
        "radiation_H_zero", "h_dot_H_zero", "tau_final",
    )
    maxima = {field: 0.0 for field in fields}
    pairs = set()

    for row in rows:
        delta = row["initial_delta_theta"]
        reflected = math.atan2(math.sin(-delta), math.cos(-delta))
        if reflected >= math.pi - 1e-12:
            reflected = -math.pi
        mate_key = (
            round(row["g4"], 14),
            round(reflected, 12),
            round(-row["initial_speed_ratio"], 12),
        )
        mate = lookup.get(mate_key)
        if mate is None:
            raise ArithmeticError(f"Missing reflection partner: {mate_key}")
        this_key = (
            round(row["g4"], 14),
            round(delta, 12),
            round(row["initial_speed_ratio"], 12),
        )
        pairs.add(tuple(sorted((this_key, mate_key))))
        for field in fields:
            maxima[field] = max(
                maxima[field], relative_difference(row[field], mate[field])
            )

    if len(pairs) != 72 or max(maxima.values()) > 1e-7:
        raise ArithmeticError(f"Reflection audit failed: {len(pairs)} pairs, {maxima}")
    return len(pairs), maxima


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0].keys()), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def summarize(rows):
    output = []
    for g4 in G4_VALUES:
        group = [row for row in rows if row["g4"] == g4]
        if len(group) != 48:
            raise ArithmeticError(f"Expected 48 rows for g4={g4}, got {len(group)}")
        output.append({
            "g4": g4,
            "trajectories": len(group),
            "H_zero_crossings": sum(math.isfinite(row["tau_H_zero"]) for row in group),
            "positive_radiation_at_H_zero": sum(row["radiation_H_zero"] > 0 for row in group),
            "terminated_at_h_minus_0.1": sum(row["termination"] == "h_minus_0.1" for row in group),
            "tau_H_zero_min": min(row["tau_H_zero"] for row in group),
            "tau_H_zero_max": max(row["tau_H_zero"] for row in group),
            "N_H_zero_min": min(row["N_H_zero"] for row in group),
            "N_H_zero_max": max(row["N_H_zero"] for row in group),
            "x_H_zero_min": min(row["x_H_zero"] for row in group),
            "x_H_zero_max": max(row["x_H_zero"] for row in group),
            "V_H_zero_min_GeV4": min(row["V_H_zero_GeV4"] for row in group),
            "V_H_zero_max_GeV4": max(row["V_H_zero_GeV4"] for row in group),
            "minimum_radiation": min(row["minimum_radiation"] for row in group),
            "maximum_Friedmann_residual": max(row["maximum_Friedmann_residual"] for row in group),
            "maximum_relative_radiation_continuity_residual": max(
                row["maximum_relative_radiation_continuity_residual"] for row in group
            ),
        })
    return output


def main():
    series_errors = build_fast_potential()
    print("Maximum absolute fast-series discrepancies (U, U_x, U_theta):", series_errors)

    rows = []
    for g4 in G4_VALUES:
        for delta in DELTA_VALUES:
            for speed in SPEED_VALUES:
                row = integrate_case(float(g4), float(delta), float(speed))
                rows.append(row)
                print(
                    f"g4={g4:.8e} delta={delta:+.6f} speed={speed:+.3f} "
                    f"tau_H={row['tau_H_zero']:.6f} rho_H={row['radiation_H_zero']:.6e} "
                    f"Friedmann={row['maximum_Friedmann_residual']:.3e} "
                    f"continuity={row['maximum_relative_radiation_continuity_residual']:.3e}",
                    flush=True,
                )

    if len(rows) != 144:
        raise ArithmeticError(f"Expected 144 trajectories, got {len(rows)}")

    pair_count, reflection_errors = reflection_audit(rows)
    summaries = summarize(rows)
    write_csv(
        Path("research/data/radion_wilson_turnaround_extended_velocity_grid_2026-12-13.csv"),
        rows,
    )
    write_csv(
        Path("research/data/radion_wilson_turnaround_extended_velocity_grid_2026-12-13.csv"),
        rows,
    )
    write_csv(
        Path("research/data/radion_wilson_turnaround_extended_velocity_summary_2026-12-13.csv"),
        summaries,
    )

    print("\n========== EXTENDED TURNAROUND GRID ==========")
    print("trajectories:", len(rows))
    print("H=0 crossings:", sum(math.isfinite(row["tau_H_zero"]) for row in rows))
    print("positive radiation at H=0:", sum(row["radiation_H_zero"] > 0 for row in rows))
    print("contraction to h=-0.1:", sum(row["termination"] == "h_minus_0.1" for row in rows))
    print("reflection pairs:", pair_count)
    print("maximum reflection discrepancies:", reflection_errors)
    print("maximum Friedmann residual:", max(r["maximum_Friedmann_residual"] for r in rows))
    print("maximum relative radiation-continuity residual:", max(
        r["maximum_relative_radiation_continuity_residual"] for r in rows
    ))
    print("minimum radiation:", min(r["minimum_radiation"] for r in rows))

    if "--refine" in sys.argv:
        print("\n========== TIGHT EXTREME-VELOCITY CONVERGENCE ==========")
        for g4 in G4_VALUES:
            coarse = next(
                row for row in rows
                if row["g4"] == g4
                and abs(row["initial_delta_theta"] + math.pi) < 1e-12
                and row["initial_speed_ratio"] == -0.20
            )
            tight = integrate_case(
                g4, -math.pi, -0.20,
                rtol=2e-10,
                atol=np.array([1e-12, 1e-12, 1e-14, 1e-14, 1e-14, 1e-12]),
                max_step=500.0,
            )
            fields = (
                "tau_H_zero", "N_H_zero", "x_H_zero", "V_H_zero_GeV4",
                "radiation_H_zero", "h_dot_H_zero", "tau_final",
            )
            errors = {
                field: relative_difference(coarse[field], tight[field])
                for field in fields
            }
            print(f"g4={g4:.8e} max relative discrepancy={max(errors.values()):.6e}")
            print(errors)


if __name__ == "__main__":
    main()
