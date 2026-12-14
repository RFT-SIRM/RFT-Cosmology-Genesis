import csv
import importlib.util
import math
import os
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

# State order is (u, theta, q, p, h, N). The unwrapped phase can make
# O(10^6) radians of accumulated rotation, so it needs its own relative
# tolerance; applying the background tolerance to theta is not sufficient.
RTOL = np.array([2e-8, 1e-12, 2e-8, 2e-8, 2e-8, 2e-8])
ATOL = np.array([1e-10, 1e-12, 1e-12, 1e-12, 1e-12, 1e-10])
MAX_STEP = 1000.0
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

    radiation_h, legacy_h, data_h = unpack(state_h, g4)
    rhs_h = cosmic.cosmic_rhs(tau_h, legacy_h, g4)
    hdot_h = rhs_h[5]

    if len(result.t_events[4]) != 1:
        raise ArithmeticError("The h=-0.1 endpoint event was not recorded exactly once.")
    tau_final = float(result.t_events[4][0])
    state_final = np.asarray(result.y_events[4][0], dtype=float)
    radiation_final, _, data_final = unpack(state_final, g4)

    theta_initial = math.pi + float(delta)
    theta_h_zero = float(state_h[1])
    theta_final = float(state_final[1])
    theta_h_zero_wrapped = wrap_angle(theta_h_zero)
    theta_final_wrapped = wrap_angle(theta_final)
    phase_error_pi_h_zero = wrap_angle(theta_h_zero - math.pi)
    phase_error_pi_final = wrap_angle(theta_final - math.pi)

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

    row = {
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
        "theta_H_zero_unwrapped": theta_h_zero,
        "theta_H_zero_wrapped": theta_h_zero_wrapped,
        "phase_error_pi_H_zero": phase_error_pi_h_zero,
        "theta_final_unwrapped": theta_final,
        "theta_final_wrapped": theta_final_wrapped,
        "phase_error_pi_final": phase_error_pi_final,
        "net_coordinate_turns": (theta_final - theta_initial) / (2.0 * math.pi),
        "N_final": float(state_final[5]),
        "x_final": float(data_final["x"]),
        "radiation_final": float(radiation_final),
        "final_Z": float(data_final["Z"]),
        "h_final": float(state_final[4]),
        "tau_final": tau_final,
        "solver_steps": int(len(result.t)),
        "solver_function_evaluations": int(result.nfev),
        "termination": termination,
    }
    # Keep the DOP853 dense interpolant for same-cosmic-time symmetry checks.
    # It is deliberately not stored in the CSV row.
    return row, result.sol


def wrap_angle(angle):
    """Wrap an angle to [-pi, pi] without discarding unwrapped trajectory data."""
    return math.atan2(math.sin(float(angle)), math.cos(float(angle)))


def circular_statistics(angles):
    values = np.asarray(angles, dtype=float)
    if values.size == 0 or not np.all(np.isfinite(values)):
        raise ValueError("Circular statistics require finite, non-empty angles.")
    c = float(np.mean(np.cos(values)))
    s = float(np.mean(np.sin(values)))
    resultant = math.hypot(c, s)
    mean_angle = math.atan2(s, c)
    circular_spread = math.sqrt(-2.0 * math.log(max(resultant, 1e-300)))
    return resultant, mean_angle, circular_spread


def relative_difference(a, b):
    return abs(float(a) - float(b)) / max(abs(float(a)), abs(float(b)), 1e-30)


def trajectory_key(g4, delta, speed):
    return (
        round(float(g4), 14),
        round(float(delta), 12),
        round(float(speed), 12),
    )


def reflection_audit(rows, dense_solutions):
    lookup = {}
    for row in rows:
        key = trajectory_key(
            row["g4"], row["initial_delta_theta"], row["initial_speed_ratio"]
        )
        lookup[key] = row

    fields = (
        "tau_H_zero", "N_H_zero", "x_H_zero", "V_H_zero_GeV4",
        "radiation_H_zero", "h_dot_H_zero", "tau_final",
    )
    maxima = {field: 0.0 for field in fields}
    raw_phase_maxima = {
        "theta_H_zero_raw_reflection_residual_rad": 0.0,
        "theta_final_raw_reflection_residual_rad": 0.0,
    }
    common_time_phase_maxima = {
        "theta_H_zero_common_time_reflection_residual_rad": 0.0,
        "theta_final_common_time_reflection_residual_rad": 0.0,
    }
    pairs = set()

    for row in rows:
        delta = row["initial_delta_theta"]
        reflected = math.atan2(math.sin(-delta), math.cos(-delta))
        if reflected >= math.pi - 1e-12:
            reflected = -math.pi
        this_key = trajectory_key(
            row["g4"], delta, row["initial_speed_ratio"]
        )
        mate_key = trajectory_key(
            row["g4"], reflected, -row["initial_speed_ratio"]
        )
        mate = lookup.get(mate_key)
        if mate is None:
            raise ArithmeticError(f"Missing reflection partner: {mate_key}")
        pairs.add(tuple(sorted((this_key, mate_key))))
        for field in fields:
            maxima[field] = max(
                maxima[field], relative_difference(row[field], mate[field])
            )
        for event, angle_field, time_field, raw_key, common_key in (
            (
                "H_zero", "theta_H_zero_wrapped", "tau_H_zero",
                "theta_H_zero_raw_reflection_residual_rad",
                "theta_H_zero_common_time_reflection_residual_rad",
            ),
            (
                "final", "theta_final_wrapped", "tau_final",
                "theta_final_raw_reflection_residual_rad",
                "theta_final_common_time_reflection_residual_rad",
            ),
        ):
            # Raw endpoint phases belong to slightly different event times.
            raw_phase_maxima[raw_key] = max(
                raw_phase_maxima[raw_key],
                abs(wrap_angle(row[angle_field] + mate[angle_field])),
            )
            tau_row = float(row[time_field])
            tau_mate = float(mate[time_field])
            # For H=0, both integrations continue to h=-0.1, so the midpoint
            # lies inside both dense-output intervals. At the terminal event,
            # use the earlier event time to avoid extrapolating either solution.
            common_tau = (
                min(tau_row, tau_mate)
                if event == "final"
                else 0.5 * (tau_row + tau_mate)
            )
            sol_row = dense_solutions[this_key]
            sol_mate = dense_solutions[mate_key]
            for label, solution in (("row", sol_row), ("mate", sol_mate)):
                if not (solution.t_min <= common_tau <= solution.t_max):
                    raise ArithmeticError(
                        f"{event} common time {common_tau} lies outside "
                        f"the {label} dense-solution interval "
                        f"[{solution.t_min}, {solution.t_max}]"
                    )
            theta_row = float(sol_row(common_tau)[1])
            theta_mate = float(sol_mate(common_tau)[1])
            common_time_phase_maxima[common_key] = max(
                common_time_phase_maxima[common_key],
                abs(wrap_angle(theta_row + theta_mate)),
            )

    scalar_max = max(maxima.values())
    common_phase_max = max(common_time_phase_maxima.values())
    if len(pairs) != 72 or scalar_max > 1e-7 or common_phase_max > 1e-5:
        raise ArithmeticError(
            "Reflection audit failed: "
            f"{len(pairs)} pairs, scalar={maxima}, "
            f"raw_phase={raw_phase_maxima}, "
            f"common_time_phase={common_time_phase_maxima}"
        )
    return len(pairs), {
        **maxima,
        **raw_phase_maxima,
        **common_time_phase_maxima,
    }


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
        h0_resultant, h0_mean, h0_spread = circular_statistics(
            [row["theta_H_zero_wrapped"] for row in group]
        )
        final_resultant, final_mean, final_spread = circular_statistics(
            [row["theta_final_wrapped"] for row in group]
        )
        final_errors = [abs(row["phase_error_pi_final"]) for row in group]
        final_turns = [abs(row["net_coordinate_turns"]) for row in group]

        output.append({
            "g4": g4,
            "trajectories": len(group),
            "H_zero_phase_resultant": h0_resultant,
            "H_zero_mean_phase_wrapped": h0_mean,
            "H_zero_circular_spread_rad": h0_spread,
            "final_phase_resultant": final_resultant,
            "final_mean_phase_wrapped": final_mean,
            "final_circular_spread_rad": final_spread,
            "final_phase_error_pi_max_rad": max(final_errors),
            "final_phase_error_pi_median_rad": float(np.median(final_errors)),
            "final_phase_within_pi_over_4": sum(e <= math.pi / 4 for e in final_errors),
            "final_phase_within_pi_over_2": sum(e <= math.pi / 2 for e in final_errors),
            "absolute_net_turns_max": max(final_turns),
            "absolute_net_turns_median": float(np.median(final_turns)),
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
    dense_solutions = {}
    for g4 in G4_VALUES:
        for delta in DELTA_VALUES:
            for speed in SPEED_VALUES:
                row, dense_solution = integrate_case(
                    float(g4), float(delta), float(speed)
                )
                rows.append(row)
                dense_solutions[
                    trajectory_key(
                        row["g4"], row["initial_delta_theta"],
                        row["initial_speed_ratio"]
                    )
                ] = dense_solution
                print(
                    f"g4={g4:.8e} delta={delta:+.6f} speed={speed:+.3f} "
                    f"tau_H={row['tau_H_zero']:.6f} rho_H={row['radiation_H_zero']:.6e} "
                    f"Friedmann={row['maximum_Friedmann_residual']:.3e} "
                    f"continuity={row['maximum_relative_radiation_continuity_residual']:.3e}",
                    flush=True,
                )

    if len(rows) != 144:
        raise ArithmeticError(f"Expected 144 trajectories, got {len(rows)}")

    summaries = summarize(rows)
    output_dir = Path(os.environ.get("ISSUE11_OUTPUT_DIR", "research/data"))
    grid_path = output_dir / "radion_wilson_turnaround_extended_velocity_grid_2026-12-13.csv"
    summary_path = output_dir / "radion_wilson_turnaround_extended_velocity_summary_2026-12-13.csv"
    write_csv(grid_path, rows)
    write_csv(summary_path, summaries)

    # Persist this run's complete data before assertions so failed audits
    # still leave the numerical evidence that triggered them.
    pair_count, reflection_errors = reflection_audit(rows, dense_solutions)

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
    print("\n========== PHASE DISTRIBUTION: TURNAROUND VS CONTRACTION END ==========")
    for label, field in (
        ("H=0", "theta_H_zero_wrapped"),
        ("h=-0.1", "theta_final_wrapped"),
    ):
        resultant, mean_angle, spread = circular_statistics(
            [row[field] for row in rows]
        )
        distances = [abs(row["phase_error_pi_" + ("H_zero" if label == "H=0" else "final")]) for row in rows]
        print(
            f"{label}: resultant={resultant:.9e}, mean={mean_angle:+.9f} rad, "
            f"circular_spread={spread:.9f} rad, "
            f"within pi/4 of pi={sum(x <= math.pi/4 for x in distances)}/{len(rows)}, "
            f"within pi/2 of pi={sum(x <= math.pi/2 for x in distances)}/{len(rows)}, "
            f"max distance from pi={max(distances):.9f} rad"
        )
    print(
        "maximum absolute net coordinate turns:",
        max(abs(row["net_coordinate_turns"]) for row in rows),
    )
    print("CSV written:", grid_path, summary_path)

    if "--refine" in sys.argv:
        print("\\n========== TIGHT PHASE CONVERGENCE OF MAX-WINDING REFLECTION PAIRS ==========")
        fields = (
            "tau_H_zero", "N_H_zero", "x_H_zero", "V_H_zero_GeV4",
            "radiation_H_zero", "h_dot_H_zero", "tau_final",
        )
        tight_rtol = np.array([2e-10, 1e-13, 2e-10, 2e-10, 2e-10, 2e-10])
        tight_atol = np.array([1e-12, 1e-14, 1e-14, 1e-14, 1e-14, 1e-12])
        row_lookup = {
            trajectory_key(
                row["g4"], row["initial_delta_theta"], row["initial_speed_ratio"]
            ): row
            for row in rows
        }

        for g4 in G4_VALUES:
            coarse = max(
                (row for row in rows if row["g4"] == g4),
                key=lambda row: abs(row["net_coordinate_turns"]),
            )
            delta = float(coarse["initial_delta_theta"])
            speed = float(coarse["initial_speed_ratio"])
            reflected_delta = math.atan2(math.sin(-delta), math.cos(-delta))
            if reflected_delta >= math.pi - 1e-12:
                reflected_delta = -math.pi
            coarse_key = trajectory_key(g4, delta, speed)
            mate_key = trajectory_key(g4, reflected_delta, -speed)
            coarse_mate = row_lookup.get(mate_key)
            if coarse_mate is None:
                raise ArithmeticError(
                    f"Missing max-winding refinement partner: {mate_key}"
                )

            coarse_solution = dense_solutions[coarse_key]
            coarse_mate_solution = dense_solutions[mate_key]
            tight, tight_solution = integrate_case(
                g4, delta, speed, rtol=tight_rtol, atol=tight_atol, max_step=250.0
            )
            tight_mate, tight_mate_solution = integrate_case(
                g4, reflected_delta, -speed,
                rtol=tight_rtol, atol=tight_atol, max_step=250.0
            )

            scalar_errors = {
                "trajectory": {
                    field: relative_difference(coarse[field], tight[field])
                    for field in fields
                },
                "reflection_partner": {
                    field: relative_difference(coarse_mate[field], tight_mate[field])
                    for field in fields
                },
            }

            phase_convergence = {}
            reflection_residuals = {}
            for event, time_field in (
                ("H_zero", "tau_H_zero"),
                ("final", "tau_final"),
            ):
                def shared_time(t1, t2):
                    return min(t1, t2) if event == "final" else 0.5 * (t1 + t2)

                comparisons = (
                    ("trajectory", coarse, tight, coarse_solution, tight_solution),
                    ("reflection_partner", coarse_mate, tight_mate,
                     coarse_mate_solution, tight_mate_solution),
                )
                phase_convergence[event] = {}
                for label, row_a, row_b, sol_a, sol_b in comparisons:
                    common_tau = shared_time(
                        float(row_a[time_field]), float(row_b[time_field])
                    )
                    for name, dense in (("coarse", sol_a), ("tight", sol_b)):
                        if not (dense.t_min <= common_tau <= dense.t_max):
                            raise ArithmeticError(
                                f"{event} {label} {name} common time {common_tau} "
                                f"is outside [{dense.t_min}, {dense.t_max}]"
                            )
                    phase_convergence[event][label] = abs(wrap_angle(
                        float(sol_a(common_tau)[1]) - float(sol_b(common_tau)[1])
                    ))

                tight_common_tau = shared_time(
                    float(tight[time_field]), float(tight_mate[time_field])
                )
                reflection_residuals[event] = abs(wrap_angle(
                    float(tight_solution(tight_common_tau)[1])
                    + float(tight_mate_solution(tight_common_tau)[1])
                ))

            print(
                f"g4={g4:.8e} max-winding delta={delta:+.6f} "
                f"speed={speed:+.3f} turns={abs(coarse['net_coordinate_turns']):.3f}"
            )
            print("scalar relative discrepancies:", scalar_errors)
            print("coarse-to-tight common-time phase discrepancies (rad):", phase_convergence)
            print("tight reflected-pair common-time residuals (rad):", reflection_residuals)
            if (
                max(max(v.values()) for v in phase_convergence.values()) > 1e-5
                or max(reflection_residuals.values()) > 1e-5
                or max(max(v.values()) for v in scalar_errors.values()) > 1e-6
            ):
                raise ArithmeticError(
                    f"Max-winding phase convergence failed for g4={g4}: "
                    f"scalar={scalar_errors}, convergence={phase_convergence}, "
                    f"reflection={reflection_residuals}"
                )

if __name__ == "__main__":
    main()
