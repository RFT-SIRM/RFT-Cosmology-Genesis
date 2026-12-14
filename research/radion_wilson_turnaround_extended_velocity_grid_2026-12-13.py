import argparse
import csv
import importlib.util
import math
import os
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
M_CHARGED = float(cosmic.nl.M)
SQRT6 = float(cosmic.SQRT6)
H_REF = float(cosmic.H_ref)
X_LOWER = float(cosmic.x_lower)

G4_VALUES = (1e-8, math.sqrt(1e-15), 1e-7)
G4_LABELS = {
    "1e-8": G4_VALUES[0],
    "sqrt1e-15": G4_VALUES[1],
    "1e-7": G4_VALUES[2],
}
DELTA_VALUES = np.linspace(-math.pi, math.pi, 8, endpoint=False)
SPEED_VALUES = (-0.20, -0.10, -0.05, 0.05, 0.10, 0.20)

# State order is (u, theta, q, p, h, N).  Phase accuracy depends on the
# accumulated error in every background component, not only the theta state.
RTOL = np.full(6, 5e-14)
ATOL = np.full(6, 1e-15)
MAX_STEP = 125.0

PHASE_QUADRATURES = {
    order: np.polynomial.legendre.leggauss(order)
    for order in (8, 16)
}
PHASE_QUADRATURE_BATCH_SIZE = 256
REFINE_PHASE_THRESHOLD = 5e-6
REFINE_MAX_STEP = 50.0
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


def integrate_phase_from_dense(solution, mesh, stop, g4, order=8):
    """Reconstruct the unwrapped Wilson-line phase from the dense p,u solution.

    This independently integrates theta_dot = sqrt(6) M4 p / f. It avoids
    accumulating the large unwrapped angle as an ODE state while retaining
    the same numerical trajectory for the coupled background and momentum.
    """
    if order not in PHASE_QUADRATURES:
        raise ValueError(f"Unsupported phase quadrature order: {order}")
    nodes, weights = PHASE_QUADRATURES[order]
    stop = float(stop)
    mesh = np.asarray(mesh, dtype=float)
    tolerance = 32.0 * np.finfo(float).eps * max(1.0, abs(stop))
    if stop < mesh[0] - tolerance or stop > mesh[-1] + tolerance:
        raise ValueError(
            f"Phase endpoint {stop} lies outside [{mesh[0]}, {mesh[-1]}]"
        )
    stop = min(max(stop, float(mesh[0])), float(mesh[-1]))
    stop_index = int(np.searchsorted(mesh, stop, side="left"))
    left = mesh[:stop_index]
    right = np.minimum(mesh[1:stop_index + 1], stop)
    valid = right > left
    left = left[valid]
    right = right[valid]

    contributions = []
    for start in range(0, len(left), PHASE_QUADRATURE_BATCH_SIZE):
        a = left[start:start + PHASE_QUADRATURE_BATCH_SIZE]
        b = right[start:start + PHASE_QUADRATURE_BATCH_SIZE]
        midpoint = 0.5 * (a + b)
        half_width = 0.5 * (b - a)
        sample_times = (
            midpoint[:, None] + half_width[:, None] * nodes[None, :]
        ).reshape(-1)
        states = solution(sample_times)
        u = states[0].reshape(-1, order)
        p = states[3].reshape(-1, order)
        theta_dot = SQRT6 * M4 * p * g4 * np.exp(u) / M_CHARGED
        interval_integrals = half_width * np.sum(
            theta_dot * weights[None, :], axis=1
        )
        contributions.extend(float(value) for value in interval_integrals)

    return math.fsum(contributions)


def integrate_case(g4, delta, speed, rtol=RTOL, atol=ATOL, max_step=MAX_STEP, phase_order=8, verify_phase_quadrature=False):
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
    theta_h_zero_solver = float(state_h[1])
    theta_final_solver = float(state_final[1])
    phase_h = integrate_phase_from_dense(
        result.sol, result.t, tau_h, g4, order=phase_order
    )
    phase_final = integrate_phase_from_dense(
        result.sol, result.t, tau_final, g4, order=phase_order
    )
    phase_quadrature_discrepancy = float("nan")
    if verify_phase_quadrature:
        phase_h_16 = integrate_phase_from_dense(
            result.sol, result.t, tau_h, g4, order=16
        )
        phase_final_16 = integrate_phase_from_dense(
            result.sol, result.t, tau_final, g4, order=16
        )
        phase_quadrature_discrepancy = max(
            abs(wrap_angle(phase_h - phase_h_16)),
            abs(wrap_angle(phase_final - phase_final_16)),
        )
        phase_h = phase_h_16
        phase_final = phase_final_16

    theta_h_zero = theta_initial + phase_h
    theta_final = theta_initial + phase_final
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
        "phase_quadrature_order_discrepancy_rad": phase_quadrature_discrepancy,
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
        "theta_H_zero_solver_unwrapped": theta_h_zero_solver,
        "theta_H_zero_quadrature_correction_rad": wrap_angle(
            theta_h_zero - theta_h_zero_solver
        ),
        "theta_H_zero_wrapped": theta_h_zero_wrapped,
        "phase_error_pi_H_zero": phase_error_pi_h_zero,
        "theta_final_unwrapped": theta_final,
        "theta_final_solver_unwrapped": theta_final_solver,
        "theta_final_quadrature_correction_rad": wrap_angle(
            theta_final - theta_final_solver
        ),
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
    # The unwrapped phases are reconstructed independently by quadrature
    # over the DOP853 dense output and stored in the row.
    return row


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


def reflection_pair_records(rows):
    """Return each reflected pair once, with its endpoint phase residuals."""
    lookup = {
        trajectory_key(
            row["g4"], row["initial_delta_theta"], row["initial_speed_ratio"]
        ): row
        for row in rows
    }
    seen = set()
    records = []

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
        pair_key = tuple(sorted((this_key, mate_key)))
        if pair_key in seen:
            continue
        mate = lookup.get(mate_key)
        if mate is None:
            raise ArithmeticError(f"Missing reflection partner: {mate_key}")
        seen.add(pair_key)

        h0_residual = abs(wrap_angle(
            row["theta_H_zero_unwrapped"] + mate["theta_H_zero_unwrapped"]
        ))
        final_residual = abs(wrap_angle(
            row["theta_final_unwrapped"] + mate["theta_final_unwrapped"]
        ))
        records.append({
            "pair_key": pair_key,
            "row": row,
            "mate": mate,
            "h0_residual": h0_residual,
            "final_residual": final_residual,
            "phase_residual": max(h0_residual, final_residual),
        })

    return records


def reflection_audit(rows):
    """Audit reflection on the H=0 and h=-0.1 event surfaces.

    Event times are compared separately as scalar observables. Comparing
    phases at a shared coordinate time is ill-conditioned at h=-0.1 because
    theta_dot is very large there: a tiny event-time discrepancy can dominate
    the phase residual even when each event phase is accurate.
    """
    lookup = {
        trajectory_key(
            row["g4"], row["initial_delta_theta"], row["initial_speed_ratio"]
        ): row
        for row in rows
    }
    fields = (
        "tau_H_zero", "N_H_zero", "x_H_zero", "V_H_zero_GeV4",
        "radiation_H_zero", "h_dot_H_zero", "tau_final",
    )
    maxima = {field: 0.0 for field in fields}
    phase_maxima = {
        "theta_H_zero_event_reflection_residual_rad": 0.0,
        "theta_final_event_reflection_residual_rad": 0.0,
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

        phase_maxima["theta_H_zero_event_reflection_residual_rad"] = max(
            phase_maxima["theta_H_zero_event_reflection_residual_rad"],
            abs(wrap_angle(
                row["theta_H_zero_unwrapped"]
                + mate["theta_H_zero_unwrapped"]
            )),
        )
        phase_maxima["theta_final_event_reflection_residual_rad"] = max(
            phase_maxima["theta_final_event_reflection_residual_rad"],
            abs(wrap_angle(
                row["theta_final_unwrapped"]
                + mate["theta_final_unwrapped"]
            )),
        )

    return len(pairs), {**maxima, **phase_maxima}

def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0].keys()), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def summarize(rows, g4_values=G4_VALUES):
    output = []
    for g4 in g4_values:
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
    parser = argparse.ArgumentParser(
        description="Run the Issue 11 Wilson-line turnaround and contraction scan."
    )
    parser.add_argument(
        "--g4",
        choices=tuple(G4_LABELS),
        help="Run only the selected gauge coupling; omit for the full 144-trajectory grid.",
    )
    parser.add_argument(
        "--refine",
        action="store_true",
        help="Run a tighter max-winding convergence check for each selected coupling.",
    )
    args = parser.parse_args()

    selected_g4 = (
        G4_VALUES if args.g4 is None else (G4_LABELS[args.g4],)
    )
    expected_trajectories = 48 * len(selected_g4)
    expected_pairs = 24 * len(selected_g4)

    series_errors = build_fast_potential()
    print("Maximum absolute fast-series discrepancies (U, U_x, U_theta):", series_errors)
    print("Selected gauge couplings:", selected_g4)

    output_dir = Path(os.environ.get("ISSUE11_OUTPUT_DIR", "research/data"))
    grid_path = output_dir / "radion_wilson_turnaround_extended_velocity_grid_2026-12-13.csv"
    summary_path = output_dir / "radion_wilson_turnaround_extended_velocity_summary_2026-12-13.csv"

    rows = []
    for g4 in selected_g4:
        for delta in DELTA_VALUES:
            for speed in SPEED_VALUES:
                row = integrate_case(float(g4), float(delta), float(speed))
                rows.append(row)

                # Keep a recoverable checkpoint even if a long matrix job is
                # interrupted before its selected coupling has finished.
                write_csv(grid_path, rows)
                print(
                    f"g4={g4:.8e} delta={delta:+.6f} speed={speed:+.3f} "
                    f"tau_H={row['tau_H_zero']:.6f} rho_H={row['radiation_H_zero']:.6e} "
                    f"Friedmann={row['maximum_Friedmann_residual']:.3e} "
                    f"continuity={row['maximum_relative_radiation_continuity_residual']:.3e} "
                    f"checkpoint_rows={len(rows)}",
                    flush=True,
                )

    if len(rows) != expected_trajectories:
        raise ArithmeticError(
            f"Expected {expected_trajectories} trajectories, got {len(rows)}"
        )

    summaries = summarize(rows, selected_g4)
    write_csv(grid_path, rows)
    write_csv(summary_path, summaries)

    # Preserve the original full-grid scan. The final audit below will use
    # refined replacements only for pairs selected by the convergence test.
    coarse_pair_count, coarse_reflection_errors = reflection_audit(rows)
    print("\n========== COARSE REFLECTION AUDIT ==========")
    print("reflection pairs:", coarse_pair_count)
    print("coarse maximum reflection discrepancies:", coarse_reflection_errors)

    audit_rows = list(rows)
    refined_rows = []
    refinement_path = output_dir / "radion_wilson_turnaround_phase_refinement_2026-12-14.csv"
    row_positions = {
        trajectory_key(
            row["g4"], row["initial_delta_theta"], row["initial_speed_ratio"]
        ): index
        for index, row in enumerate(audit_rows)
    }

    if args.refine:
        print("\n========== REFINE THE WORST REFLECTED PAIRS ==========")
        fields = (
            "tau_H_zero", "N_H_zero", "x_H_zero", "V_H_zero_GeV4",
            "radiation_H_zero", "h_dot_H_zero", "tau_final",
        )
        tight_rtol = np.full(6, 5e-14)
        tight_atol = np.full(6, 1e-15)

        for g4 in selected_g4:
            g4_rows = [row for row in rows if row["g4"] == g4]
            pair_records = reflection_pair_records(g4_rows)
            selected = {
                record["pair_key"]: {
                    "record": record,
                    "reasons": ["coarse_phase_residual"]
                    if record["phase_residual"] > REFINE_PHASE_THRESHOLD else [],
                }
                for record in pair_records
                if record["phase_residual"] > REFINE_PHASE_THRESHOLD
            }

            max_winding_row = max(
                g4_rows, key=lambda row: abs(row["net_coordinate_turns"])
            )
            max_winding_key = trajectory_key(
                max_winding_row["g4"],
                max_winding_row["initial_delta_theta"],
                max_winding_row["initial_speed_ratio"],
            )
            max_winding_pair = next(
                record for record in pair_records
                if max_winding_key in record["pair_key"]
            )
            selected.setdefault(
                max_winding_pair["pair_key"],
                {"record": max_winding_pair, "reasons": []},
            )
            if "max_winding" not in selected[max_winding_pair["pair_key"]]["reasons"]:
                selected[max_winding_pair["pair_key"]]["reasons"].append("max_winding")

            selected_records = sorted(
                selected.values(),
                key=lambda item: item["record"]["phase_residual"],
                reverse=True,
            )
            print(
                f"g4={g4:.8e}: refining {len(selected_records)} reflected pair(s) "
                f"out of {len(pair_records)}; "
                f"coarse residual threshold={REFINE_PHASE_THRESHOLD:.3e} rad"
            )

            for item in selected_records:
                record = item["record"]
                pair_rows = (record["row"], record["mate"])
                refined_pair = []

                print(
                    "selected pair:",
                    f"delta={record['row']['initial_delta_theta']:+.6f},",
                    f"speed={record['row']['initial_speed_ratio']:+.3f},",
                    f"coarse H=0 residual={record['h0_residual']:.6e},",
                    f"coarse final residual={record['final_residual']:.6e},",
                    f"reasons={','.join(item['reasons'])}",
                )

                for coarse in pair_rows:
                    tight = integrate_case(
                        g4,
                        float(coarse["initial_delta_theta"]),
                        float(coarse["initial_speed_ratio"]),
                        rtol=tight_rtol,
                        atol=tight_atol,
                        max_step=REFINE_MAX_STEP,
                        phase_order=8,
                        verify_phase_quadrature=True,
                    )

                    scalar_errors = {
                        field: relative_difference(coarse[field], tight[field])
                        for field in fields
                    }
                    phase_convergence = {
                        "H_zero": abs(wrap_angle(
                            coarse["theta_H_zero_unwrapped"]
                            - tight["theta_H_zero_unwrapped"]
                        )),
                        "final": abs(wrap_angle(
                            coarse["theta_final_unwrapped"]
                            - tight["theta_final_unwrapped"]
                        )),
                    }
                    quadrature_error = tight["phase_quadrature_order_discrepancy_rad"]

                    print(
                        f"  refined delta={tight['initial_delta_theta']:+.6f} "
                        f"speed={tight['initial_speed_ratio']:+.3f} "
                        f"turns={abs(tight['net_coordinate_turns']):.3f}"
                    )
                    print("  scalar relative discrepancies:", scalar_errors)
                    print("  coarse-to-refined phase discrepancies (rad):", phase_convergence)
                    print("  8-vs-16 point quadrature discrepancy (rad):", quadrature_error)

                    if (
                        max(phase_convergence.values()) > 1e-5
                        or max(scalar_errors.values()) > 1e-6
                        or quadrature_error > 1e-6
                    ):
                        raise ArithmeticError(
                            "Refinement convergence failed: "
                            f"g4={g4}, scalar={scalar_errors}, "
                            f"phase={phase_convergence}, quadrature={quadrature_error}"
                        )

                    key = trajectory_key(
                        tight["g4"],
                        tight["initial_delta_theta"],
                        tight["initial_speed_ratio"],
                    )
                    audit_rows[row_positions[key]] = tight
                    refined_pair.append(tight)

                    refinement_record = {
                        **tight,
                        "coarse_to_refined_H_zero_rad": phase_convergence["H_zero"],
                        "coarse_to_refined_final_rad": phase_convergence["final"],
                        "maximum_scalar_relative_discrepancy": max(scalar_errors.values()),
                        "phase_quadrature_order_discrepancy_rad": quadrature_error,
                        "refinement_max_step": REFINE_MAX_STEP,
                        "refinement_reason": ",".join(item["reasons"]),
                    }
                    refined_rows.append(refinement_record)
                    write_csv(refinement_path, refined_rows)

                refined_h0_residual = abs(wrap_angle(
                    refined_pair[0]["theta_H_zero_unwrapped"]
                    + refined_pair[1]["theta_H_zero_unwrapped"]
                ))
                refined_final_residual = abs(wrap_angle(
                    refined_pair[0]["theta_final_unwrapped"]
                    + refined_pair[1]["theta_final_unwrapped"]
                ))
                print(
                    "  refined pair residuals (rad):",
                    {"H_zero": refined_h0_residual, "final": refined_final_residual},
                )

    pair_count, reflection_errors = reflection_audit(audit_rows)
    scalar_discrepancy = max(
        value for key, value in reflection_errors.items()
        if not key.endswith("_event_reflection_residual_rad")
    )
    phase_discrepancy = max(
        value for key, value in reflection_errors.items()
        if key.endswith("_event_reflection_residual_rad")
    )
    reflection_audit_passed = (
        pair_count == expected_pairs
        and scalar_discrepancy <= 1e-7
        and phase_discrepancy <= 1e-5
    )

    print("\n========== FINAL REFLECTION AUDIT ==========")
    print("trajectories:", len(audit_rows))
    print("refined trajectories:", len(refined_rows))
    print("reflection pairs:", pair_count)
    print("maximum reflection discrepancies:", reflection_errors)
    print("maximum Friedmann residual:", max(r["maximum_Friedmann_residual"] for r in audit_rows))
    print("maximum relative radiation-continuity residual:", max(
        r["maximum_relative_radiation_continuity_residual"] for r in audit_rows
    ))
    print("minimum radiation:", min(r["minimum_radiation"] for r in audit_rows))

    if not reflection_audit_passed:
        raise ArithmeticError(
            "Reflection audit failed after pair refinement: "
            f"{pair_count} pairs, discrepancies={reflection_errors}"
        )


if __name__ == "__main__":
    main()
