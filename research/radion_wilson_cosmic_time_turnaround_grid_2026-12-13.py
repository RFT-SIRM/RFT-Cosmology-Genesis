import csv
import importlib.util
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

source = Path("research/radion_wilson_cosmic_time_continuation_2026-12-13.py")
spec = importlib.util.spec_from_file_location("cosmic", source)
cosmic = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cosmic)

g4_values = (1e-8, math.sqrt(1e-15), 1e-7)
delta_values = np.linspace(-math.pi, math.pi, 8, endpoint=False)
speed_values = (-0.02, -0.01, 0.0, 0.01, 0.02)

RTOL = 2e-10
ATOL = np.array([1e-12, 1e-12, 1e-14, 1e-14, 1e-14, 1e-12])
MAX_STEP = 500.0
T_END = 1e8

def unpack(state, g4):
    u, theta, q, p, h, N = map(float, state)
    probe = [u, theta, q, p, 0.0, h, N]
    probe_data = cosmic.physical_data(probe, g4)
    radiation = probe_data["constraint"]
    legacy = [u, theta, q, p, radiation, h, N]
    return radiation, legacy, cosmic.physical_data(legacy, g4)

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
        contraction_limit, negative_hubble_limit, small_radius_limit
    ]

def integrate_case(g4, delta, speed):
    full_initial = cosmic.make_initial_state(
        math.pi + float(delta), float(speed), float(g4)
    )
    initial = np.array([
        full_initial[0], full_initial[1], full_initial[2],
        full_initial[3], full_initial[5], full_initial[6]
    ], dtype=float)

    radiation_initial, _, _ = unpack(initial, g4)
    if radiation_initial <= 0:
        raise ArithmeticError("Initial reconstructed radiation is non-positive.")

    def rhs(tau, state):
        _, legacy, _ = unpack(state, g4)
        full = cosmic.cosmic_rhs(tau, legacy, g4)
        return [full[0], full[1], full[2], full[3], full[5], full[6]]

    result = solve_ivp(
        rhs,
        (0.0, T_END),
        initial,
        method="DOP853",
        rtol=RTOL,
        atol=ATOL,
        max_step=MAX_STEP,
        dense_output=True,
        events=make_events(g4, initial),
    )
    if not result.success:
        raise RuntimeError(result.message)

    def event(index):
        if len(result.t_events[index]) == 0:
            return None, None
        return float(result.t_events[index][0]), result.y_events[index][0]

    tau_v, state_v = event(0)
    tau_h, state_h = event(1)
    tau_r, state_r = event(2)

    max_constraint = 0.0
    max_continuity_abs = 0.0
    max_continuity_rel = 0.0
    min_radiation = float("inf")
    min_h = float("inf")

    for tau in np.linspace(result.t[0], result.t[-1], 601):
        state = result.sol(float(tau))
        radiation, legacy, data = unpack(state, g4)
        u, theta, q, p, h, N = map(float, state)

        min_radiation = min(min_radiation, radiation)
        min_h = min(min_h, h)
        max_constraint = max(max_constraint, abs(data["constraint"]))

        full = cosmic.cosmic_rhs(float(tau), legacy, g4)
        q_dot, p_dot, radiation_dot, h_dot = (
            full[2], full[3], full[4], full[5]
        )

        v_dot = (
            cosmic.SQRT6 * cosmic.M4
            * (q * data["Vchi"] + p * data["Vtheta"] / data["f"])
            / (3.0 * cosmic.M4**2 * cosmic.H_ref**2)
        )

        radiation_dot_constraint = (
            2.0 * h * h_dot - 2.0 * q * q_dot
            - 2.0 * p * p_dot - v_dot
        )
        radiation_dot_fluid = -4.0 * h * radiation
        residual = abs(radiation_dot_constraint - radiation_dot_fluid)
        scale = max(
            abs(radiation_dot_constraint), abs(radiation_dot_fluid),
            abs(2*h*h_dot), abs(2*q*q_dot), abs(2*p*p_dot),
            abs(v_dot), 1e-30
        )
        max_continuity_abs = max(max_continuity_abs, residual)
        max_continuity_rel = max(max_continuity_rel, residual / scale)

    def event_data(state):
        if state is None:
            return {}
        radiation, legacy, data = unpack(state, g4)
        full = cosmic.cosmic_rhs(0.0, legacy, g4)
        return {
            "N": float(state[5]),
            "x": data["x"],
            "theta": float(state[1]),
            "q": float(state[2]),
            "p": float(state[3]),
            "h": float(state["4"]) if False else float(state[4]),
            "H_GeV": cosmic.H_ref * float(state[4]),
            "V_GeV4": data["V"],
            "radiation": radiation,
            "h_dot": full[5],
        }

    v = event_data(state_v)
    h = event_data(state_h)
    final_radiation, _, final_data = unpack(result.y[:, -1], g4)

    termination = (
        "radiation_zero" if len(result.t_events[2]) else
        "two_efolds_contraction" if len(result.t_events[3]) else
        "h_minus_0.1" if len(result.t_events[4]) else
        "half_initial_radius" if len(result.t_events[5]) else
        "maximum_time"
    )

    row = {
        "g4": g4,
        "initial_delta_theta": delta,
        "initial_speed_ratio": speed,
        "status": termination,
        "tau_final": float(result.t[-1]),
        "N_final": final_data["N"],
        "x_final": final_data["x"],
        "H_final_GeV": final_data["H"],
        "radiation_final": final_radiation,
        "tau_V_zero": tau_v if tau_v is not None else float("nan"),
        "N_V_zero": v.get("N", float("nan")),
        "x_V_zero": v.get("x", float("nan")),
        "H_V_zero_GeV": v.get("H_GeV", float("nan")),
        "radiation_V_zero": v.get("radiation", float("nan")),
        "tau_H_zero": tau_h if tau_h is not None else float("nan"),
        "N_H_zero": h.get("N", float("nan")),
        "x_H_zero": h.get("x", float("nan")),
        "theta_H_zero_wrapped": (
            float(h["theta"] % (2.0 * math.pi)) if h else float("nan")
        ),
        "q_H_zero": h.get("q", float("nan")),
        "p_H_zero": h.get("p", float("nan")),
        "V_H_zero_GeV4": h.get("V_GeV4", float("nan")),
        "radiation_H_zero": h.get("radiation", float("nan")),
        "h_dot_H_zero": h.get("h_dot", float("nan")),
        "tau_radiation_zero": tau_r if tau_r is not None else float("nan"),
        "minimum_radiation": min_radiation,
        "minimum_h": min_h,
        "max_friedmann_residual": max_constraint,
        "max_radiation_continuity_abs": max_continuity_abs,
        "max_radiation_continuity_rel": max_continuity_rel,
        "solver_steps": len(result.t),
    }
    return row

rows = []
for g4 in g4_values:
    for delta in delta_values:
        for speed in speed_values:
            print(
                f"CASE g4={g4:.8e} delta={delta:+.6f} speed={speed:+.4f}",
                flush=True
            )
            try:
                row = integrate_case(float(g4), float(delta), float(speed))
            except Exception as exc:
                row = {
                    "g4": float(g4),
                    "initial_delta_theta": float(delta),
                    "initial_speed_ratio": float(speed),
                    "status": "exception",
                    "error": f"{type(exc).__name__}: {exc}",
                }
            rows.append(row)
            print(
                "  status:", row["status"],
                "H-zero:", row.get("tau_H_zero", "NA"),
                flush=True
            )

out = Path(
    "research/data/"
    "radion_wilson_cosmic_time_turnaround_grid_2026-12-13.csv"
)
out.parent.mkdir(parents=True, exist_ok=True)
fields = sorted({k for r in rows for k in r})
with out.open("w", encoding="utf-8", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=fields, lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)

print("\n========== TURNAROUND GRID SUMMARY ==========")
print("total trajectories:", len(rows))
print("exceptions:", sum(r["status"] == "exception" for r in rows))

for g4 in g4_values:
    group = [r for r in rows if r["g4"] == g4]
    turned = [r for r in group if math.isfinite(float(r.get("tau_H_zero", "nan")))]
    positive = [r for r in turned if float(r["radiation_H_zero"]) > 0]
    print(f"\ng4={g4:.8e}")
    print("  H=0 crossings:", len(turned), "/", len(group))
    print("  with positive radiation:", len(positive))
    if turned:
        print(
            "  tau(H=0):",
            min(float(r["tau_H_zero"]) for r in turned),
            "..",
            max(float(r["tau_H_zero"]) for r in turned)
        )
        print(
            "  N(H=0):",
            min(float(r["N_H_zero"]) for r in turned),
            "..",
            max(float(r["N_H_zero"]) for r in turned)
        )
        print(
            "  x(H=0):",
            min(float(r["x_H_zero"]) for r in turned),
            "..",
            max(float(r["x_H_zero"]) for r in turned)
        )
        print(
            "  V(H=0):",
            min(float(r["V_H_zero_GeV4"]) for r in turned),
            "..",
            max(float(r["V_H_zero_GeV4"]) for r in turned)
        )

valid = [r for r in rows if r["status"] != "exception"]
print("\nmax Friedmann residual:", max(
    float(r["max_friedmann_residual"]) for r in valid
))
print("max relative radiation continuity residual:", max(
    float(r["max_radiation_continuity_rel"]) for r in valid
))
print("non-completed rows:")
for r in rows:
    if r["status"] == "exception":
        print(r)
print("CSV:", out)
print("No Git commit or push performed.")
