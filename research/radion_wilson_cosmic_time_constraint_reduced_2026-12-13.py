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

G4 = 1e-8
DELTA0 = 0.0
SPEED0 = 0.0
T_END = 1e8

full_initial = cosmic.make_initial_state(math.pi + DELTA0, SPEED0, G4)
initial = np.array([
    full_initial[0],
    full_initial[1],
    full_initial[2],
    full_initial[3],
    full_initial[5],
    full_initial[6],
], dtype=float)

def unpack(state):
    u, theta, q, p, h, N = map(float, state)
    probe = [u, theta, q, p, 0.0, h, N]
    probe_data = cosmic.physical_data(probe, G4)
    radiation = probe_data["constraint"]
    legacy_state = [u, theta, q, p, radiation, h, N]
    data = cosmic.physical_data(legacy_state, G4)
    return radiation, legacy_state, data

radiation_initial, _, _ = unpack(initial)
assert radiation_initial > 0.0
assert abs(radiation_initial - full_initial[4]) < 1e-11

def rhs(tau, state):
    radiation, legacy_state, _ = unpack(state)
    full_rhs = cosmic.cosmic_rhs(tau, legacy_state, G4)
    return [
        full_rhs[0],
        full_rhs[1],
        full_rhs[2],
        full_rhs[3],
        full_rhs[5],
        full_rhs[6],
    ]

def potential_zero(tau, state):
    x = math.exp(float(state[0]))
    return cosmic.nl.potential_value(x, float(state[1]))

potential_zero.direction = -1
potential_zero.terminal = False

def hubble_zero(tau, state):
    return float(state[4])

hubble_zero.direction = -1
hubble_zero.terminal = False

def radiation_zero(tau, state):
    return unpack(state)[0]

radiation_zero.direction = -1
radiation_zero.terminal = True

def contraction_limit(tau, state):
    return float(state[5]) - (float(initial[5]) - 2.0)

contraction_limit.direction = -1
contraction_limit.terminal = True

def negative_hubble_limit(tau, state):
    return float(state[4]) + 0.1

negative_hubble_limit.direction = -1
negative_hubble_limit.terminal = True

x_initial = math.exp(float(initial[0]))

def small_radius_limit(tau, state):
    return float(state[0]) - math.log(0.5 * x_initial)

small_radius_limit.direction = -1
small_radius_limit.terminal = True

events = [
    potential_zero,
    hubble_zero,
    radiation_zero,
    contraction_limit,
    negative_hubble_limit,
    small_radius_limit,
]

result = solve_ivp(
    rhs,
    (0.0, T_END),
    initial,
    method="DOP853",
    rtol=2e-10,
    atol=np.array([1e-12, 1e-12, 1e-14, 1e-14, 1e-14, 1e-12]),
    max_step=500.0,
    dense_output=True,
    events=events,
)

if not result.success:
    raise RuntimeError(result.message)

def event_state(index):
    if len(result.t_events[index]) == 0:
        return None, None
    return float(result.t_events[index][0]), result.y_events[index][0]

tau_v, state_v = event_state(0)
tau_h, state_h = event_state(1)
tau_r, state_r = event_state(2)

sample_times = np.linspace(float(result.t[0]), float(result.t[-1]), 4001)
max_constraint = 0.0
max_radiation_continuity_abs = 0.0
max_radiation_continuity_rel = 0.0
min_radiation = float("inf")
min_h = float("inf")

for tau in sample_times:
    state = result.sol(float(tau))
    radiation, legacy_state, data = unpack(state)

    u, theta, q, p, h, N = map(float, state)
    min_radiation = min(min_radiation, radiation)
    min_h = min(min_h, h)
    max_constraint = max(max_constraint, abs(data["constraint"]))

    full_rhs = cosmic.cosmic_rhs(float(tau), legacy_state, G4)
    q_dot, p_dot = full_rhs[2], full_rhs[3]
    h_dot = full_rhs[5]

    v_dot = (
        cosmic.SQRT6 * cosmic.M4
        * (
            q * data["Vchi"]
            + p * data["Vtheta"] / data["f"]
        )
        / (3.0 * cosmic.M4**2 * cosmic.H_ref**2)
    )

    radiation_dot_from_constraint = (
        2.0 * h * h_dot
        - 2.0 * q * q_dot
        - 2.0 * p * p_dot
        - v_dot
    )
    radiation_dot_from_fluid = -4.0 * h * radiation

    residual = abs(
        radiation_dot_from_constraint - radiation_dot_from_fluid
    )
    scale = max(
        abs(radiation_dot_from_constraint),
        abs(radiation_dot_from_fluid),
        abs(2.0 * h * h_dot),
        abs(2.0 * q * q_dot),
        abs(2.0 * p * p_dot),
        abs(v_dot),
        1e-30,
    )

    max_radiation_continuity_abs = max(
        max_radiation_continuity_abs, residual
    )
    max_radiation_continuity_rel = max(
        max_radiation_continuity_rel, residual / scale
    )

def event_summary(state):
    if state is None:
        return {
            "H_GeV": float("nan"),
            "V_GeV4": float("nan"),
            "radiation": float("nan"),
            "N": float("nan"),
            "x": float("nan"),
            "h_dot": float("nan"),
        }

    radiation, legacy_state, data = unpack(state)
    full_rhs = cosmic.cosmic_rhs(0.0, legacy_state, G4)
    return {
        "H_GeV": cosmic.H_ref * float(state[4]),
        "V_GeV4": data["V"],
        "radiation": radiation,
        "N": float(state[5]),
        "x": data["x"],
        "h_dot": full_rhs[5],
    }

v_summary = event_summary(state_v)
h_summary = event_summary(state_h)

termination = (
    "radiation_reached_zero" if len(result.t_events[2]) else
    "contraction_by_2_efolds" if len(result.t_events[3]) else
    "h_reached_minus_0.1" if len(result.t_events[4]) else
    "radius_below_half_initial" if len(result.t_events[5]) else
    "maximum_cosmic_time"
)

row = {
    "g4": G4,
    "initial_delta_theta": DELTA0,
    "initial_speed_ratio": SPEED0,
    "rtol": 2e-10,
    "max_step": 500.0,
    "termination": termination,
    "tau_final": float(result.t[-1]),
    "N_final": float(result.y[5, -1]),
    "x_final": math.exp(float(result.y[0, -1])),
    "H_final_GeV": cosmic.H_ref * float(result.y[4, -1]),
    "tau_first_V_zero": tau_v if tau_v is not None else float("nan"),
    "H_at_V_zero_GeV": v_summary["H_GeV"],
    "radiation_at_V_zero": v_summary["radiation"],
    "N_at_V_zero": v_summary["N"],
    "tau_first_H_zero": tau_h if tau_h is not None else float("nan"),
    "V_at_H_zero_GeV4": h_summary["V_GeV4"],
    "radiation_at_H_zero": h_summary["radiation"],
    "N_at_H_zero": h_summary["N"],
    "x_at_H_zero": h_summary["x"],
    "h_dot_at_H_zero": h_summary["h_dot"],
    "tau_radiation_zero": tau_r if tau_r is not None else float("nan"),
    "minimum_radiation": min_radiation,
    "minimum_h": min_h,
    "maximum_algebraic_constraint_residual": max_constraint,
    "maximum_radiation_continuity_absolute_residual": max_radiation_continuity_abs,
    "maximum_radiation_continuity_relative_residual": max_radiation_continuity_rel,
    "solver_steps": len(result.t),
}

out = Path(
    "research/data/"
    "radion_wilson_cosmic_time_constraint_reduced_2026-12-13.csv"
)
out.parent.mkdir(parents=True, exist_ok=True)

with out.open("w", encoding="utf-8", newline="") as f:
    writer = csv.DictWriter(
        f, fieldnames=list(row), lineterminator="\n"
    )
    writer.writeheader()
    writer.writerow(row)

print("========== CONSTRAINT-REDUCED COSMIC-TIME RUN ==========")
print("Radiation is reconstructed algebraically from Friedmann.")
print("Initial radiation:", radiation_initial)
print("Termination:", termination)
print("Solver steps:", len(result.t))
print("First V=0 tau:", tau_v)
print("H at V=0 [GeV]:", v_summary["H_GeV"])
print("Radiation at V=0:", v_summary["radiation"])
print("First H=0 tau:", tau_h)
print("Potential at H=0 [GeV^4]:", h_summary["V_GeV4"])
print("Radiation at H=0:", h_summary["radiation"])
print("N at H=0:", h_summary["N"])
print("x at H=0:", h_summary["x"])
print("h derivative at H=0:", h_summary["h_dot"])
print("First radiation-zero tau:", tau_r)
print("Minimum radiation:", min_radiation)
print("Minimum signed h:", min_h)
print("Maximum algebraic Friedmann residual:", max_constraint)
print("Maximum radiation continuity residual:", max_radiation_continuity_abs)
print("Maximum relative radiation continuity residual:", max_radiation_continuity_rel)
print("CSV:", out)
print("No Git commit or push performed.")
