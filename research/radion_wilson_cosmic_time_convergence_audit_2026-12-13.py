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
DELTA = 0.0
SPEED = 0.0
T_END = 1e8

cases = (
    ("baseline", 2e-10, 2e-12, 1000.0),
    ("tight_atol", 2e-10, 2e-18, 1000.0),
    ("tight_rtol_atol", 2e-12, 2e-18, 1000.0),
    ("refined_step", 2e-12, 2e-18, 250.0),
)

initial = cosmic.make_initial_state(math.pi + DELTA, SPEED, G4)

def first_event(result, index):
    if len(result.t_events[index]) == 0:
        return None, None
    return float(result.t_events[index][0]), result.y_events[index][0]

def audit(result, left, right, count=2001):
    if right <= left:
        return (0.0, 0.0, 0.0)

    max_abs = 0.0
    max_rel = 0.0
    max_cdot = 0.0

    for tau in np.linspace(left, right, count):
        state = result.sol(float(tau))
        data = cosmic.physical_data(state, G4)
        u, theta, q, p, radiation, h, N = state

        residual = abs(data["constraint"])
        scale = max(
            h*h, q*q, p*p, abs(radiation), abs(data["v"]), 1e-30
        )
        max_abs = max(max_abs, residual)
        max_rel = max(max_rel, residual / scale)

        rhs = cosmic.cosmic_rhs(float(tau), state, G4)
        q_dot, p_dot = rhs[2], rhs[3]
        radiation_dot, h_dot = rhs[4], rhs[5]

        v_dot = (
            cosmic.SQRT6 * cosmic.M4
            * (
                q * data["Vchi"]
                + p * data["Vtheta"] / data["f"]
            )
            / (3.0 * cosmic.M4**2 * cosmic.H_ref**2)
        )
        energy_dot = (
            2*q*q_dot + 2*p*p_dot + radiation_dot + v_dot
        )
        constraint_dot = 2*h*h_dot - energy_dot
        derivative_scale = max(
            abs(2*h*h_dot), abs(energy_dot), 1e-30
        )
        max_cdot = max(
            max_cdot, abs(constraint_dot) / derivative_scale
        )

    return max_abs, max_rel, max_cdot

results = []
baseline = None

for label, rtol, atol, max_step in cases:
    print(f"\n========== {label} ==========", flush=True)

    result = solve_ivp(
        lambda tau, state: cosmic.cosmic_rhs(tau, state, G4),
        (0.0, T_END),
        initial,
        method="DOP853",
        rtol=rtol,
        atol=atol,
        max_step=max_step,
        dense_output=True,
        events=cosmic.make_events(),
    )

    if not result.success:
        raise RuntimeError(f"{label}: {result.message}")

    tau_v, state_v = first_event(result, 0)
    tau_h, state_h = first_event(result, 1)
    tau_end = float(result.t[-1])

    global_audit = audit(result, float(result.t[0]), tau_end)

    if tau_v is not None:
        before = audit(result, float(result.t[0]), tau_v)
        after = audit(result, tau_v, tau_end)
        data_v = cosmic.physical_data(state_v, G4)
        h_at_v = float(state_v[5])
        H_at_v = cosmic.H_ref * h_at_v
        N_at_v = float(state_v[6])
        x_at_v = math.exp(float(state_v[0]))
    else:
        before = (float("nan"),) * 3
        after = (float("nan"),) * 3
        data_v = {}
        h_at_v = H_at_v = N_at_v = x_at_v = float("nan")

    if tau_h is not None:
        data_h = cosmic.physical_data(state_h, G4)
        H_at_h = cosmic.H_ref * float(state_h[5])
        V_at_h = data_h["V"]
        N_at_h = float(state_h[6])
        x_at_h = math.exp(float(state_h[0]))
    else:
        H_at_h = V_at_h = N_at_h = x_at_h = float("nan")

    final = cosmic.physical_data(result.y[:, -1], G4)

    row = {
        "case": label,
        "rtol": rtol,
        "atol": atol,
        "max_step": max_step,
        "tau_end": tau_end,
        "termination": (
            "contraction_by_2_efolds" if len(result.t_events[4]) else
            "h_reached_minus_0.1" if len(result.t_events[5]) else
            "x_below_half_initial" if len(result.t_events[6]) else
            "maximum_cosmic_time"
        ),
        "tau_V_zero": tau_v if tau_v is not None else float("nan"),
        "N_V_zero": N_at_v,
        "x_V_zero": x_at_v,
        "H_V_zero_GeV": H_at_v,
        "tau_H_zero": tau_h if tau_h is not None else float("nan"),
        "N_H_zero": N_at_h,
        "x_H_zero": x_at_h,
        "V_H_zero_GeV4": V_at_h,
        "max_constraint_abs": global_audit[0],
        "max_constraint_rel": global_audit[1],
        "max_constraint_derivative_rel": global_audit[2],
        "max_constraint_rel_before_V0": before[1],
        "max_constraint_rel_after_V0": after[1],
        "constraint_final": cosmic.physical_data(
            result.y[:, -1], G4
        )["constraint"],
        "h_final": final["h"],
        "H_final_GeV": final["H"],
        "steps": len(result.t),
    }
    results.append((row, result))

    print("solver steps:", row["steps"])
    print("termination:", row["termination"])
    print("tau(V=0):", tau_v)
    print("tau(H=0):", tau_h)
    print("H at V=0 [GeV]:", H_at_v)
    print("V at H=0 [GeV^4]:", V_at_h)
    print("max relative Friedmann residual:", global_audit[1])
    print("max relative residual before V=0:", before[1])
    print("max relative residual after V=0:", after[1])
    print("max constraint-derivative residual:", global_audit[2])
    print("final h:", final["h"])

    if baseline is None:
        baseline = result
    else:
        common_end = min(float(baseline.t[-1]), tau_end)
        sample = np.linspace(0.0, common_end, 501)
        differences = [
            np.abs(baseline.sol(float(t)) - result.sol(float(t)))
            for t in sample
        ]
        maximum = np.max(np.vstack(differences), axis=0)
        print("max state differences vs baseline [u,theta,q,p,r,h,N]:")
        print(" ", [f"{v:.6e}" for v in maximum])

out = Path(
    "research/data/"
    "radion_wilson_cosmic_time_convergence_audit_2026-12-13.csv"
)
out.parent.mkdir(parents=True, exist_ok=True)
with out.open("w", encoding="utf-8", newline="") as f:
    writer = csv.DictWriter(
        f, fieldnames=list(results[0][0]), lineterminator="\n"
    )
    writer.writeheader()
    writer.writerows(row for row, _ in results)

print("\n========== CONVERGENCE SUMMARY ==========")
for row, _ in results:
    print(
        row["case"],
        "steps=", row["steps"],
        "tau_H_zero=", row["tau_H_zero"],
        "max_constraint_rel=", f'{row["max_constraint_rel"]:.9e}',
        "before_V0=", f'{row["max_constraint_rel_before_V0"]:.9e}',
        "after_V0=", f'{row["max_constraint_rel_after_V0"]:.9e}',
    )

print("\nCSV:", out)
print("No Git commit or push performed.")
