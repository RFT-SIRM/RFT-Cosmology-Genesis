"""Estimate the finite Wilson-line-dependent one-loop threshold for the 4D photon.

The calculation uses the charged 5D Dirac KK tower already present in the
model. It computes the finite theta-dependent part after subtraction of the
theta-independent gauge-kinetic renormalization.

Run from the repository root with this script and
radion_kk_graviphoton_production_2026-12-13.py in research/:
    python research/wilson_line_photon_kinetic_threshold_2026-12-13.py
"""
from __future__ import annotations

import csv
import importlib.util
import math
from pathlib import Path

import numpy as np

SCRIPT_DIR = Path(__file__).resolve().parent
KK_NAME = "radion_kk_graviphoton_production_2026-12-13.py"
if (SCRIPT_DIR / KK_NAME).exists():
    KK_PATH = SCRIPT_DIR / KK_NAME
elif (Path.cwd() / "research" / KK_NAME).exists():
    KK_PATH = Path.cwd() / "research" / KK_NAME
else:
    raise FileNotFoundError(
        f"Cannot find {KK_NAME}; place this script beside it in research/ "
        "or run from the repository root."
    )

if KK_PATH.parent.name == "research":
    REPO_ROOT = KK_PATH.parent.parent
else:
    REPO_ROOT = KK_PATH.parent
OUT_CSV = REPO_ROOT / "research" / "data" / "wilson_line_photon_kinetic_threshold_2026-12-13.csv"
G4_SCAN = (1.0e-12, 1.0e-10, 1.0e-8, 1.0e-7, 1.0e-6)


def load_kk_module():
    spec = importlib.util.spec_from_file_location("kk_background_reference", KK_PATH)
    if spec is None or spec.loader is None:
        raise RuntimeError("Could not load the reference radion background module.")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def S1(x: np.ndarray | float, theta: np.ndarray | float):
    q = np.exp(-x)
    return -0.5 * np.log(1.0 - 2.0*q*np.cos(theta) + q*q)


def main():
    kk = load_kk_module()
    bg = kk.integrate_background()
    frw = kk.frw
    x = np.asarray(bg["x"], dtype=float)
    N = np.asarray(bg["N"], dtype=float)
    X = np.asarray(bg["X"], dtype=float)
    X_N = np.asarray(bg["X_N"], dtype=float)
    epsilon = np.asarray(bg["epsilon"], dtype=float)

    Lm = float(frw.L_CIRCLE * frw.M_CHARGED)
    Phi13 = x / Lm
    theta = math.pi
    q = np.exp(-x)

    # Finite Wilson-line-dependent part of the KK determinant:
    # sum_n log(M_n(theta)^2) - sum_n log(M_n(0)^2)
    # = -2 [S1(x,theta) - S1(x,0)].
    S_pi = S1(x, theta)
    S_zero = S1(x, 0.0)
    D = S_pi - S_zero

    # D(x) = -2 atanh(exp(-x)); derivatives are analytic.
    D_x = 2.0*q/(1.0-q*q)
    D_xx = -2.0*q*(1.0+q*q)/(1.0-q*q)**2
    h = D/x
    h_x = D_x/x - D/(x*x)
    h_xx = D_xx/x - 2.0*D_x/(x*x) + 2.0*D/(x**3)
    x_N = 2.0*X*x
    x_NN = 2.0*X_N*x + 4.0*X*X*x

    rows = []
    for g4 in G4_SCAN:
        # The local 4D photon coupling is g_eff = g4 / sqrt(Phi^(1/3))
        # because the tree-level Einstein-frame gauge kinetic factor is
        # Z0 proportional to Phi^(1/3).
        prefactor = g4*g4*Lm/(6.0*math.pi**2)
        delta = prefactor*h
        delta_N = prefactor*h_x*x_N
        delta_NN = prefactor*(h_xx*x_N*x_N + h_x*x_NN)

        # Linearized correction to the canonical vector pump.
        # For the tree-level U(1) zero mode, d ln I0 / dN = X.
        delta_pump = 0.5*(delta_NN + (2.0*X + 1.0 - epsilon)*delta_N)

        # A deliberately more conservative bound omits the additional
        # Einstein-frame Phi^(-1/3) suppression.
        conservative_delta = g4*g4/(6.0*math.pi**2)*D
        rows.append({
            "g4_prime": f"{g4:.8e}",
            "deltaZ_over_Z0_initial_theta_pi_minus_zero": f"{float(delta[0]):.12e}",
            "max_abs_deltaZ_over_Z0": f"{float(np.max(np.abs(delta))):.12e}",
            "max_abs_delta_pump": f"{float(np.max(np.abs(delta_pump))):.12e}",
            "conservative_max_abs_deltaZ_without_Phi_factor": f"{float(np.max(np.abs(conservative_delta))):.12e}",
        })

    # Verify first-winding angular shape against sin^2(theta/2).
    theta_grid = np.linspace(1.0e-5, math.pi, 4001)
    S_grid = S1(float(x[0]), theta_grid)
    S_ref = float(S1(float(x[0]), 0.0))
    leading = -2.0*math.exp(-float(x[0]))*np.sin(theta_grid/2.0)**2
    relative_shape_error = np.abs((S_grid-S_ref)/leading - 1.0)

    # Check the product identity numerically with a finite KK sum.
    alpha = theta/(2.0*math.pi)
    a = float(x[0])/(2.0*math.pi)
    n = np.arange(-1000000, 1000001, dtype=float)
    finite_log_difference = float(
        np.sum(np.log((n+alpha)**2+a*a) - np.log(n*n+a*a))
    )
    analytic_log_difference = -2.0*float(D[0])

    OUT_CSV.parent.mkdir(parents=True, exist_ok=True)
    with OUT_CSV.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0].keys()), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)

    print(f"x_initial: {x[0]:.12e}")
    print(f"x_final: {x[-1]:.12e}")
    print(f"Phi^(1/3)_initial: {Phi13[0]:.12e}")
    print(f"q_initial: {q[0]:.12e}")
    print(f"S1(x,pi)_initial: {S_pi[0]:.12e}")
    print(f"S1(x,pi)-S1(x,0)_initial: {D[0]:.12e}")
    print(f"max_first_harmonic_relative_error: {np.max(relative_shape_error):.12e}")
    print(f"finite_KK_log_difference_N10000: {finite_log_difference:.12e}")
    print(f"analytic_KK_log_difference: {analytic_log_difference:.12e}")
    pump_u1 = bg["X_N"] + bg["X"]**2 + (1.0-bg["epsilon"])*bg["X"]
    print(f"tree_U1_pump_min: {np.min(pump_u1):.12e}")
    print(f"tree_U1_pump_max: {np.max(pump_u1):.12e}")
    for row in rows:
        print(row)
    print(f"wrote: {OUT_CSV}")


if __name__ == "__main__":
    main()
