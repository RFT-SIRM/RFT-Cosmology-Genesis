"""Covariant Wilson-line entropy mass and superhorizon stability scan.

Uses the existing r=0.005, theta=pi FRW tracker and the two-field
Einstein-frame metric. The external radiation fluid remains prescribed.
"""
import csv
import importlib.util
import math
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parents[1]
FRW_PATH = ROOT / "research/radion_frw_h4_tracker_integration_2026-12-12.py"
SUMMARY_OUT = ROOT / "research/data/radion_wilson_entropy_mass_summary_2026-12-13.csv"
MODE_OUT = ROOT / "research/data/radion_wilson_entropy_mode_evolution_2026-12-13.csv"

spec = importlib.util.spec_from_file_location("frw_reference", FRW_PATH)
frw = importlib.util.module_from_spec(spec)
if spec is None or spec.loader is None:
    raise RuntimeError("Cannot load the reference FRW implementation.")
spec.loader.exec_module(frw)

R = 0.005
BETA = math.sqrt(2.0 / 3.0)
M4 = float(frw.M4)
M_CHARGED = float(frw.M_CHARGED)
COUPLINGS = (1e-12, 1e-10, 1e-8, math.sqrt(1e-15), 1e-7, 1e-6)
BACKGROUND_POINTS = 2001
MODE_POINTS = 2001
RTOL = 1e-10
ATOL = 1e-12
MAX_STEP = 0.01


def reproduce_background():
    x_h4 = frw.find_h4_threshold()
    _, x_lower, x_upper = frw.find_window(R, x_h4)
    result = frw.integrate_frw(R, x_lower, x_upper)

    u_grid = np.linspace(result["u_lower"], result["u_upper"], BACKGROUND_POINTS)
    X, Y, omega_r, N = result["solution"].sol(u_grid)
    x = np.exp(u_grid)

    if np.any(np.diff(N) <= 0.0):
        raise ArithmeticError("The FRW e-fold coordinate is not strictly increasing.")
    if abs(float(N[-1]) - float(result["N_end"])) > 2e-7:
        raise ArithmeticError("Dense background reconstruction disagrees with FRW N_end.")

    epsilon = 3.0 * X * X + 2.0 * omega_r
    return {
        "x": x,
        "N": np.asarray(N, dtype=float),
        "X": np.asarray(X, dtype=float),
        "Y": np.asarray(Y, dtype=float),
        "omega_r": np.asarray(omega_r, dtype=float),
        "epsilon": np.asarray(epsilon, dtype=float),
        "x_lower": float(x_lower),
        "x_upper": float(x_upper),
        "N_end": float(N[-1]),
    }


def entropy_mass_components(bg):
    x = bg["x"]
    X = bg["X"]
    Y = bg["Y"]

    V_theta_theta = np.empty_like(x)
    V_chi = np.empty_like(x)
    H2 = np.empty_like(x)

    for j, xx in enumerate(x):
        w, wx, _, _, U_theta_theta = frw.W_data(float(xx), R)
        V = float(frw.POTENTIAL_SCALE * w)
        V_x = float(frw.POTENTIAL_SCALE * wx)
        V_theta_theta[j] = (
            frw.POTENTIAL_SCALE * U_theta_theta / xx**6
        )
        H2[j] = V / (3.0 * M4 * M4 * Y[j] * Y[j])
        V_chi[j] = BETA * xx * V_x / M4

    if np.any(H2 <= 0.0):
        raise ArithmeticError("The selected FRW interval has non-positive H^2.")
    if np.any(V_theta_theta <= 0.0):
        raise ArithmeticError("The Wilson-line potential curvature is not positive.")

    # Field-space metric:
    # ds^2 = dchi^2 + f(theta)^2 dtheta^2,
    # f = (g4 L)^(-1) exp(-beta chi/M4).
    # R_field = -2 f_chichi/f = -4/(3 M4^2).
    # Along theta=pi, dot(sigma)^2=dot(chi)^2=6 M4^2 H^2 X^2.
    # Therefore (1/2) R_field dot(sigma)^2/H^2 = -4 X^2.
    curvature_over_H2 = -4.0 * X * X

    # Covariant Hessian contribution:
    # V_;ss = V_theta_theta/f^2 - beta V_chi/M4,
    # and f^(-2) = g4^2 x^2 / M_charged^2.
    connection_over_H2 = -BETA * V_chi / (M4 * H2)
    angular_unit_over_H2 = (
        x * x / (M_CHARGED * M_CHARGED)
        * V_theta_theta / H2
    )

    return {
        "H2": H2,
        "V_theta_theta": V_theta_theta,
        "V_chi": V_chi,
        "angular_unit_over_H2": angular_unit_over_H2,
        "connection_over_H2": connection_over_H2,
        "curvature_over_H2": curvature_over_H2,
    }


def integrate_entropy_mode(bg, mass_ratio):
    N = bg["N"]
    X = bg["X"]
    epsilon = bg["epsilon"]

    mass_spline = CubicSpline(N, mass_ratio)
    epsilon_spline = CubicSpline(N, epsilon)
    X_spline = CubicSpline(N, X)

    N_eval = np.linspace(float(N[0]), float(N[-1]), MODE_POINTS)
    X0 = float(X_spline(N[0]))

    # Q_s = f delta(theta). For an initial angular displacement with
    # zero coordinate angular velocity, delta(theta)_N=0 and
    # f_N/f=-2X, hence Q_s,N(0)=-2X(0)Q_s(0).
    initial = [1.0, -2.0 * X0]

    def rhs(n, state):
        q, q_n = state
        epsilon_n = float(epsilon_spline(n))
        mass_n = float(mass_spline(n))
        return [
            q_n,
            -(3.0 - epsilon_n) * q_n - mass_n * q,
        ]

    result = solve_ivp(
        rhs,
        (float(N[0]), float(N[-1])),
        initial,
        method="DOP853",
        rtol=RTOL,
        atol=ATOL,
        max_step=MAX_STEP,
        t_eval=N_eval,
    )
    if not result.success or result.y.shape[1] != len(N_eval):
        raise RuntimeError(f"Entropy-mode integration failed: {result.message}")

    q = result.y[0]
    q_n = result.y[1]
    x_eval = np.exp(np.interp(N_eval, N, np.log(bg["x"])))

    # Since f is proportional to x^(-1), delta(theta)/delta(theta)_0
    # = (Q_s/Q_s0) (x/x0).
    phase_ratio = q * x_eval / float(bg["x"][0])
    phase_velocity_ratio = (
        q_n + 2.0 * X_spline(N_eval) * q
    ) * x_eval / float(bg["x"][0])

    return {
        "N": N_eval,
        "Q_ratio": q,
        "Q_N_ratio": q_n,
        "phase_ratio": phase_ratio,
        "phase_velocity_ratio": phase_velocity_ratio,
        "nfev": int(result.nfev),
    }


def write_csv(path, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0].keys()), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def main():
    bg = reproduce_background()
    components = entropy_mass_components(bg)

    summary_rows = []
    mode_rows = []

    print("FRW interval:", bg["x_lower"], bg["x_upper"], "N=", bg["N_end"])
    print("R_field * M4^2 =", -4.0 / 3.0)

    for coupling in COUPLINGS:
        mass_ratio = (
            coupling * coupling * components["angular_unit_over_H2"]
            + components["connection_over_H2"]
            + components["curvature_over_H2"]
        )
        imin = int(np.argmin(mass_ratio))
        imax = int(np.argmax(mass_ratio))

        if float(np.min(mass_ratio)) <= 0.0:
            raise ArithmeticError(
                f"Non-positive entropy mass for g4={coupling}: "
                f"minimum={float(np.min(mass_ratio))}"
            )

        mode = integrate_entropy_mode(bg, mass_ratio)
        q_abs = np.abs(mode["Q_ratio"])
        phase_abs = np.abs(mode["phase_ratio"])

        summary = {
            "g4": float(coupling),
            "minimum_ms2_over_H2": float(mass_ratio[imin]),
            "N_at_minimum": float(bg["N"][imin]),
            "x_at_minimum": float(bg["x"][imin]),
            "maximum_ms2_over_H2": float(mass_ratio[imax]),
            "N_at_maximum": float(bg["N"][imax]),
            "ms2_over_H2_initial": float(mass_ratio[0]),
            "ms2_over_H2_final": float(mass_ratio[-1]),
            "Q_ratio_final": float(mode["Q_ratio"][-1]),
            "maximum_abs_Q_ratio": float(np.max(q_abs)),
            "phase_ratio_final": float(mode["phase_ratio"][-1]),
            "maximum_abs_phase_ratio": float(np.max(phase_abs)),
            "maximum_abs_phase_velocity_ratio": float(np.max(np.abs(mode["phase_velocity_ratio"]))),
            "solver_nfev": mode["nfev"],
            "result": "positive_entropy_mass_finite_interval",
        }
        summary_rows.append(summary)

        for j, n in enumerate(mode["N"]):
            mode_rows.append({
                "g4": float(coupling),
                "N": float(n),
                "x": float(np.exp(np.interp(n, bg["N"], np.log(bg["x"])))),
                "ms2_over_H2": float(np.interp(n, bg["N"], mass_ratio)),
                "Q_s_over_Q_s0": float(mode["Q_ratio"][j]),
                "Q_s_N_over_Q_s0": float(mode["Q_N_ratio"][j]),
                "delta_theta_over_delta_theta0": float(mode["phase_ratio"][j]),
                "delta_theta_N_over_delta_theta0": float(mode["phase_velocity_ratio"][j]),
            })

        print(
            f"g4={coupling:.8e} min(ms2/H2)={summary['minimum_ms2_over_H2']:.8e} "
            f"Qmax={summary['maximum_abs_Q_ratio']:.8e} "
            f"phase_max={summary['maximum_abs_phase_ratio']:.8e}",
            flush=True,
        )

    # Tight convergence checks for the two largest couplings, which have
    # the highest initial entropy frequencies and the largest phase transfer.
    convergence_rows = []
    for coupling in (1e-7, 1e-6):
        mass_ratio = (
            coupling * coupling * components["angular_unit_over_H2"]
            + components["connection_over_H2"]
            + components["curvature_over_H2"]
        )
        mode = integrate_entropy_mode(bg, mass_ratio)
        N_start = float(bg["N"][0])
        N_end = float(bg["N"][-1])
        X0 = float(CubicSpline(bg["N"], bg["X"])(N_start))
        mass_spline = CubicSpline(bg["N"], mass_ratio)
        eps_spline = CubicSpline(bg["N"], bg["epsilon"])

        def tight_rhs(n, state):
            q, q_n = state
            return [
                q_n,
                -(3.0 - float(eps_spline(n))) * q_n
                - float(mass_spline(n)) * q,
            ]

        tight = solve_ivp(
            tight_rhs, (N_start, N_end), [1.0, -2.0 * X0],
            method="DOP853", rtol=1e-12, atol=1e-14,
            max_step=0.0025, t_eval=[N_end],
        )
        if not tight.success or tight.y.shape[1] != 1:
            raise RuntimeError(f"Tight entropy convergence run failed for g4={coupling}.")
        x_ratio = float(bg["x"][-1] / bg["x"][0])
        coarse_phase = float(mode["phase_ratio"][-1])
        tight_phase = float(tight.y[0, -1] * x_ratio)
        relative = abs(tight_phase - coarse_phase) / max(abs(tight_phase), 1e-30)
        if relative > 1e-7:
            raise ArithmeticError(
                f"Entropy-mode convergence failed for g4={coupling}: {relative}"
            )
        convergence_rows.append({
            "g4": float(coupling),
            "coarse_phase_transfer": coarse_phase,
            "tight_phase_transfer": tight_phase,
            "relative_difference": relative,
            "coarse_nfev": int(mode["nfev"]),
            "tight_nfev": int(tight.nfev),
        })
        print(
            f"g4={coupling:.8e} refined phase transfer={tight_phase:.12e} "
            f"relative difference={relative:.3e}",
            flush=True,
        )

    if len(summary_rows) != len(COUPLINGS):
        raise ArithmeticError("Unexpected coupling summary length.")

    write_csv(SUMMARY_OUT, summary_rows)
    write_csv(MODE_OUT, mode_rows)
    write_csv(
        ROOT / "research/data/radion_wilson_entropy_mode_convergence_2026-12-13.csv",
        convergence_rows,
    )


if __name__ == "__main__":
    main()
