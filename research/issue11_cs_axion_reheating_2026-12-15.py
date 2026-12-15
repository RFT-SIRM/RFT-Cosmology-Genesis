"""Level-one 5D Abelian Chern-Simons channel on Issue #11 trajectories.

The original parity-even Einstein-Maxwell-radion action does not by itself
specify a Chern-Simons level. A single unit-charge 5D Dirac fermion has the
5D parity anomaly, so a gauge-invariant regulator requires a corresponding
half-level counterterm; after the fermion is integrated out the effective
level is integer. This file takes the smallest non-zero effective level,
k_eff=1, as an explicit UV/regulator benchmark. An allowed integer local
counterterm can shift it, including to zero. Therefore k_eff=1 is not claimed
to be uniquely predicted by the low-energy data in this repository.

Connection convention:
  D = d + i A_conn,  W = exp(i theta),  F_conn = d A_conn,
  S_CS = k_eff/(24 pi^2) int A_conn ^ F_conn ^ F_conn.

The zero-mode reduction gives:
  S_CS,4 = k_eff/(8 pi^2) int theta F_conn ^ F_conn
         = k_eff/(16 pi^2) int d^4x sqrt(-g) theta F_conn Fdual_conn.

With the Einstein-frame Maxwell coefficient
  -Phi^(1/3)/(4 g4'^2) F_conn^2,
the canonical photon coefficient is
  L = -(g_theta_gamma/4) theta F_c Fdual_c,
  g_theta_gamma = k_eff g4'^2/(4 pi^2 Phi^(1/3)).

The transverse canonical mode contains both the already-existing radion pump
and the CS helicity term:
  v_lambda'' + [k^2 - I''/I - lambda k g_theta_gamma theta'] v_lambda = 0,
  I^2 = Phi^(1/3),
  I''/[I(aH)^2] = X_N + X^2 + (1-epsilon_H) X.

The script reuses the committed 120-trajectory scan, independently
reintegrates nine representative cases, computes both CS and zero-CS
Bogoliubov coefficients for a finite adiabatic momentum band, and records a
first-order Born bound on the CS-induced amplitude difference. It does not
compute a renormalized stress tensor, thermalization, or backreaction.
"""
from __future__ import annotations

import csv
import importlib.util
import math
from pathlib import Path
from typing import Any

import numpy as np
from scipy.integrate import cumulative_trapezoid, solve_ivp, trapezoid
from scipy.interpolate import CubicSpline

ROOT = Path(__file__).resolve().parents[1]
SCAN_CSV = ROOT / "research/data/radion_wilson_nonlinear_initial_scan_2026-12-13.csv"
MOMENTUM_CSV = ROOT / "research/data/radion_wilson_angular_momentum_audit_2026-12-13.csv"
TRACKER_CSV = ROOT / "research/data/radion_frw_h4_tracker_2026-12-12.csv"
OUTPUT_CSV = ROOT / "research/data/issue11_cs_axion_reheating_2026-12-15.csv"
SUMMARY_CSV = ROOT / "research/data/issue11_cs_axion_reheating_summary_2026-12-15.csv"
NONLINEAR_MODULE = ROOT / "research/radion_wilson_twofield_nonlinear_2026-12-13.py"

M4_GEV = 2.435e18
M_CHARGED_GEV = 1.0e10
L_COORDINATE_GEV_INV = 3.0e-17
CS_LEVEL = 1
K_INITIAL_VALUES = (5.0, 10.0, 30.0, 100.0)
HELICITIES = (-1, 1)
GRID_POINTS = 1601
BACKGROUND_RTOL = 2.0e-10
BACKGROUND_ATOL = 2.0e-12
MODE_RTOL = 1.0e-10
MODE_ATOL = 1.0e-12
MODE_MAX_STEP = 0.2

# Same representative initial conditions as the committed 9-row angular
# momentum audit. The 120-case scan supplies the conservative envelope.
CASES = (
    (1.0e-8, math.pi / 4.0, 0.0),
    (1.0e-8, math.pi / 2.0, 0.0),
    (1.0e-8, 0.0, 0.01),
    (math.sqrt(1.0e-15), math.pi / 4.0, 0.0),
    (math.sqrt(1.0e-15), math.pi / 2.0, 0.0),
    (math.sqrt(1.0e-15), 0.0, 0.01),
    (1.0e-7, math.pi / 4.0, 0.0),
    (1.0e-7, math.pi / 2.0, 0.0),
    (1.0e-7, 0.0, 0.01),
)


def read_csv(path: Path) -> list[dict[str, str]]:
    if not path.is_file():
        raise FileNotFoundError(f"Missing required committed input: {path}")
    with path.open("r", encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ArithmeticError(f"Input CSV is empty: {path}")
    return rows


def write_csv(path: Path, rows: list[dict[str, Any]]) -> None:
    if not rows:
        raise ArithmeticError("Refusing to write an empty diagnostic.")
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(
            stream, fieldnames=list(rows[0]), lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)


def load_nonlinear_module():
    if not NONLINEAR_MODULE.is_file():
        raise FileNotFoundError(f"Missing existing two-field model: {NONLINEAR_MODULE}")
    spec = importlib.util.spec_from_file_location(
        "issue11_nonlinear_reference", NONLINEAR_MODULE
    )
    if spec is None or spec.loader is None:
        raise RuntimeError("Could not load the existing two-field model.")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def conservative_level_one_bounds() -> dict[float, dict[str, float]]:
    """Bound the CS coefficient using independent extrema from all 120 runs."""
    scan = read_csv(SCAN_CSV)
    tracker_rows = read_csv(TRACKER_CSV)
    momentum_rows = read_csv(MOMENTUM_CSV)

    if len(scan) != 120 or len(momentum_rows) != 9:
        raise ArithmeticError(
            f"Expected 120 trajectories and 9 momentum rows; "
            f"found {len(scan)} and {len(momentum_rows)}."
        )
    tracker = [
        row for row in tracker_rows
        if abs(float(row["mass_ratio_r"]) - 0.005) < 1e-12
    ]
    if len(tracker) != 1:
        raise ArithmeticError("Could not identify the unique r=0.005 tracker row.")
    x_lower = float(tracker[0]["x_window_lower"])
    phi13_min = x_lower / (L_COORDINATE_GEV_INV * M_CHARGED_GEV)

    groups: dict[float, list[dict[str, str]]] = {}
    for row in scan:
        groups.setdefault(float(row["g4"]), []).append(row)

    expected = (1.0e-8, math.sqrt(1.0e-15), 1.0e-7)
    bounds: dict[float, dict[str, float]] = {}
    for g4 in expected:
        rows = groups.get(g4, [])
        if len(rows) != 40 or any(row.get("status") != "completed" for row in rows):
            raise ArithmeticError(f"Incomplete 40-trajectory group at g4={g4}.")

        z_max = max(abs(float(row["max_abs_Z"])) for row in rows)
        x_max = max(float(row["x_final"]) for row in rows)
        f_min_over_m4 = M_CHARGED_GEV / (g4 * x_max * M4_GEV)
        theta_n_bound = math.sqrt(6.0) * z_max / f_min_over_m4

        # Independent extrema are multiplied deliberately conservatively.
        g_theta_gamma_max = (
            CS_LEVEL * g4 * g4 / (4.0 * math.pi**2 * phi13_min)
        )
        xi_bound = 0.5 * g_theta_gamma_max * theta_n_bound

        values = (
            z_max, x_max, f_min_over_m4, theta_n_bound,
            g_theta_gamma_max, xi_bound,
        )
        if not all(math.isfinite(v) and v >= 0.0 for v in values):
            raise ArithmeticError("Non-finite or non-physical CS envelope.")

        bounds[g4] = {
            "n_trajectories": 40.0,
            "max_abs_Z": z_max,
            "max_x": x_max,
            "min_Phi_one_third": phi13_min,
            "min_f_over_M4": f_min_over_m4,
            "max_abs_theta_N": theta_n_bound,
            "max_g_theta_gamma": g_theta_gamma_max,
            "max_abs_xi": xi_bound,
            "max_tachyonic_K": 2.0 * xi_bound,
            "effective_level_for_xi_one": 1.0 / xi_bound if xi_bound else math.inf,
        }

    # Cross-check the field-space normalization against the independent
    # momentum audit, preserving its finite-time scope.
    for row in momentum_rows:
        g4 = float(row["g4"])
        if g4 not in bounds:
            raise ArithmeticError(f"Unexpected coupling in momentum audit: {g4}.")
        if abs(float(row["final_Z"])) > bounds[g4]["max_abs_Z"] * (1.0 + 1e-10):
            raise ArithmeticError("Momentum-audit Z exceeds the 120-run envelope.")
        reported_f = float(row["final_f_over_M4"])
        if reported_f < bounds[g4]["min_f_over_M4"] * (1.0 - 2e-3):
            raise ArithmeticError("Canonical field-space normalization mismatch.")

    return bounds


def reproduce_case(nl, g4: float, delta0: float, speed0: float):
    background, _x0, x1, u0, _u1 = nl.st.prepare_background()
    n0 = float(background["solution"].sol(u0)[3])
    n1 = float(background["solution"].sol(math.log(x1))[3])
    initial, initial_data = nl.make_initial_conditions(
        math.pi + delta0, speed0, g4, background, u0
    )

    result = solve_ivp(
        lambda n, y: nl.twofield_rhs(n, y, g4),
        (n0, n1),
        initial,
        method="DOP853",
        rtol=BACKGROUND_RTOL,
        atol=BACKGROUND_ATOL,
        max_step=0.005,
        dense_output=True,
    )
    if not result.success:
        raise RuntimeError(
            f"Two-field trajectory failed (g4={g4}, delta={delta0}, "
            f"speed={speed0}): {result.message}"
        )

    n_grid = np.linspace(n0, n1, GRID_POINTS)
    states = result.sol(n_grid)
    u, _theta, X, Z, omega_r = states
    x = np.exp(u)
    y2 = 1.0 - X * X - Z * Z - omega_r
    if np.min(y2) <= 0.0 or np.min(omega_r) <= 0.0:
        raise ArithmeticError("Representative trajectory left the positive-radiation branch.")

    epsilon = 3.0 * (X * X + Z * Z) + 2.0 * omega_r
    if np.min(epsilon - 1.0) <= 0.0:
        raise ArithmeticError("K=k/(aH) is not monotone on the selected interval.")

    # The existing radion-dependent Maxwell normalization is
    # Z_U1 = Phi^(1/3), so I=sqrt(Z_U1) and d ln I/dN = X.
    phi13 = x / (L_COORDINATE_GEV_INV * M_CHARGED_GEV)
    f_theta = M_CHARGED_GEV / (g4 * x)
    theta_n = math.sqrt(6.0) * M4_GEV * Z / f_theta
    g_theta_gamma = CS_LEVEL * g4 * g4 / (4.0 * math.pi**2 * phi13)
    cs_source = g_theta_gamma * theta_n

    # Re-evaluate X_N from the actual covariant two-field RHS.
    xprime = np.empty_like(X)
    for i in range(len(n_grid)):
        xprime[i] = nl.twofield_rhs(
            float(n_grid[i]), states[:, i], g4
        )[2]
    pump = xprime + X * X + (1.0 - epsilon) * X

    # Independent derivative check of d ln(sqrt(Phi^(1/3)))/dN = X.
    dlnI_fd = np.gradient(0.5 * np.log(phi13), n_grid, edge_order=2)
    derivative_residual = float(
        np.max(np.abs(dlnI_fd[2:-2] - X[2:-2]))
    )
    if derivative_residual > 2.0e-3:
        raise ArithmeticError(
            f"Maxwell pump normalization check failed: {derivative_residual}."
        )

    k_growth = np.exp(cumulative_trapezoid(
        epsilon - 1.0, n_grid, initial=0.0
    ))
    hubble = float(initial_data["H_initial"]) * np.exp(
        -cumulative_trapezoid(epsilon, n_grid, initial=0.0)
    )
    m_kk1 = 2.0 * math.pi / (
        L_COORDINATE_GEV_INV * phi13**1.5
    )
    # First-order Born estimate for the CS-induced amplitude change.
    # This is a perturbative estimate, not a rigorous bound on the exact mode.
    first_order_born_amplitude_estimate = 0.5 * float(
        trapezoid(np.abs(cs_source), x=n_grid)
    )
    max_physical_momentum_over_first_kk = max(
        float(np.max(k0 * k_growth * hubble / m_kk1))
        for k0 in K_INITIAL_VALUES
    )
    return {
        "N": n_grid,
        "epsilon_H": epsilon,
        "pump": pump,
        "theta_N": theta_n,
        "g_theta_gamma": g_theta_gamma,
        "cs_source": cs_source,
        "xi": 0.5 * cs_source,
        "K_growth": k_growth,
        "H": hubble,
        "m_KK1": m_kk1,
        "max_physical_momentum_over_first_KK": max_physical_momentum_over_first_kk,
        "first_order_born_amplitude_estimate": first_order_born_amplitude_estimate,
        "max_abs_xi": float(np.max(np.abs(0.5 * cs_source))),
        "max_abs_pump": float(np.max(np.abs(pump))),
        "max_wkb_ratio_for_K5": float(
            np.max(np.abs(pump)) / (min(K_INITIAL_VALUES) ** 2)
        ),
        "pump_derivative_residual": derivative_residual,
        "x_initial": float(x[0]),
        "x_final": float(x[-1]),
        "H_initial": float(hubble[0]),
    }


def integrate_mode(
    n_grid: np.ndarray,
    epsilon: np.ndarray,
    pump: np.ndarray,
    cs_source: np.ndarray,
    k_initial: float,
    helicity: int,
    *,
    include_cs: bool,
) -> dict[str, Any]:
    """Integrate canonical v_lambda in s=k eta and project WKB2 in/out modes."""
    n0 = float(n_grid[0])
    n1 = float(n_grid[-1])
    k_profile = k_initial * np.exp(cumulative_trapezoid(
        epsilon - 1.0, n_grid, initial=0.0
    ))
    eps_spline = CubicSpline(n_grid, epsilon)
    pump_spline = CubicSpline(n_grid, pump)
    cs_spline = CubicSpline(n_grid, cs_source)

    source = cs_source if include_cs else np.zeros_like(cs_source)
    omega2_profile = 1.0 - pump / (k_profile**2)
    if include_cs:
        omega2_profile -= helicity * source / k_profile
    if np.min(omega2_profile) <= 0.0:
        raise ArithmeticError(
            f"Non-positive helicity frequency squared: K0={k_initial}, "
            f"helicity={helicity}, include_cs={include_cs}."
        )

    omega_profile = np.sqrt(omega2_profile)
    omega_spline = CubicSpline(n_grid, omega_profile)
    omega_n = omega_spline.derivative()(n_grid)
    omega_nn = omega_spline.derivative(2)(n_grid)
    dlnK = epsilon - 1.0
    omega_s = omega_n / k_profile
    omega_ss = (omega_nn - dlnK * omega_n) / (k_profile**2)

    wkb = (
        omega_profile
        - omega_ss / (4.0 * omega_profile**2)
        + 3.0 * omega_s**2 / (8.0 * omega_profile**3)
    )
    if np.any(wkb <= 0.0):
        raise ArithmeticError("Second-order adiabatic frequency is non-positive.")
    wkb_spline = CubicSpline(n_grid, wkb)
    wkb_n_spline = wkb_spline.derivative()

    w0 = float(wkb[0])
    w_s0 = float(wkb_n_spline(n0)) / k_initial
    v0 = 1.0 / math.sqrt(2.0 * w0)
    v_s0 = (-w_s0 / (2.0 * w0) - 1j * w0) * v0

    def rhs(_s: float, state: np.ndarray):
        n, k, v_re, v_im, vs_re, vs_im = map(float, state)
        n_eval = min(max(n, n0), n1)
        eps = float(eps_spline(n_eval))
        pump_n = float(pump_spline(n_eval))
        source_n = float(cs_spline(n_eval)) if include_cs else 0.0
        omega2 = 1.0 - pump_n / (k * k) - helicity * source_n / k
        if omega2 <= 0.0:
            raise ArithmeticError("Mode crossed into a tachyonic interval.")
        return [
            1.0 / k,
            eps - 1.0,
            vs_re,
            vs_im,
            -omega2 * v_re,
            -omega2 * v_im,
        ]

    def endpoint(_s: float, state: np.ndarray):
        return float(state[0]) - n1
    endpoint.terminal = True
    endpoint.direction = 1

    result = solve_ivp(
        rhs,
        (0.0, 1.0e8),
        [
            n0, k_initial,
            float(v0), 0.0,
            float(v_s0.real), float(v_s0.imag),
        ],
        method="DOP853",
        rtol=MODE_RTOL,
        atol=MODE_ATOL,
        max_step=MODE_MAX_STEP,
        events=endpoint,
    )
    if not result.success or len(result.t_events[0]) != 1:
        raise RuntimeError(
            f"Gauge mode failed (K0={k_initial}, helicity={helicity}, "
            f"include_cs={include_cs}): {result.message}"
        )

    n_f, k_f, vr, vi, vsr, vsi = map(float, result.y[:, -1])
    v = vr + 1j * vi
    v_s = vsr + 1j * vsi

    w_f = float(wkb_spline(n1))
    w_s_f = float(wkb_n_spline(n1)) / k_f
    u_f = 1.0 / math.sqrt(2.0 * w_f)
    u_s_f = (-w_s_f / (2.0 * w_f) - 1j * w_f) * u_f

    beta = (u_f * v_s - u_s_f * v) / 1j
    alpha = (v * np.conjugate(u_s_f) - v_s * np.conjugate(u_f)) / 1j
    wronskian = -float(np.imag(np.conjugate(v) * v_s))
    adiabaticity = float(np.max(np.abs(omega_s) / omega_profile**2))
    return {
        "beta": beta,
        "alpha": alpha,
        "K_final": k_f,
        "minimum_omega_squared": float(np.min(omega2_profile)),
        "maximum_wkb_adiabaticity": adiabaticity,
        "wronskian_residual": abs(wronskian - 0.5),
        "bogoliubov_identity_residual": abs(
            abs(alpha)**2 - abs(beta)**2 - 1.0
        ),
        "beta_squared": float(abs(beta)**2),
        "solver_nfev": int(result.nfev),
    }


def main() -> None:
    bounds = conservative_level_one_bounds()
    nl = load_nonlinear_module()

    global_xi_bound = max(row["max_abs_xi"] for row in bounds.values())
    global_tachyonic_k = 2.0 * global_xi_bound
    if global_tachyonic_k >= min(K_INITIAL_VALUES):
        raise ArithmeticError("The conservative CS tachyonic interval reaches the tested adiabatic band.")

    print("5D ABELIAN CHERN-SIMONS WILSON-LINE CHANNEL")
    print(f"effective level k_CS = {CS_LEVEL}")
    print("g_theta_gamma(N) = k_CS * g4'^2 / (4 pi^2 Phi^(1/3))")
    print(f"global conservative max |xi| over 120 trajectories = {global_xi_bound:.12e}")
    print(f"global conservative tachyonic K ceiling = {global_tachyonic_k:.12e}")

    output_rows: list[dict[str, Any]] = []
    summary_rows: list[dict[str, Any]] = []

    for case_index, (g4, delta0, speed0) in enumerate(CASES, start=1):
        bg = reproduce_case(nl, g4, delta0, speed0)
        xi_case = bg["max_abs_xi"]
        if xi_case > bounds[g4]["max_abs_xi"] * (1.0 + 3e-4):
            raise ArithmeticError("Reproduced trajectory exceeds the 120-case CS envelope.")
        if bg["first_order_born_amplitude_estimate"] >= 1e-10:
            raise ArithmeticError("The level-one CS perturbation is not negligible.")

        summary_rows.append({
            "case_index": case_index,
            "g4_prime": g4,
            "initial_phase_offset": delta0,
            "initial_canonical_speed_ratio": speed0,
            "N_duration": float(bg["N"][-1] - bg["N"][0]),
            "x_initial": bg["x_initial"],
            "x_final": bg["x_final"],
            "max_abs_xi": xi_case,
            "max_abs_pump": bg["max_abs_pump"],
            "first_order_born_amplitude_estimate": bg["first_order_born_amplitude_estimate"],
            "first_order_born_occupation_estimate": bg["first_order_born_amplitude_estimate"]**2,
            "max_physical_momentum_over_first_KK": bg["max_physical_momentum_over_first_KK"],
            "pump_derivative_residual": bg["pump_derivative_residual"],
        })

        for k_initial in K_INITIAL_VALUES:
            # CS-free reference: the radion-dependent Maxwell pump is retained.
            reference = integrate_mode(
                bg["N"], bg["epsilon_H"], bg["pump"], bg["cs_source"],
                k_initial, 1, include_cs=False,
            )
            if reference["wronskian_residual"] > 2e-7:
                raise ArithmeticError("CS-free Wronskian drift exceeded tolerance.")
            if reference["bogoliubov_identity_residual"] > 2e-6:
                raise ArithmeticError("CS-free Bogoliubov identity failed.")
            if reference["maximum_wkb_adiabaticity"] > 2e-2:
                raise ArithmeticError("CS-free initial state is not in the adiabatic band.")

            for helicity in HELICITIES:
                mode = integrate_mode(
                    bg["N"], bg["epsilon_H"], bg["pump"], bg["cs_source"],
                    k_initial, helicity, include_cs=True,
                )
                if mode["minimum_omega_squared"] <= 0.0:
                    raise ArithmeticError("A CS helicity mode became tachyonic.")
                if mode["wronskian_residual"] > 2e-7:
                    raise ArithmeticError("CS mode Wronskian drift exceeded tolerance.")
                if mode["bogoliubov_identity_residual"] > 2e-6:
                    raise ArithmeticError("CS Bogoliubov normalization identity failed.")
                if mode["maximum_wkb_adiabaticity"] > 2e-2:
                    raise ArithmeticError("CS initial state is not in the adiabatic band.")

                delta_beta = abs(mode["beta"] - reference["beta"])
                output_rows.append({
                    "case_index": case_index,
                    "g4_prime": g4,
                    "initial_phase_offset": delta0,
                    "initial_canonical_speed_ratio": speed0,
                    "CS_level": CS_LEVEL,
                    "K_initial": k_initial,
                    "helicity": helicity,
                    "K_final": mode["K_final"],
                    "minimum_omega_squared": mode["minimum_omega_squared"],
                    "maximum_wkb_adiabaticity": mode["maximum_wkb_adiabaticity"],
                    "beta_squared_CS": mode["beta_squared"],
                    "beta_squared_no_CS": reference["beta_squared"],
                    "abs_beta_difference_CS_vs_no_CS": delta_beta,
                    "first_order_born_amplitude_estimate_CS": bg["first_order_born_amplitude_estimate"],
                    "first_order_born_occupation_estimate_CS": bg["first_order_born_amplitude_estimate"]**2,
                    "max_abs_xi": xi_case,
                    "tachyonic_K_ceiling": 2.0 * xi_case,
                    "max_physical_momentum_over_first_KK": bg["max_physical_momentum_over_first_KK"],
                    "wronskian_residual": mode["wronskian_residual"],
                    "bogoliubov_identity_residual": mode["bogoliubov_identity_residual"],
                    "trajectory_efolds": float(bg["N"][-1] - bg["N"][0]),
                })

    for g4 in sorted(bounds):
        b = bounds[g4]
        summary_rows.append({
            "case_index": "120-trajectory-conservative-envelope",
            "g4_prime": g4,
            "initial_phase_offset": "",
            "initial_canonical_speed_ratio": "",
            "N_duration": "",
            "x_initial": "",
            "x_final": b["max_x"],
            "max_abs_xi": b["max_abs_xi"],
            "max_abs_pump": "",
            "first_order_born_amplitude_estimate": "",
            "first_order_born_occupation_estimate": "",
            "max_physical_momentum_over_first_KK": "",
            "pump_derivative_residual": "",
        })

    write_csv(OUTPUT_CSV, output_rows)
    write_csv(SUMMARY_CSV, summary_rows)
    print(f"finite-band helicity rows: {len(output_rows)}")
    print(f"maximum CS first-order Born occupation estimate: {max(r['first_order_born_occupation_estimate_CS'] for r in output_rows):.12e}")
    print(f"maximum CS/zero-CS |delta beta|: {max(r['abs_beta_difference_CS_vs_no_CS'] for r in output_rows):.12e}")
    print(f"wrote: {OUTPUT_CSV}")
    print(f"wrote: {SUMMARY_CSV}")
    print("PASS: level-one CS term does not produce a tachyonic band in the tested modes.")
    print("SCOPE: k_eff=1 UV/regulator benchmark; finite adiabatic band; no stress tensor, thermalization or backreaction.")


if __name__ == "__main__":
    main()
