import csv
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad, solve_ivp
from scipy.optimize import brentq

ZETA5 = 1.0369277551433698852
C_RADION = math.sqrt(2.0 / 3.0)

LEVEL = 1
MASS_RATIOS = (0.03, 0.02, 0.01, 0.005)

H4_TOLERANCE = 1.0e-3
GAMMA_TOLERANCE = 0.01

M4 = 2.435e18
M_CHARGED = 1.0e10
L_CIRCLE = 3.0e-17
G_STAR = 106.75

PHASE_THRESHOLDS = (1e-2, 1e-3, 1e-4, 1e-6)
INITIAL_FACTORS = (0.9, 1.0, 1.1)

POTENTIAL_SCALE = (
    3.0 * M_CHARGED**6 * L_CIRCLE**2 / math.pi**2
)


def series_bundle(x, theta):
    if x <= 0.0:
        raise ValueError("Series argument must be positive.")

    nmax = max(64, math.ceil(45.0 / x))

    values = [[], [], [], []]

    for n in range(1, nmax + 1):
        y = n * x
        exponential = math.exp(-y)
        cosine = math.cos(n * theta)

        an = (
            exponential
            * (1.0 + y + y * y / 3.0)
            / n**5
        )

        ax = (
            -x * (1.0 + y)
            * exponential
            / (3.0 * n**3)
        )

        axx = (
            (y * y - y - 1.0)
            * exponential
            / (3.0 * n**3)
        )

        att = -n * n * an * cosine

        values[0].append(an * cosine)
        values[1].append(ax * cosine)
        values[2].append(axx * cosine)
        values[3].append(att)

    return tuple(math.fsum(row) for row in values)


def potential_data(x, r):
    charged = series_bundle(x, math.pi)
    neutral = series_bundle(r * x, 0.0)

    u = -2.0 * ZETA5 + charged[0] + 4.0 * neutral[0]
    ux = charged[1] + 4.0 * r * neutral[1]
    uxx = charged[2] + 4.0 * r * r * neutral[2]
    utt = charged[3]

    return u, ux, uxx, utt


def W_data(x, r):
    u, ux, uxx, utt = potential_data(x, r)

    w = u / x**6
    wx = ux / x**6 - 6.0 * u / x**7
    wxx = (
        uxx / x**6
        - 12.0 * ux / x**7
        + 42.0 * u / x**8
    )

    return w, wx, wxx, u, utt


def lambda_eff(x, r):
    w, wx, _, _, _ = W_data(x, r)

    if w <= 0.0:
        raise ValueError(f"Non-positive potential at x={x}, r={r}")

    return -C_RADION * x * wx / w


def gamma_eff(x, r):
    w, wx, wxx, _, _ = W_data(x, r)
    denominator = (x * wx)**2

    if w <= 0.0 or denominator <= 0.0:
        raise ValueError("Gamma requires V>0 and V_chi != 0.")

    return w * (x * wx + x * x * wxx) / denominator


def coefficient(n, x):
    y = n * x
    return (
        math.exp(-y)
        * (1.0 + y + y * y / 3.0)
        / n**5
    )


def h4_bound(x):
    a1 = coefficient(1, x)
    nmax = max(64, math.ceil(45.0 / x))

    finite = math.fsum(
        n * n * coefficient(n, x) / a1
        for n in range(2, nmax + 1)
    )

    next_n = nmax + 1
    next_term = (
        next_n**2 * coefficient(next_n, x) / a1
    )

    tail = next_term / (1.0 - math.exp(-x))
    return finite + tail


def phase_fraction(x, r):
    charged_at_zero = series_bundle(x, 0.0)[0]
    charged_at_pi = series_bundle(x, math.pi)[0]
    u = potential_data(x, r)[0]

    if u <= 0.0:
        raise ValueError("Phase fraction requires positive U.")

    return (charged_at_zero - charged_at_pi) / u


def find_h4_threshold():
    return brentq(
        lambda x: h4_bound(x) - H4_TOLERANCE,
        1.0,
        20.0,
        xtol=1e-12,
    )


def find_window(r, x_h4):
    x_zero = brentq(
        lambda x: potential_data(x, r)[0],
        1.0,
        5.0 / r,
        xtol=1e-11,
    )

    grid = np.linspace(
        x_h4,
        x_zero * (1.0 - 1e-5),
        1200,
    )

    valid = []

    for x in grid:
        u = potential_data(x, r)[0]

        if u <= 0.0:
            valid.append(False)
            continue

        lam = lambda_eff(x, r)
        gam = gamma_eff(x, r)

        valid.append(
            h4_bound(x) <= H4_TOLERANCE * (1.0 + 1e-10)
            and lam * lam > 4.0
            and abs(gam - 1.0) <= GAMMA_TOLERANCE
        )

    indices = [
        i for i, item in enumerate(valid) if item
    ]

    if not indices:
        raise ArithmeticError(f"No valid window for r={r}.")

    first = indices[0]
    last = indices[-1]

    if any(not valid[i] for i in range(first, last + 1)):
        raise ArithmeticError(
            f"Valid region is not contiguous for r={r}."
        )

    gamma_condition = (
        lambda x: abs(gamma_eff(x, r) - 1.0)
        - GAMMA_TOLERANCE
    )

    if first == 0:
        x_lower = x_h4
    else:
        x_lower = brentq(
            gamma_condition,
            grid[first - 1],
            grid[first],
            xtol=1e-11,
        )

    if last == len(grid) - 1:
        x_upper = grid[last]
    else:
        x_upper = brentq(
            gamma_condition,
            grid[last],
            grid[last + 1],
            xtol=1e-11,
        )

    return x_zero, x_lower, x_upper


def tracker_fixed_point(lam):
    X = math.sqrt(8.0 / 3.0) / lam
    Y = math.sqrt(4.0 / 3.0) / lam
    omega_r = 1.0 - X * X - Y * Y
    return X, Y, omega_r


def exponential_tracker_residual(lam=5.0):
    X, Y, omega_r = tracker_fixed_point(lam)

    common = 3.0 * X * X + 2.0 * omega_r

    Xprime = (
        -3.0 * X
        + math.sqrt(3.0 / 2.0) * lam * Y * Y
        + X * common
    )

    Yprime = Y * (
        -math.sqrt(3.0 / 2.0) * lam * X
        + common
    )

    radiation_prime = omega_r * (
        -4.0 + 6.0 * X * X + 4.0 * omega_r
    )

    return max(
        abs(Xprime),
        abs(Yprime),
        abs(radiation_prime),
    )


def integrate_frw(r, x_lower, x_upper, initial_factor=1.0):
    lam_initial = lambda_eff(x_lower, r)
    X0, Y0, omega_r0 = tracker_fixed_point(lam_initial)

    X0 *= initial_factor
    Y0 *= initial_factor
    omega_r0 = 1.0 - X0 * X0 - Y0 * Y0

    if X0 <= 0.0 or omega_r0 <= 0.0:
        raise ValueError("Initial state is outside the expanding radiation branch.")

    u_lower = math.log(x_lower)
    u_upper = math.log(x_upper)

    def rhs(u, state):
        X, Y, omega_r, N = state
        x = math.exp(u)

        if X <= 0.0 or omega_r <= 0.0:
            raise ArithmeticError("Trajectory left the selected branch.")

        lam = lambda_eff(x, r)
        common = 3.0 * X * X + 2.0 * omega_r

        Xprime = (
            -3.0 * X
            + math.sqrt(3.0 / 2.0) * lam * Y * Y
            + X * common
        )

        Yprime = Y * (
            -math.sqrt(3.0 / 2.0) * lam * X
            + common
        )

        radiation_prime = omega_r * (
            -4.0 + 6.0 * X * X + 4.0 * omega_r
        )

        du_dN = 2.0 * X

        return [
            Xprime / du_dN,
            Yprime / du_dN,
            radiation_prime / du_dN,
            1.0 / du_dN,
        ]

    solution = solve_ivp(
        rhs,
        (u_lower, u_upper),
        [X0, Y0, omega_r0, 0.0],
        method="DOP853",
        rtol=1e-9,
        atol=1e-12,
        max_step=0.02,
        dense_output=True,
    )

    if not solution.success:
        raise RuntimeError(solution.message)

    u_grid = np.linspace(u_lower, u_upper, 801)
    states = solution.sol(u_grid)

    Xs, Ys, radiation, Ns = states
    xs = np.exp(u_grid)

    omega_scalar = Xs * Xs + Ys * Ys
    closure_residual = np.max(
        np.abs(radiation - (1.0 - omega_scalar))
    )

    if closure_residual > 2e-7:
        raise ArithmeticError(
            f"Friedmann closure residual too large: {closure_residual}"
        )

    w_scalar = (
        (Xs * Xs - Ys * Ys) / omega_scalar
    )

    w_total = (
        Xs * Xs - Ys * Ys + radiation / 3.0
    )

    lambdas = np.array([
        lambda_eff(x, r) for x in xs
    ])

    gammas = np.array([
        gamma_eff(x, r) for x in xs
    ])

    bounds = np.array([
        h4_bound(x) for x in xs
    ])

    phases = np.array([
        phase_fraction(x, r) for x in xs
    ])

    X_tracker = np.sqrt(8.0 / 3.0) / lambdas
    Y_tracker = np.sqrt(4.0 / 3.0) / lambdas

    tracker_distance = np.sqrt(
        (Xs - X_tracker)**2 + (Ys - Y_tracker)**2
    )

    N_end = float(Ns[-1])

    N_quadrature = quad(
        lambda u: 1.0 / (2.0 * float(solution.sol(u)[0])),
        u_lower,
        u_upper,
        epsabs=1e-10,
        epsrel=1e-10,
    )[0]

    N_quasi_tracker = quad(
        lambda u: (
            lambda_eff(math.exp(u), r)
            / (4.0 * C_RADION)
        ),
        u_lower,
        u_upper,
        epsabs=1e-10,
        epsrel=1e-10,
    )[0]

    if abs(N_end - N_quadrature) > 2e-7:
        raise ArithmeticError(
            "The integrated e-fold count disagrees with independent quadrature."
        )

    return {
        "r": r,
        "x_lower": x_lower,
        "x_upper": x_upper,
        "u_lower": u_lower,
        "u_upper": u_upper,
        "solution": solution,
        "xs": xs,
        "u_grid": u_grid,
        "X": Xs,
        "Y": Ys,
        "Omega_r": radiation,
        "Omega_phi": omega_scalar,
        "w_phi": w_scalar,
        "w_total": w_total,
        "lambda": lambdas,
        "Gamma": gammas,
        "B": bounds,
        "phase_fraction": phases,
        "tracker_distance": tracker_distance,
        "N": Ns,
        "N_end": N_end,
        "N_quadrature": N_quadrature,
        "N_quasi_tracker": N_quasi_tracker,
        "closure_residual": float(closure_residual),
    }


def phase_crossing_N(result, r, threshold):
    x0 = result["x_lower"]
    x1 = result["x_upper"]

    value0 = phase_fraction(x0, r)
    value1 = phase_fraction(x1, r)

    if value0 <= threshold:
        return 0.0, x0

    if value1 >= threshold:
        return result["N_end"], x1

    x_cross = brentq(
        lambda x: phase_fraction(x, r) - threshold,
        x0,
        x1,
        xtol=1e-11,
    )

    u_cross = math.log(x_cross)
    state = result["solution"].sol(u_cross)
    return float(state[3]), x_cross


def endpoint_physics(result, r, index):
    x = float(result["xs"][index])
    X = float(result["X"][index])
    Y = float(result["Y"][index])
    omega_r = float(result["Omega_r"][index])

    w, _, _, u, utt = W_data(x, r)
    potential = POTENTIAL_SCALE * w

    if potential <= 0.0 or Y <= 0.0:
        raise ArithmeticError("Endpoint potential or Y is non-positive.")

    H = math.sqrt(
        potential / (3.0 * M4 * M4 * Y * Y)
    )

    rho_r = 3.0 * M4 * M4 * H * H * omega_r
    temperature = (
        30.0 * rho_r / (math.pi**2 * G_STAR)
    ) ** 0.25

    m_kk = M_CHARGED / x

    V_theta_theta = (
        POTENTIAL_SCALE * utt / x**6
    )

    if V_theta_theta <= 0.0:
        raise ArithmeticError("The Wilson-line phase curvature is not positive.")

    mtheta_over_gH = (
        x / M_CHARGED
        * math.sqrt(V_theta_theta)
        / H
    )

    Phi = (
        x / (L_CIRCLE * M_CHARGED)
    ) ** 3

    return {
        "x": x,
        "Phi": Phi,
        "V_GeV4": potential,
        "H_GeV": H,
        "m_KK_GeV": m_kk,
        "H_over_m_KK": H / m_kk,
        "T_rad_GeV": temperature,
        "T_rad_over_m_KK": temperature / m_kk,
        "mtheta_over_g4H": mtheta_over_gH,
        "Omega_phi": X * X + Y * Y,
        "Omega_r": omega_r,
        "w_phi": (X * X - Y * Y) / (X * X + Y * Y),
    }


def main():
    x_h4 = find_h4_threshold()

    tracker_residual = exponential_tracker_residual()
    if tracker_residual > 1e-12:
        raise ArithmeticError(
            f"Exact exponential tracker residual: {tracker_residual}"
        )

    summary_rows = []
    phase_rows = []
    sensitivity_rows = []

    print("RADION-RADIATION FRW INTEGRATION")
    print(f"H4 threshold x = {x_h4:.12f}")
    print(
        "Exact exponential tracker fixed-point residual = "
        f"{tracker_residual:.3e}"
    )

    for r in MASS_RATIOS:
        x_zero, x_lower, x_upper = find_window(r, x_h4)

        result = integrate_frw(r, x_lower, x_upper)
        start = endpoint_physics(result, r, 0)
        end = endpoint_physics(result, r, -1)

        field_excursion = (
            math.sqrt(3.0 / 2.0)
            * math.log(x_upper / x_lower)
        )

        quasi_difference_percent = (
            100.0
            * (result["N_end"] / result["N_quasi_tracker"] - 1.0)
        )

        row = {
            "mass_ratio_r": r,
            "x_zero_of_potential": x_zero,
            "x_window_lower": x_lower,
            "x_window_upper": x_upper,
            "FRW_efolds": result["N_end"],
            "quasi_tracker_efolds": result["N_quasi_tracker"],
            "FRW_vs_quasi_difference_percent":
                quasi_difference_percent,
            "field_excursion_over_M4": field_excursion,
            "lambda_min": float(result["lambda"].min()),
            "lambda_max": float(result["lambda"].max()),
            "Gamma_min": float(result["Gamma"].min()),
            "Gamma_max": float(result["Gamma"].max()),
            "Omega_phi_min": float(result["Omega_phi"].min()),
            "Omega_phi_max": float(result["Omega_phi"].max()),
            "w_phi_min": float(result["w_phi"].min()),
            "w_phi_max": float(result["w_phi"].max()),
            "w_total_min": float(result["w_total"].min()),
            "w_total_max": float(result["w_total"].max()),
            "max_distance_from_instant_tracker":
                float(result["tracker_distance"].max()),
            "max_H4_uniform_bound": float(result["B"].max()),
            "phase_fraction_start": start["V_GeV4"] * 0.0
                + phase_fraction(x_lower, r),
            "phase_fraction_end": phase_fraction(x_upper, r),
            "Friedmann_closure_residual":
                result["closure_residual"],
            "N_quadrature_residual":
                abs(result["N_end"] - result["N_quadrature"]),
            "H_start_GeV": start["H_GeV"],
            "H_end_GeV": end["H_GeV"],
            "H_over_KK_start": start["H_over_m_KK"],
            "H_over_KK_end": end["H_over_m_KK"],
            "T_over_KK_start": start["T_rad_over_m_KK"],
            "T_over_KK_end": end["T_rad_over_m_KK"],
            "mtheta_over_g4H_start": start["mtheta_over_g4H"],
            "mtheta_over_g4H_end": end["mtheta_over_g4H"],
            "V_start_GeV4": start["V_GeV4"],
            "V_end_GeV4": end["V_GeV4"],
            "T_rad_start_GeV": start["T_rad_GeV"],
            "T_rad_end_GeV": end["T_rad_GeV"],
        }

        summary_rows.append(row)

        print(
            f"\nr={r:.3f}: x=[{x_lower:.6f}, {x_upper:.6f}]"
        )
        print(
            f"  N_FRW={result['N_end']:.6f}, "
            f"N_quasi={result['N_quasi_tracker']:.6f}, "
            f"delta={quasi_difference_percent:+.3f}%"
        )
        print(
            f"  Omega_phi={row['Omega_phi_min']:.6f}.."
            f"{row['Omega_phi_max']:.6f}, "
            f"w_phi={row['w_phi_min']:.6f}..{row['w_phi_max']:.6f}"
        )
        print(
            f"  w_total={row['w_total_min']:.6f}.."
            f"{row['w_total_max']:.6f}, "
            f"Delta_chi/M4={field_excursion:.6f}"
        )
        print(
            f"  phase fraction={row['phase_fraction_start']:.6e}"
            f" -> {row['phase_fraction_end']:.6e}"
        )
        print(
            f"  H/mKK={start['H_over_m_KK']:.3e}"
            f" -> {end['H_over_m_KK']:.3e}"
        )

        for threshold in PHASE_THRESHOLDS:
            crossing_N, crossing_x = phase_crossing_N(
                result, r, threshold
            )

            phase_rows.append({
                "mass_ratio_r": r,
                "phase_fraction_threshold": threshold,
                "crossing_x": crossing_x,
                "FRW_efolds_until_crossing": crossing_N,
            })

        if r == 0.005:
            for factor in INITIAL_FACTORS:
                varied = integrate_frw(
                    r,
                    x_lower,
                    x_upper,
                    initial_factor=factor,
                )

                varied_start_omega = (
                    varied["Omega_phi"][0]
                )
                varied_end_omega = (
                    varied["Omega_phi"][-1]
                )

                sensitivity_rows.append({
                    "initial_XY_scale_factor": factor,
                    "initial_Omega_phi": varied_start_omega,
                    "initial_w_phi": varied["w_phi"][0],
                    "initial_Omega_r": varied["Omega_r"][0],
                    "FRW_efolds": varied["N_end"],
                    "final_Omega_phi": varied_end_omega,
                    "final_w_phi": varied["w_phi"][-1],
                    "final_w_total": varied["w_total"][-1],
                    "final_Omega_r": varied["Omega_r"][-1],
                })

    output_dir = Path("research/data")
    output_dir.mkdir(parents=True, exist_ok=True)

    outputs = [
        (
            "radion_frw_h4_tracker_2026-12-12.csv",
            summary_rows,
        ),
        (
            "radion_frw_phase_amplitude_duration_2026-12-12.csv",
            phase_rows,
        ),
        (
            "radion_frw_initial_condition_sensitivity_2026-12-12.csv",
            sensitivity_rows,
        ),
    ]

    for filename, rows in outputs:
        path = output_dir / filename

        with path.open(
            "w", encoding="utf-8", newline=""
        ) as file:
            writer = csv.DictWriter(
                file,
                fieldnames=list(rows[0].keys()),
                lineterminator="\n",
            )
            writer.writeheader()
            writer.writerows(rows)

        print(f"CSV written: {path}")

    print("\nPASS: full homogeneous radion-radiation FRW integration.")
    print("PASS: independent Friedmann closure and e-fold quadrature.")
    print("PASS: exact exponential tracker fixed-point test.")
    print(
        "SCOPE: theta is fixed at its exact symmetry point pi; "
        "angular perturbations are diagnosed, not integrated."
    )


if __name__ == "__main__":
    main()
