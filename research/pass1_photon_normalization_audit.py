from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))

from src.cosmology import (  # noqa: E402
    C_KM_S,
    H0,
    OMEGA_B,
    OMEGA_GAMMA,
    OMEGA_M,
    OMEGA_NU,
    Z_STAR,
    E,
    R,
    comoving_distance,
    q_m,
    sound_horizon,
    sound_speed,
    theta_s,
)
from src.model import invariant  # noqa: E402

T_CMB_K = 2.725
T_CMB_QUOTED_ERROR_K = 0.002
LEVEL = 1
ANGLE = math.pi
EPSILON_GRID = (0.0, 0.01, 0.05, 0.10, 0.15, 0.20, 0.30, 0.374)


def scale_factor_integrals(
    level: int, angle: float, epsilon: float
) -> tuple[float, float, float]:
    """Independent a-space evaluation of r_s, chi, and theta_s."""
    q = q_m(level, angle, epsilon)
    if q <= 0.0:
        raise ValueError(f"q must be positive; got {q}")

    omega_r_eff = OMEGA_NU + q * OMEGA_GAMMA
    omega_lambda = 1.0 - OMEGA_M - omega_r_eff
    a_star = 1.0 / (1.0 + Z_STAR)

    def a_squared_E(a: float) -> float:
        return math.sqrt(
            OMEGA_M * a + omega_r_eff + omega_lambda * a**4
        )

    def sound_speed_a(a: float) -> float:
        r_value = 3.0 * OMEGA_B * a / (4.0 * q * OMEGA_GAMMA)
        return C_KM_S / math.sqrt(3.0 * (1.0 + r_value))

    r_s = quad(
        lambda a: sound_speed_a(a) / (H0 * a_squared_E(a)),
        0.0,
        a_star,
        epsabs=1e-11,
        epsrel=1e-11,
        limit=700,
    )[0]
    chi = quad(
        lambda a: C_KM_S / (H0 * a_squared_E(a)),
        a_star,
        1.0,
        epsabs=1e-11,
        epsrel=1e-11,
        limit=700,
    )[0]
    return r_s, chi, r_s / chi


def close_enough(left: float, right: float) -> bool:
    return math.isclose(left, right, rel_tol=5e-10, abs_tol=2e-10)


def main() -> None:
    output_csv = ROOT / "research" / "data" / "pass1_photon_normalization_2026-12-12.csv"
    output_csv.parent.mkdir(parents=True, exist_ok=True)

    i_worst = invariant(1, math.pi)
    q_min_from_temperature = (
        1.0 - T_CMB_QUOTED_ERROR_K / T_CMB_K
    ) ** 4
    epsilon_positive_bound = (
        1.0 - q_min_from_temperature
    ) / (-i_worst)
    epsilon_negative_bound = -(
        (1.0 + T_CMB_QUOTED_ERROR_K / T_CMB_K) ** 4 - 1.0
    ) / (-i_worst)

    baseline_r_s = sound_horizon(LEVEL, ANGLE, 0.0)
    baseline_chi = comoving_distance(LEVEL, ANGLE, 0.0)
    baseline_theta = theta_s(LEVEL, ANGLE, 0.0)
    baseline_r_star = R(Z_STAR, LEVEL, ANGLE, 0.0)
    baseline_cs_star = sound_speed(Z_STAR, LEVEL, ANGLE, 0.0)
    baseline_e_star = E(Z_STAR, LEVEL, ANGLE, 0.0)

    baseline_a = scale_factor_integrals(LEVEL, ANGLE, 0.0)
    assert close_enough(baseline_r_s, baseline_a[0])
    assert close_enough(baseline_chi, baseline_a[1])
    assert close_enough(baseline_theta, baseline_a[2])

    rows: list[dict[str, float]] = []
    max_r_s_error = 0.0
    max_chi_error = 0.0
    max_theta_error = 0.0

    for epsilon in EPSILON_GRID:
        q = q_m(LEVEL, ANGLE, epsilon)
        if q <= 0.0:
            raise AssertionError(f"sample left the positive-q domain: epsilon={epsilon}")

        r_s = sound_horizon(LEVEL, ANGLE, epsilon)
        chi = comoving_distance(LEVEL, ANGLE, epsilon)
        acoustic_proxy = theta_s(LEVEL, ANGLE, epsilon)
        r_star = R(Z_STAR, LEVEL, ANGLE, epsilon)
        cs_star = sound_speed(Z_STAR, LEVEL, ANGLE, epsilon)
        e_star = E(Z_STAR, LEVEL, ANGLE, epsilon)

        r_s_a, chi_a, theta_a = scale_factor_integrals(LEVEL, ANGLE, epsilon)
        max_r_s_error = max(max_r_s_error, abs(r_s - r_s_a))
        max_chi_error = max(max_chi_error, abs(chi - chi_a))
        max_theta_error = max(max_theta_error, abs(acoustic_proxy - theta_a))
        assert close_enough(r_s, r_s_a)
        assert close_enough(chi, chi_a)
        assert close_enough(acoustic_proxy, theta_a)

        for redshift in (0.0, 10.0, Z_STAR):
            lhs = E(redshift, LEVEL, ANGLE, epsilon) ** 2 - E(
                redshift, LEVEL, ANGLE, 0.0
            ) ** 2
            rhs = (q - 1.0) * OMEGA_GAMMA * (
                (1.0 + redshift) ** 4 - 1.0
            )
            assert close_enough(lhs, rhs)

            r_scaled = R(redshift, LEVEL, ANGLE, epsilon)
            r_standard = R(redshift, LEVEL, ANGLE, 0.0)
            assert close_enough(r_scaled, r_standard / q)

        cs_ratio_formula = math.sqrt(
            q * (1.0 + baseline_r_star) / (q + baseline_r_star)
        )
        cs_ratio_actual = cs_star / baseline_cs_star
        assert close_enough(cs_ratio_actual, cs_ratio_formula)

        t_eff = T_CMB_K * q**0.25
        eta_ratio = q ** (-0.75)
        h_star_ratio = e_star / baseline_e_star
        rows.append(
            {
                "epsilon": epsilon,
                "q": q,
                "r_s_Mpc": r_s,
                "chi_Mpc": chi,
                "theta_s_rad": acoustic_proxy,
                "theta_s_shift_percent": 100.0 * (acoustic_proxy / baseline_theta - 1.0),
                "R_at_zstar": r_star,
                "cs_at_zstar_ratio": cs_ratio_actual,
                "H_at_zstar_ratio": h_star_ratio,
                "T_eff_if_physical_blackbody_K": t_eff,
                "T_eff_minus_reference_K": t_eff - T_CMB_K,
                "T_shift_in_quoted_error_units": (t_eff - T_CMB_K) / T_CMB_QUOTED_ERROR_K,
                "eta_b_gamma_ratio_if_blackbody": eta_ratio,
            }
        )

    with output_csv.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=list(rows[0].keys()))
        writer.writeheader()
        writer.writerows(rows)

    maximum = minimize_scalar(
        lambda epsilon: -theta_s(LEVEL, ANGLE, float(epsilon)),
        bounds=(0.0, 0.3749),
        method="bounded",
        options={"xatol": 1e-12},
    )
    epsilon_return = brentq(
        lambda epsilon: theta_s(LEVEL, ANGLE, epsilon) - baseline_theta,
        0.10,
        0.20,
        xtol=1e-13,
    )
    derivative_step = 1e-5
    derivative = (
        theta_s(LEVEL, ANGLE, derivative_step)
        - theta_s(LEVEL, ANGLE, -derivative_step)
    ) / (2.0 * derivative_step)

    print("PASS: source z-integrals match independent scale-factor integrals")
    print(
        "Maximum absolute integration differences:",
        f"r_s={max_r_s_error:.3e} Mpc,",
        f"chi={max_chi_error:.3e} Mpc,",
        f"theta_s={max_theta_error:.3e}",
    )
    print("PASS: exact background-response identity at z=0, 10, and z_star")
    print("PASS: R_q = R_1/q and sound-speed ratio identity")
    print()
    print("BASELINE, epsilon=0")
    print(f"Omega_m={OMEGA_M:.12f} Omega_b={OMEGA_B:.12f}")
    print(f"Omega_gamma={OMEGA_GAMMA:.12e} Omega_nu={OMEGA_NU:.12e}")
    print(f"r_s={baseline_r_s:.12f} Mpc")
    print(f"chi={baseline_chi:.12f} Mpc")
    print(f"theta_s={baseline_theta:.15f} rad")
    print(f"R(z_star)={baseline_r_star:.12f}")
    print()
    print("CONDITIONAL FIRAS BLACKBODY NORMALIZATION CHECK")
    print(f"T0={T_CMB_K:.6f} K, quoted interval=+/-{T_CMB_QUOTED_ERROR_K:.6f} K")
    print(f"q_min_from_temperature={q_min_from_temperature:.12f}")
    print(f"I_1(pi)={i_worst:.12f}")
    print(f"epsilon_interval_at_m1_pi=[{epsilon_negative_bound:.12g}, {epsilon_positive_bound:.12g}]")
    print()
    print("PASS-1 RESPONSE, m=1, theta=pi")
    print(
        "epsilon       q          r_s[Mpc]    chi[Mpc]     theta_s[rad]       dtheta[%]   R_star     cs_ratio"
    )
    for row in rows:
        print(
            f"{row['epsilon']:8.3f}  {row['q']:10.7f}  "
            f"{row['r_s_Mpc']:11.6f}  {row['chi_Mpc']:11.6f}  "
            f"{row['theta_s_rad']:.12f}  "
            f"{row['theta_s_shift_percent']:9.5f}  "
            f"{row['R_at_zstar']:9.6f}  {row['cs_at_zstar_ratio']:9.6f}"
        )
    print()
    print(
        "theta_s maximum:",
        f"epsilon={maximum.x:.12f},",
        f"theta_s={-maximum.fun:.15f},",
        f"shift={100.0 * (-maximum.fun / baseline_theta - 1.0):.8f}%",
    )
    print(f"nonzero return to baseline theta_s: epsilon={epsilon_return:.12f}")
    print(f"d(theta_s)/d(epsilon) at 0: {derivative:.12e}")
    print(f"d(ln theta_s)/d(epsilon) at 0: {derivative / baseline_theta:.12e}")
    print(f"CSV written: {output_csv.relative_to(ROOT)}")


if __name__ == "__main__":
    main()
