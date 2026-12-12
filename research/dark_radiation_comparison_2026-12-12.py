import csv
import math
from pathlib import Path

H0 = 67.36
h = H0 / 100.0

OMEGA_B_H2 = 0.02237
OMEGA_C_H2 = 0.1200
N_EFF = 3.046
Z_STAR = 1089.92

OMEGA_GAMMA = 2.469e-5 / h**2
OMEGA_NU = OMEGA_GAMMA * 0.22710731766 * N_EFF
OMEGA_R = OMEGA_GAMMA + OMEGA_NU
OMEGA_M = (OMEGA_B_H2 + OMEGA_C_H2) / h**2
OMEGA_LAMBDA_BASE = 1.0 - OMEGA_M - OMEGA_R

EPSILON_VALUES = (0.01, -0.01)
LEVELS = (1, 2, 3, 5, 10)
REDSHIFTS = (0.0, 10.0, Z_STAR)


def invariant(level: int, theta: float) -> float:
    if level < 1:
        raise ValueError("The refinement level must be at least one.")
    numerator = 3 ** (level - 1) + 1
    denominator = 3 ** (level + 1) + 3
    return -16.0 * numerator / denominator * math.sin(theta / 2.0) ** 2


def e2(a: float, q: float) -> float:
    omega_lambda = 1.0 - OMEGA_M - OMEGA_NU - q * OMEGA_GAMMA
    return (
        OMEGA_M / a**3
        + (OMEGA_NU + q * OMEGA_GAMMA) / a**4
        + omega_lambda
    )


def main() -> None:
    theta = math.pi
    rows = [[
        "epsilon",
        "refinement_level",
        "invariant",
        "q",
        "C_bulk_over_H0_squared",
        "delta_Lambda_over_3H0_squared",
        "delta_Omega_gamma_over_Omega_r",
        "delta_E2_over_E2_at_zstar",
    ]]

    maximum_identity_error = 0.0

    for epsilon in EPSILON_VALUES:
        for level in LEVELS:
            inv = invariant(level, theta)
            q = 1.0 + epsilon * inv

            delta_omega_gamma = (q - 1.0) * OMEGA_GAMMA
            c_bulk_over_h02 = delta_omega_gamma
            delta_lambda_over_3h02 = -delta_omega_gamma

            delta_e2_star = (
                delta_omega_gamma * ((1.0 + Z_STAR)**4 - 1.0)
            )
            baseline_e2_star = e2(1.0 / (1.0 + Z_STAR), 1.0)
            fractional_e2_shift = delta_e2_star / baseline_e2_star

            for redshift in REDSHIFTS:
                a = 1.0 / (1.0 + redshift)

                direct = (
                    e2(a, q) - e2(a, 1.0)
                )

                braneworld_decomposition = (
                    c_bulk_over_h02 / a**4
                    + delta_lambda_over_3h02
                )

                error = abs(direct - braneworld_decomposition)
                maximum_identity_error = max(
                    maximum_identity_error, error
                )

                if not math.isclose(
                    direct,
                    braneworld_decomposition,
                    rel_tol=2e-12,
                    abs_tol=2e-12,
                ):
                    raise ArithmeticError(
                        f"Decomposition mismatch at epsilon={epsilon}, "
                        f"level={level}, z={redshift}"
                    )

            rows.append([
                epsilon,
                level,
                inv,
                q,
                c_bulk_over_h02,
                delta_lambda_over_3h02,
                delta_omega_gamma / OMEGA_R,
                fractional_e2_shift,
            ])

    output = Path(
        "research/data/dark_radiation_comparison_2026-12-12.csv"
    )
    output.parent.mkdir(parents=True, exist_ok=True)

    with output.open("w", encoding="utf-8", newline="") as file:
        writer = csv.writer(file, lineterminator="\n")
        writer.writerows(rows)

    print(f"Omega_gamma = {OMEGA_GAMMA:.12e}")
    print(f"Omega_nu = {OMEGA_NU:.12e}")
    print(f"Omega_r = {OMEGA_R:.12e}")
    print(f"Omega_m = {OMEGA_M:.12f}")
    print(f"z_star = {Z_STAR:.2f}")
    print(f"Maximum decomposition error = {maximum_identity_error:.3e}")

    print("\nSelected cases:")
    for epsilon in EPSILON_VALUES:
        inv = invariant(1, theta)
        q = 1.0 + epsilon * inv
        coefficient = (q - 1.0) * OMEGA_GAMMA

        print(
            f"epsilon={epsilon:+.4f}, level=1, "
            f"q={q:.12f}, "
            f"C_bulk/H0^2={coefficient:.12e}, "
            f"delta_radiation={coefficient / OMEGA_R:.6%}"
        )

    print(f"\nCSV written: {output}")
    print("PASS: all background/decomposition identities agree.")


if __name__ == "__main__":
    main()
