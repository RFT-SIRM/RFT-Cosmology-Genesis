import csv
import math
from pathlib import Path

S_VALUES = (3.0, 3.5, 4.0, 5.0, 6.0, 8.0, 10.0, 15.0, 20.0)

J_SUM = 12000
J_BOUND = 100000
N_THETA = 129

LEVELS = (1, 2, 3, 5, 10)

ANGLES = [
    math.pi * i / (N_THETA - 1)
    for i in range(N_THETA)
]


def h4_amplitude(m):
    if m < 1:
        raise ValueError("The refinement level must be >= 1.")
    return (
        16.0 * (3 ** (m - 1) + 1)
        / (3 ** (m + 1) + 3)
    )


def zeta_tail_bound(s):
    return (
        12.0 * J_SUM ** (3.0 - 2.0 * s)
        / (2.0 * s - 3.0)
    )


def uniform_bound(s):
    finite = math.fsum(
        (
            (2 * j + 1) ** 2 * j * (j + 1) / 18.0
        ) * (
            2.0 / (j * (j + 1))
        ) ** s
        for j in range(2, J_BOUND + 1)
    )

    tail = (
        (25.0 / 48.0)
        * 2.0**s
        * J_BOUND ** (5.0 - 2.0 * s)
        / (2.0 * s - 5.0)
    )

    return finite + tail, tail


def main():
    if min(S_VALUES) <= 2.5:
        raise ValueError("Uniform profile bound requires s > 5/2.")

    values = [
        [0.0] * N_THETA
        for _ in S_VALUES
    ]

    defects = [0.0] * N_THETA

    for j in range(1, J_SUM + 1):
        eigenvalue = j * (j + 1)

        for i, theta in enumerate(ANGLES):
            defects[i] += (
                4.0 * math.sin(j * theta / 2.0) ** 2
            )

        multiplicity = 2 * j + 1

        for k, s in enumerate(S_VALUES):
            weight = multiplicity / eigenvalue**s
            row = values[k]

            for i in range(N_THETA):
                row[i] += weight * defects[i]

    profile_rows = []
    summary_rows = []

    print("SO(3) TWISTED SPECTRAL ZETA PROFILE")

    for k, s in enumerate(S_VALUES):
        zeta_values = values[k]
        denominator = zeta_values[-1]

        if denominator <= 0:
            raise ArithmeticError("Zeta defect at pi must be positive.")

        normalized = [
            value / denominator
            for value in zeta_values
        ]

        target = [
            math.sin(theta / 2.0) ** 2
            for theta in ANGLES
        ]

        errors = [
            abs(normalized[i] - target[i])
            for i in range(N_THETA)
        ]

        max_index = max(
            range(N_THETA),
            key=errors.__getitem__
        )

        max_error = errors[max_index]
        error_at_half_pi = errors[N_THETA // 2]

        bound, bound_tail = uniform_bound(s)

        ztail = zeta_tail_bound(s)

        denominator_lower_bound = 12.0 / 2.0**s

        profile_tail = (
            3.0 * ztail / denominator_lower_bound
        )

        if max_error + profile_tail > bound + 1e-12:
            raise ArithmeticError(
                f"Uniform zeta-profile bound failed at s={s}."
            )

        for i, theta in enumerate(ANGLES):
            profile_rows.append({
                "s": s,
                "theta_over_pi": theta / math.pi,
                "zeta_normalized_profile": normalized[i],
                "h4_profile": target[i],
                "absolute_profile_error": errors[i],
                "uniform_bound_B_s": bound,
            })

        summary_rows.append({
            "s": s,
            "max_grid_error": max_error,
            "theta_over_pi_at_max_error":
                ANGLES[max_index] / math.pi,
            "error_at_pi_over_2": error_at_half_pi,
            "uniform_bound_B_s": bound,
            "uniform_bound_tail_after_j100000": bound_tail,
            "zeta_series_tail_after_j12000": ztail,
            "profile_truncation_uncertainty": profile_tail,
            "first_harmonic_b1": 0.0,
            "second_harmonic_ratio_b2_over_b1": 0.0,
            "third_harmonic_ratio_b3_over_b1": 0.0,
        })

        print(
            f"s={s:5.1f}  "
            f"grid_error={max_error:.12e}  "
            f"B_s={bound:.12e}  "
            f"error_at_pi/2={error_at_half_pi:.12e}"
        )

    # Independent rearrangement of the double sum into Fourier modes.
    check_indices = (0, 16, 32, 48, 64, 80, 96, 112, 128)
    max_fourier_residual = 0.0

    for k, s in enumerate(S_VALUES):
        coefficients = [0.0] * (J_SUM + 1)

        for j in range(1, J_SUM + 1):
            coefficients[j] = (
                (2 * j + 1) / (j * (j + 1))**s
            )

        suffix = [0.0] * (J_SUM + 2)
        running = 0.0

        for w in range(J_SUM, 0, -1):
            running += coefficients[w]
            suffix[w] = 2.0 * running

        b1 = suffix[1]
        b2 = suffix[2]
        b3 = suffix[3]

        if not (b1 > b2 > b3 > 0.0):
            raise ArithmeticError("Positive Fourier coefficients expected.")

        summary_rows[k]["first_harmonic_b1"] = b1
        summary_rows[k]["second_harmonic_ratio_b2_over_b1"] = b2 / b1
        summary_rows[k]["third_harmonic_ratio_b3_over_b1"] = b3 / b1

        for i in check_indices:
            theta = ANGLES[i]

            fourier_value = math.fsum(
                suffix[w] * (1.0 - math.cos(w * theta))
                for w in range(1, J_SUM + 1)
            )

            direct_value = values[k][i]
            residual = abs(fourier_value - direct_value)

            max_fourier_residual = max(
                max_fourier_residual, residual
            )

    if max_fourier_residual > 1e-9:
        raise ArithmeticError(
            "Direct and Fourier evaluations disagree."
        )

    for m in LEVELS:
        print(f"H4 amplitude A_{m} = {h4_amplitude(m):.12f}")

    profile_path = Path(
        "research/data/so3_spectral_zeta_h4_profile_2026-12-12.csv"
    )
    profile_path.parent.mkdir(parents=True, exist_ok=True)

    with profile_path.open(
        "w", encoding="utf-8", newline=""
    ) as file:
        writer = csv.DictWriter(
            file,
            fieldnames=list(profile_rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(profile_rows)

    summary_path = Path(
        "research/data/so3_spectral_zeta_h4_summary_2026-12-12.csv"
    )

    with summary_path.open(
        "w", encoding="utf-8", newline=""
    ) as file:
        writer = csv.DictWriter(
            file,
            fieldnames=list(summary_rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(summary_rows)

    print(
        "\nMaximum direct/Fourier evaluation residual = "
        f"{max_fourier_residual:.12e}"
    )
    print(f"\nProfile CSV written: {profile_path}")
    print(f"Summary CSV written: {summary_path}")
    print("PASS: Mellin-zeta profile, Fourier form and uniform bound.")


if __name__ == "__main__":
    main()
