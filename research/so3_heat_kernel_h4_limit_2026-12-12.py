import csv
import math
from pathlib import Path

LEVELS = (1, 2, 3, 5, 10)
HEAT_TIMES = (0.75, 1.0, 1.25, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0, 6.0)

N_THETA = 2001
J_HEAT_MAX = 60
J_BOUND_MAX = 100
T_MIN = min(HEAT_TIMES)


def h4_amplitude(m: int) -> float:
    if m < 1:
        raise ValueError("Refinement level must be >= 1.")
    return (
        16.0 * (3 ** (m - 1) + 1)
        / (3 ** (m + 1) + 3)
    )


def character_defect(j: int, theta: float) -> float:
    return 4.0 * math.fsum(
        math.sin(w * theta / 2.0) ** 2
        for w in range(1, j + 1)
    )


def uniform_bound(t: float) -> float:
    return math.fsum(
        ((2 * j + 1) ** 2 * j * (j + 1) / 18.0)
        * math.exp(-t * (j * (j + 1) - 2))
        for j in range(2, J_BOUND_MAX + 1)
    )


def log10_tail_bound_after_100() -> float:
    j = J_BOUND_MAX + 1
    q = (1.0 + 1.0 / j) ** 4 * math.exp(
        -T_MIN * (2 * j + 1)
    )
    return (
        4.0 * math.log10(j)
        - T_MIN * j * j / math.log(10.0)
        - math.log10(1.0 - q)
    )


def log10_heat_tail_bound_after_60() -> float:
    j = J_HEAT_MAX + 1
    q = (1.0 + 1.0 / j) ** 4 * math.exp(
        -T_MIN * (2 * j + 1)
    )
    return (
        math.log10(12.0)
        + 4.0 * math.log10(j)
        - T_MIN * j * j / math.log(10.0)
        - math.log10(1.0 - q)
    )


def main() -> None:
    angles = [
        math.pi * i / (N_THETA - 1)
        for i in range(N_THETA)
    ]

    defects = [
        [
            character_defect(j, theta)
            for theta in angles
        ]
        for j in range(1, J_HEAT_MAX + 1)
    ]

    summary_rows = []

    for t in HEAT_TIMES:
        weights = [
            (2 * j + 1) * math.exp(-t * j * (j + 1))
            for j in range(1, J_HEAT_MAX + 1)
        ]

        heat_defects = [
            math.fsum(
                weights[j - 1] * defects[j - 1][i]
                for j in range(1, J_HEAT_MAX + 1)
            )
            for i in range(N_THETA)
        ]

        denominator = heat_defects[-1]
        if denominator <= 0:
            raise ArithmeticError("Heat-kernel defect at pi must be positive.")

        normalized = [
            value / denominator
            for value in heat_defects
        ]

        target = [
            math.sin(theta / 2.0) ** 2
            for theta in angles
        ]

        errors = [
            abs(normalized[i] - target[i])
            for i in range(N_THETA)
        ]

        max_index = max(
            range(N_THETA),
            key=errors.__getitem__
        )

        bound = uniform_bound(t)
        sampled_max = errors[max_index]

        if sampled_max > bound + 2e-13:
            raise ArithmeticError(
                f"Uniform bound failed at t={t}: "
                f"sampled={sampled_max}, bound={bound}"
            )

        if abs(normalized[0]) > 1e-14:
            raise ArithmeticError("Normalized defect must vanish at theta=0.")

        if abs(normalized[-1] - 1.0) > 1e-14:
            raise ArithmeticError("Normalized defect must equal one at pi.")

        half_index = (N_THETA - 1) // 2
        error_at_half_pi = errors[half_index]

        for m in LEVELS:
            amplitude = h4_amplitude(m)

            summary_rows.append({
                "level_m": m,
                "heat_time_t": t,
                "h4_amplitude_A_m": amplitude,
                "max_grid_profile_error": sampled_max,
                "theta_over_pi_at_max_error": angles[max_index] / math.pi,
                "error_at_pi_over_2": error_at_half_pi,
                "uniform_profile_error_bound": bound,
                "uniform_absolute_invariant_error_bound": amplitude * bound,
                "heat_defect_at_pi": denominator,
                "leading_term_at_pi": 12.0 * math.exp(-2.0 * t),
                "heat_tail_log10_upper_after_j60":
                    log10_heat_tail_bound_after_60(),
                "bound_tail_log10_upper_after_j100":
                    log10_tail_bound_after_100(),
            })

        print(
            f"t={t:4.2f}  "
            f"grid_error={sampled_max:.12e}  "
            f"uniform_bound={bound:.12e}  "
            f"error_at_pi/2={error_at_half_pi:.12e}"
        )

    output = Path(
        "research/data/so3_heat_kernel_h4_limit_2026-12-12.csv"
    )
    output.parent.mkdir(parents=True, exist_ok=True)

    with output.open("w", encoding="utf-8", newline="") as file:
        writer = csv.DictWriter(
            file,
            fieldnames=list(summary_rows[0].keys()),
            lineterminator="\n",
        )
        writer.writeheader()
        writer.writerows(summary_rows)

    print("\nH4 LEVEL AMPLITUDES")
    for m in LEVELS:
        print(f"m={m:2d}: A_m={h4_amplitude(m):.12f}")

    print(
        "\nHeat-kernel truncation tail after j=60: "
        f"< 10^{log10_heat_tail_bound_after_60():.2f}"
    )
    print(
        "Uniform-bound series tail after j=100: "
        f"< 10^{log10_tail_bound_after_100():.2f}"
    )

    print(f"\nCSV written: {output}")
    print("PASS: SO(3) heat-kernel convergence and uniform bound.")


if __name__ == "__main__":
    main()
